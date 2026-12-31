struct Native end
const NATIVE = Native()

struct RawSymbolicCoeff
    expr::SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}
    known_real::Bool

    function RawSymbolicCoeff(
            expr::SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}, known_real::Bool = false,
        )
        SymbolicUtils.symtype(expr) <: Number ||
            throw(ArgumentError("a symbolic coefficient must have numeric symtype"))
        isempty(SymbolicUtils.shape(expr)) ||
            throw(ArgumentError("a symbolic coefficient must be scalar"))
        return new(expr, known_real)
    end
end

struct RatFunc
    num::Poly
    den::Vector{Pair{Poly, Int}}
end

struct NonPoly
    val::Union{RatFunc, RawSymbolicCoeff}
end

"""
    ExactScalar
    ExactScalar(x)

Exact symbolic-numeric scalar coefficient.

`ExactScalar(x)` converts numbers, [`GaussianRational`](@ref) values, `Symbolics.Num`,
`Complex{Num}`, and `SymbolicUtils.BasicSymbolic` expressions into a canonical `ExactScalar`.
It stores Gaussian rationals, sparse multivariate polynomials over symbolic parameters and
prime-factorized numeric radicals, partially factored rational functions, exact unit phases
from [`expim`](@ref), and general symbolic expressions.

# Examples

```jldoctest
julia> @variables g Δ;

julia> c = ExactScalar(g^2 / Δ) + sqrt(ExactScalar(2)) * sqrt(ExactScalar(3))
sqrt(6) + (g^2) / Δ

julia> c isa ExactScalar
true
```

See also [`GaussianRational`](@ref), [`to_num`](@ref), [`to_symbolic`](@ref), [`expim`](@ref).
"""
struct ExactScalar
    slot::ExactComplex
    tail::Union{Native, Poly, NonPoly}
end

const Coefficient = Union{Number, SymbolicUtils.BasicSymbolic, ExactScalar}

const NUM_ZERO = Num(0)
const NUM_ONE = Num(1)
const NUM_NEG_ONE = Num(-1)
const EXACT_ONE = one(ExactComplex)
const EXACT_IM = ExactComplex(0, 1)
const EXACT_NEG1 = ExactComplex(-1, 0)
const ZERO_SLOT = zero(ExactComplex)

@inline native(z::ComplexF64) = ExactScalar(pack_scalar(ExactComplex, normalize_scalar(z)), NATIVE)
@inline native(z::ExactComplex) = ExactScalar(z, NATIVE)
@inline native_scalar(c::ExactScalar) = unpack_scalar(c.slot)
@inline poly_coeff(p::Poly) = ExactScalar(ZERO_SLOT, p)
@inline ratfunc_coeff(r::RatFunc) = ExactScalar(ZERO_SLOT, NonPoly(r))
@inline symbolic_coeff(x::RawExpression, known_real::Bool) =
    ExactScalar(ZERO_SLOT, NonPoly(RawSymbolicCoeff(x, known_real)))
@inline coeff_tail(c::ExactScalar) = (t = c.tail; t isa NonPoly ? t.val : t)
@inline is_native(c::ExactScalar) = c.tail isa Native
@inline is_poly(c::ExactScalar) = c.tail isa Poly

"""
    is_ratfunc(c::ExactScalar) -> Bool

Whether `c` is represented as a partially factored rational function (`RatFunc`).
"""
@inline is_ratfunc(c::ExactScalar)::Bool = (t = c.tail; t isa NonPoly && t.val isa RatFunc)
@inline is_raw_coeff(c::ExactScalar)::Bool = (t = c.tail; t isa NonPoly && t.val isa RawSymbolicCoeff)

const CNUM_ZERO = native(zero(ExactComplex))
const CNUM_ONE = native(EXACT_ONE)
const CNUM_NEG1 = native(EXACT_NEG1)
const CNUM_IM = native(EXACT_IM)
const CNUM_NEG_IM = native(-EXACT_IM)
const CNUM_HALF = native(ExactComplex(1 // 2, 0 // 1))

@inline scalar_coeff(x::NativeScalar) = native(x)
scalar_coeff(x::BigExactComplex) =
    fits_small(x) ? native(as_tier(ExactComplex, x)) : poly_coeff(constant_poly(x))

const ExactReal = Union{Integer, Rational}

@inline exact_value(::Type{E}, re::T, im::T) where {E <: ExactGaussian, T <: ExactReal} = E(re, im)
exact_coeff(x::Union{ExactReal, Complex{<:ExactReal}}) =
    isinf(x) ? native(ComplexF64(x)) : tiered(exact_value, real(x), imag(x))

"""
    to_cnum(x) -> ExactScalar

Convert a number, [`GaussianRational`](@ref), `Symbolics.Num`, `Complex{Num}`, or
`SymbolicUtils.BasicSymbolic` expression into a canonical [`ExactScalar`](@ref).
"""
to_cnum(x::ExactScalar) = x
to_cnum(x::Num) = to_cnum(SymbolicUtils.unwrap(x))
to_cnum(x::ExactGaussian) = scalar_coeff(x)
@inline to_cnum(x::Int) = is_edge(x) ? exact_coeff(x) : native(unsafe_gaussian(x, 0, 1))
to_cnum(x::ExactReal) = exact_coeff(x)
to_cnum(x::Complex{<:ExactReal}) = exact_coeff(x)
@inline to_cnum(x::Union{Float16, Float32, Float64}) = native(ComplexF64(x))
@inline to_cnum(x::Complex{<:Union{Float16, Float32, Float64}}) = native(ComplexF64(x))
@inline to_cnum(::Irrational{:π}) = atom_coeff(PI_ATOM)
function to_cnum(x::Real)
    z = ComplexF64(x)
    return isequal(z, x) ? native(z) : symbolic_coeff(SymbolicUtils.unwrap(Num(x)), true)
end
function to_cnum(x::Complex)
    z = ComplexF64(x)
    isequal(z, x) && return native(z)
    return symbolic_coeff(SymbolicUtils.unwrap(Num(real(x))) + im * SymbolicUtils.unwrap(Num(imag(x))), false)
end
function to_cnum(x::Complex{Num})
    re, im_ = real(x), imag(x)
    raw_re, raw_im = SymbolicUtils.unwrap(re), SymbolicUtils.unwrap(im_)
    (is_phase(raw_re) && is_const_zero(raw_im)) && return phase_coeff(phase_argument(raw_re))
    return cnum(re, im_)
end

function mul_by_im(c::ExactScalar)
    tail = coeff_tail(c)
    tail isa Native && return mul_native(native_scalar(c), EXACT_IM)
    tail isa Poly && return csr_poly_scale(tail, EXACT_IM)
    tail isa RatFunc && return ratfunc_scale_native(tail, CNUM_IM)
    return raw_coeff(im * tail.expr, false)
end

cnum(re::Num, im::Num) =
    to_cnum(SymbolicUtils.unwrap(re)) + mul_by_im(to_cnum(SymbolicUtils.unwrap(im)))

@inline tier_result(z::CoeffScalar) = scalar_coeff(z)

@inline is_big(::Union{BigExactComplex, BigInt, Rational{BigInt}}) = true
@inline is_big(p::Poly) = p.scalars isa Vector{BigExactComplex}
@inline is_big(c::ExactScalar) = c.tail isa Poly && is_big(c.tail)
@inline is_big(parts::Vector{Poly}) = any(is_big, parts)
@inline is_big(_) = false

@inline function tiered(f::F, args::Vararg{Any, N}) where {F, N}
    any(is_big, args) && return big_tier(f, args)
    try
        return tier_result(f(ExactComplex, map(a -> as_tier(ExactComplex, a), args)...))
    catch err
        err isa OverflowError || rethrow()
        return big_tier(f, args)
    end
end
@noinline big_tier(f::F, args::Tuple) where {F} =
    tier_result(f(BigExactComplex, map(a -> as_tier(BigExactComplex, a), args)...))

Base.convert(::Type{ExactScalar}, x::ExactScalar) = x
Base.convert(::Type{ExactScalar}, x::GaussianRational) = scalar_coeff(x)
Base.convert(::Type{ExactScalar}, x::Complex{Num}) = to_cnum(x)
Base.convert(::Type{ExactScalar}, x::Number) = to_cnum(x)
Base.convert(::Type{ExactScalar}, x::SymbolicUtils.BasicSymbolic) = to_cnum(x)

ExactScalar(x::ExactScalar) = x
ExactScalar(x::Number) = to_cnum(x)
ExactScalar(x::GaussianRational) = scalar_coeff(x)
ExactScalar(x::SymbolicUtils.BasicSymbolic) = to_cnum(x)

function Base.isequal(a::ExactScalar, b::ExactScalar)::Bool
    ta, tb = coeff_tail(a), coeff_tail(b)
    ta isa Native && tb isa Native && return isequal(native_scalar(a), native_scalar(b))
    ta isa Poly && tb isa Poly && return isequal(ta, tb)
    ta isa Native && tb isa Poly &&
        return is_constant_poly(tb) && isequal(native_scalar(a), poly_constant_scalar(tb))
    ta isa Poly && tb isa Native &&
        return is_constant_poly(ta) && isequal(poly_constant_scalar(ta), native_scalar(b))
    ta isa RatFunc && return tb isa RatFunc && isequal(ta, tb)
    return ta isa RawSymbolicCoeff && tb isa RawSymbolicCoeff &&
        ta.known_real == tb.known_real && isequal(ta.expr, tb.expr)
end
Base.:(==)(a::ExactScalar, b::ExactScalar) = isequal(a, b)
function Base.hash(c::ExactScalar, h::UInt)
    t = coeff_tail(c)
    t isa Native && return hash(native_scalar(c), hash(:CoeffNative, h))
    t isa Poly && return is_constant_poly(t) ?
        hash(poly_constant_scalar(t), hash(:CoeffNative, h)) : hash(t, hash(:CoeffSym, h))
    t isa RatFunc && return hash(t, hash(:CoeffRatFunc, h))
    return hash(t.known_real, hash(t.expr, hash(:CoeffRaw, h)))
end

for op in (:isequal, :(==))
    @eval begin
        Base.$op(a::ExactScalar, b::Number) = isequal(a, to_cnum(b))
        Base.$op(a::Number, b::ExactScalar) = isequal(to_cnum(a), b)
        Base.$op(a::ExactScalar, b::SymbolicUtils.BasicSymbolic) = isequal(a, to_cnum(b))
        Base.$op(a::SymbolicUtils.BasicSymbolic, b::ExactScalar) = isequal(to_cnum(a), b)
    end
end

Base.broadcastable(c::ExactScalar) = Ref(c)
Base.copy(c::ExactScalar) = c
function Base.isone(c::ExactScalar)::Bool
    t = c.tail
    t isa Native && return isone(native_scalar(c))
    return t isa Poly && is_constant_poly(t) && isone(poly_constant_scalar(t))
end
Base.adjoint(c::ExactScalar) = conj(c)
Base.transpose(c::ExactScalar) = c
Base.zero(::Type{ExactScalar}) = CNUM_ZERO
Base.one(::Type{ExactScalar}) = CNUM_ONE
Base.zero(::ExactScalar) = CNUM_ZERO
Base.one(::ExactScalar) = CNUM_ONE
Base.oneunit(::Type{ExactScalar}) = CNUM_ONE
Base.oneunit(::ExactScalar) = CNUM_ONE

@inline exact_quotient(::Type{E}, a::E, b::E) where {E} = a * inv(b)
function native_div(a::NativeScalar, b::NativeScalar)
    (a isa ExactComplex && b isa ExactComplex && !iszero(b)) && return tiered(exact_quotient, a, b)
    return native(to_float_scalar(a) / to_float_scalar(b))
end

function Base.inv(c::ExactScalar)
    tail = coeff_tail(c)
    tail isa Native && return native_div(EXACT_ONE, native_scalar(c))
    if tail isa Poly
        poly_nterms(tail) == 1 && return csr_inv_monomial(tail)
        rat = try_rationalize_radical(tail)
        rat !== nothing && return rat
        rf = ratfunc_div_poly(CNUM_ONE, tail)
        rf !== nothing && return rf
        return raw_leaf(normalize_phase(raw_binary(/, CNUM_ONE, c)), cnum_is_real(c))
    end
    tail isa RatFunc && return ratfunc_inv(tail)
    return raw_leaf(normalize_phase(inv(tail.expr)), tail.known_real)
end

Base.:-(a::ExactScalar, b::ExactScalar) = a + (-b)
function Base.:/(a::ExactScalar, b::ExactScalar)
    (is_native(a) && is_native(b)) && return native_div(native_scalar(a), native_scalar(b))
    ta, tb = coeff_tail(a), coeff_tail(b)
    if tb isa Native
        sb = native_scalar(b)
        if ta isa Poly
            sb isa ExactComplex && iszero(sb) && throw(DivideError())
            inv_b = native_div(EXACT_ONE, sb)
            return inv_b.tail isa Poly ? csr_poly_mul(ta, inv_b.tail) : poly_scale_native(ta, inv_b)
        elseif ta isa RatFunc
            iszero(sb) && throw(DivideError())
            inv_b = native_div(EXACT_ONE, sb)
            return inv_b.tail isa Poly ? ratfunc_mul_poly(ta, inv_b.tail) : ratfunc_scale_native(ta, inv_b)
        end
    elseif tb isa Poly
        if poly_nterms(tb) == 1
            inverse = inv(b)
            it = inverse.tail
            it isa Poly || return a * inverse
            ta isa Native && return poly_scale_native(it, a)
            ta isa Poly && return csr_poly_mul(ta, it)
            ta isa RatFunc && return ratfunc_mul_poly(ta, it)
            csr_has_flag(it, VAR_RADICAL) && return a * inverse
        else
            rat = try_rationalize_radical(tb)
            rat !== nothing && return a * rat
            rf = ratfunc_div_poly(a, tb)
            rf !== nothing && return rf
        end
    elseif tb isa RatFunc
        return ratfunc_div(a, tb)
    end
    return raw_leaf(normalize_phase(raw_binary(/, a, b)), cnum_is_real(a) && cnum_is_real(b))
end

const CoeffOperand = Union{Number, SymbolicUtils.BasicSymbolic, GaussianRational}
for op in (:+, :-, :*, :/)
    @eval begin
        Base.$op(a::ExactScalar, b::CoeffOperand) = $op(a, to_cnum(b))
        Base.$op(a::CoeffOperand, b::ExactScalar) = $op(to_cnum(a), b)
    end
end

@inline function is_nonneg_real_const_expr(base::RawExpression)::Bool
    is_radical_atom(base) && return true
    is_real_const(base) && return const_sign(base) >= 0
    return false
end

function is_uncertain_real_root(x::RawExpression)::Bool
    SymbolicUtils.iscall(x) || return false
    op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
    if op === (^) && length(args) == 2 && SymbolicUtils.isconst(args[2])
        v = args[2].val
        ((v isa Rational{Int} || v isa Rational{BigInt}) && !isone(denominator(v))) || return false
        return !is_nonneg_real_const_expr(args[1])
    end
    return op === sqrt && length(args) == 1 && !is_nonneg_real_const_expr(args[1])
end

contains_uncertain_real_root(x::RawExpression)::Bool = has_subterm(is_uncertain_real_root, x)

raw_conj(x::Number) = conj(x)
raw_conj(x::RawExpression) =
    (SymbolicUtils.symtype(x) <: Real && !contains_uncertain_real_root(x)) ? x : fold_tree(conj_leaf, x)
function conj_leaf(x::RawExpression)
    if SymbolicUtils.symtype(x) <: Real
        return contains_uncertain_real_root(x) ?
            SymbolicUtils.term(conj, x; type = Complex{Real}, shape = SCALAR_SHAPE) : x
    end
    is_phase(x) && return expim_expanded(-phase_argument(x))
    is_call_of(x, conj) && return only(SymbolicUtils.arguments(x))
    if is_call_of(x, complex)
        args = SymbolicUtils.arguments(x)
        return raw_complex(raw_conj(args[1]), -raw_conj(args[2]))
    end
    return conj(x)
end

conj_poly(p::Poly) = csr_has_nonradical_fractional_exp(p) ?
    raw_coeff(normalize_phase(raw_conj(poly_to_raw(p))), false) : csr_conj_poly(p)

@inline function Base.conj(c::ExactScalar)
    t = coeff_tail(c)
    t isa Native && return native(conj(native_scalar(c)))
    t isa Poly && return conj_poly(t)
    t isa RatFunc && return ratfunc_conj(t)
    return raw_leaf(normalize_phase(raw_conj(t.expr)), t.known_real)
end

@inline function iszero_num(x::Num)
    v = SymbolicUtils.unwrap(x)
    return v isa Number ? iszero(v) : isequal(x, NUM_ZERO)
end

@inline function Base.iszero(c::ExactScalar)
    is_native(c) && return iszero(native_scalar(c))
    t = coeff_tail(c)
    return !(t isa Poly || t isa RatFunc) && is_const_zero((t::RawSymbolicCoeff).expr)
end

@noinline wide_native(op::F, a::ExactComplex, b::ExactComplex) where {F} =
    scalar_coeff(op(BigExactComplex(a), BigExactComplex(b)))

@inline function native_op(op::F, checked::G, a::NativeScalar, b::NativeScalar) where {F, G}
    if a isa ExactComplex && b isa ExactComplex
        z, overflow = checked(a, b)
        return overflow ? wide_native(op, a, b) : native(z)
    end
    return native(op(to_float_scalar(a), to_float_scalar(b)))
end
@inline mul_native(a::NativeScalar, b::NativeScalar) = native_op(*, mul_checked, a, b)
@inline add_native(a::NativeScalar, b::NativeScalar) = native_op(+, add_checked, a, b)

@inline function Base.:*(a::ExactScalar, b::ExactScalar)
    (is_native(a) && is_native(b)) && return mul_native(native_scalar(a), native_scalar(b))
    is_native(a) && a.slot === EXACT_ONE && return b
    is_native(b) && b.slot === EXACT_ONE && return a
    return mul_coeff_slow(a, b)
end

@noinline function mul_coeff_slow(a::ExactScalar, b::ExactScalar)
    ta, tb = coeff_tail(a), coeff_tail(b)
    ta isa Poly && tb isa Poly && return csr_poly_mul(ta, tb)
    ta isa Poly && tb isa Native && return poly_scale_native(ta, b)
    tb isa Poly && ta isa Native && return poly_scale_native(tb, a)
    ta isa RatFunc && tb isa RatFunc && return ratfunc_mul(ta, tb)
    ta isa RatFunc && tb isa Poly && return ratfunc_mul_poly(ta, tb)
    tb isa RatFunc && ta isa Poly && return ratfunc_mul_poly(tb, ta)
    ta isa RatFunc && tb isa Native && return ratfunc_scale_native(ta, b)
    tb isa RatFunc && ta isa Native && return ratfunc_scale_native(tb, a)
    raw = (is_native(a) || is_native(b)) ? raw_binary(*, a, b) : raw_product(raw_tail(a), raw_tail(b))
    return raw_leaf(normalize_phase(raw), cnum_is_real(a) && cnum_is_real(b))
end

"""
    is_polynomial(c::ExactScalar) -> Bool

Whether `c` is represented as a native scalar or an exact/float Laurent polynomial in
parameters and radicals (as opposed to an unfactored raw symbolic expression).
"""
@inline is_polynomial(c::ExactScalar)::Bool = c.tail isa Native || c.tail isa Poly

@inline function Base.:-(a::ExactScalar)
    t = coeff_tail(a)
    t isa Native && return native(-native_scalar(a))
    t isa Poly && return poly_coeff(csr_poly_neg(t))
    t isa RatFunc && return ratfunc_neg(t)
    return raw_coeff(-t.expr, t.known_real)
end

@inline function Base.:+(a::ExactScalar, b::ExactScalar)
    (is_native(a) && is_native(b)) && return add_native(native_scalar(a), native_scalar(b))
    is_native(a) && iszero(native_scalar(a)) && return b
    is_native(b) && iszero(native_scalar(b)) && return a
    return add_coeff_slow(a, b)
end

@noinline function add_coeff_slow(a::ExactScalar, b::ExactScalar)
    ta, tb = coeff_tail(a), coeff_tail(b)
    ta isa Poly && tb isa Poly && return csr_poly_add(ta, tb)
    ta isa Poly && tb isa Native && return csr_add_native(ta, native_scalar(b))
    tb isa Poly && ta isa Native && return csr_add_native(tb, native_scalar(a))
    ta isa RatFunc && tb isa RatFunc && return ratfunc_add(ta, tb)
    ta isa RatFunc && (tb isa Poly || tb isa Native) && return ratfunc_add_poly(ta, b)
    tb isa RatFunc && (ta isa Poly || ta isa Native) && return ratfunc_add_poly(tb, a)
    sum_is_zero(a, b) && return CNUM_ZERO
    return raw_coeff(raw_binary(+, a, b), cnum_is_real(a) && cnum_is_real(b))
end

@inline pow_cnum_nonnegative(base::ExactScalar, n::Int)::ExactScalar = binary_pow(*, CNUM_ONE, base, n)

function pow_cnum_integer(base::ExactScalar, n::Int)
    tb = coeff_tail(base)
    (tb isa RatFunc && n != typemin(Int)) && return ratfunc_pow(tb, n)
    n >= 0 && return pow_cnum_nonnegative(base, n)
    n == typemin(Int) && return CNUM_ONE / (pow_cnum_nonnegative(base, typemax(Int)) * base)
    return CNUM_ONE / pow_cnum_nonnegative(base, -n)
end

Base.:^(base::ExactScalar, n::Integer) = pow_cnum_integer(base, Int(n))

@inline function cnum_is_real(c::ExactScalar)
    t = coeff_tail(c)
    t isa Native && return isreal(native_scalar(c))
    t isa Poly && return poly_is_real(t)
    t isa RatFunc && return ratfunc_is_real(t)
    return t.known_real || SymbolicUtils.symtype(t.expr) <: Real
end

LinearAlgebra.dot(a::ExactScalar, b::ExactScalar) = conj(a) * b
LinearAlgebra.dot(a::ExactScalar, b::Number) = LinearAlgebra.dot(a, to_cnum(b))
LinearAlgebra.dot(a::Number, b::ExactScalar) = LinearAlgebra.dot(to_cnum(a), b)
LinearAlgebra.norm(c::ExactScalar, p::Real = 2) = p == 0 ? (iszero(c) ? CNUM_ZERO : CNUM_ONE) : abs(c)
function LinearAlgebra.norm(A::AbstractArray{ExactScalar}, p::Real = 2)::ExactScalar
    isempty(A) && return CNUM_ZERO
    if p == 2
        acc = CNUM_ZERO
        for x in A
            acc = acc + abs2(x)
        end
        return sqrt(acc)
    elseif p == 1
        return accumulate_sum(abs, A)
    elseif p == 0
        return to_cnum(count(!iszero, A))
    end
    return to_cnum(LinearAlgebra.norm(map(to_num, A), p))
end
LinearAlgebra.symmetric(c::ExactScalar, ::Symbol = :U) = c
LinearAlgebra.symmetric_type(::Type{ExactScalar}) = ExactScalar
LinearAlgebra.hermitian(c::ExactScalar, ::Symbol = :U) = real(c)
LinearAlgebra.hermitian_type(::Type{ExactScalar}) = ExactScalar
LinearAlgebra.rmul!(A::AbstractArray{ExactScalar}, b::ExactScalar) = (A .= A .* b)
LinearAlgebra.lmul!(a::ExactScalar, B::AbstractArray{ExactScalar}) = (B .= a .* B)

@inline function raw_depends_on(x, variable)
    isequal(x, variable) && return true
    return x isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(x) &&
        any(a -> raw_depends_on(a, variable), SymbolicUtils.arguments(x))
end
