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

"""
    Coeff

Exact symbolic-numeric coefficient.

Operations such as [`expim`](@ref) and [`exponential_form`](@ref) return coefficients in
this form. It holds exact Gaussian rationals, such as `1//2 + im`, polynomials in
parameters and numeric radicals, and arbitrary symbolic expressions, supporting arithmetic
with numbers, parameters, and other coefficients. [`to_num`](@ref) converts it to
Symbolics.

# Examples
```jldoctest
julia> using ExactCoefficients: exponential_form, Coeff

julia> using Symbolics: @variables

julia> @variables θ;

julia> exponential_form(cos(θ)) isa Coeff
true
```

See also [`to_num`](@ref), [`expim`](@ref).
"""
struct RatFunc
    num::Poly
    den::Vector{Pair{Poly, Int}}
end

struct NonPoly
    val::Union{RatFunc, RawSymbolicCoeff}
end

struct Coeff
    slot::NativeSlot
    tail::Union{Native, Poly, NonPoly}
end

const Coefficient = Union{Number, SymbolicUtils.BasicSymbolic, Coeff}

"""
    CNum

Alias of [`Coeff`](@ref).
"""
const CNum = Coeff

const NUM_ZERO = Num(0)
const NUM_ONE = Num(1)
const NUM_NEG_ONE = Num(-1)
const EXACT_ONE = one(ExactComplex)
const EXACT_IM = ExactComplex(0, 1)
const EXACT_NEG1 = ExactComplex(-1, 0)

@inline native(z::ComplexF64) = Coeff(NativeSlot(normalize_scalar(z)), NATIVE)
@inline native(z::ExactComplex) = Coeff(NativeSlot(z), NATIVE)
@inline native_scalar(c::Coeff) = native_scalar(c.slot)
const ZERO_SLOT = NativeSlot(zero(ExactComplex))
@inline poly_coeff(p::Poly) = Coeff(ZERO_SLOT, p)
@inline ratfunc_coeff(r::RatFunc) = Coeff(ZERO_SLOT, NonPoly(r))
@inline symbolic_coeff(x::RawExpression, known_real::Bool) =
    Coeff(ZERO_SLOT, NonPoly(RawSymbolicCoeff(x, known_real)))
@inline coeff_tail(c::Coeff) = (t = c.tail; t isa NonPoly ? t.val : t)
@inline is_native(c::Coeff) = c.tail isa Native
@inline is_poly(c::Coeff) = c.tail isa Poly
@inline is_ratfunc(c::Coeff)::Bool = (t = c.tail; t isa NonPoly && t.val isa RatFunc)
@inline is_raw_coeff(c::Coeff)::Bool = (t = c.tail; t isa NonPoly && t.val isa RawSymbolicCoeff)

const CNUM_ZERO = native(zero(ExactComplex))
const CNUM_ONE = native(EXACT_ONE)
const CNUM_NEG1 = native(EXACT_NEG1)
const CNUM_IM = native(EXACT_IM)
const CNUM_NEG_IM = native(-EXACT_IM)
const CNUM_HALF = native(ExactComplex(1 // 2, 0 // 1))

@inline scalar_coeff(x::NativeScalar) = native(x)
function scalar_coeff(x::BigExactComplex)
    fits_small(x) && return native(as_tier(ExactComplex, x))
    return poly_coeff(Poly(Monomial{BigExactComplex}[constant_term(BigExactComplex, x)]))
end

const ExactReal = Union{Integer, Rational}

@inline exact_value(::Type{E}, re::T, im::T) where {E <: ExactScalar, T <: ExactReal} = E(re, im)
exact_coeff(x::Union{ExactReal, Complex{<:ExactReal}}) =
    isinf(x) ? native(ComplexF64(x)) : tiered(exact_value, real(x), imag(x))

to_cnum(x::Coeff) = x
to_cnum(x::Num) = to_cnum(SymbolicUtils.unwrap(x))
to_cnum(x::ExactScalar) = scalar_coeff(x)
@inline to_cnum(x::Int) = is_edge(x) ? exact_coeff(x) : native(unsafe_gaussian(x, 0, 1))
to_cnum(x::ExactReal) = exact_coeff(x)
to_cnum(x::Complex{<:ExactReal}) = exact_coeff(x)
@inline to_cnum(x::Union{Float16, Float32, Float64}) = native(ComplexF64(x))
@inline to_cnum(x::Complex{<:Union{Float16, Float32, Float64}}) = native(ComplexF64(x))
@inline to_cnum(::Irrational{:π}) = atom_coeff(PI_ATOM)
function to_cnum(x::Real)
    z = ComplexF64(x)
    return isequal(z, x) ? native(z) : symbolic_coeff(SymbolicUtils.unwrap(Num(x)), false)
end
function to_cnum(x::Complex)
    z = ComplexF64(x)
    isequal(z, x) && return native(z)
    raw_re = SymbolicUtils.unwrap(Num(real(x)))
    raw_im = SymbolicUtils.unwrap(Num(imag(x)))
    return symbolic_coeff(raw_re + im * raw_im, false)
end
function to_cnum(x::Complex{Num})
    re, im = real(x), imag(x)
    raw_re, raw_im = SymbolicUtils.unwrap(re), SymbolicUtils.unwrap(im)
    if is_phase(raw_re) && is_const_zero(raw_im)
        return phase_coeff(phase_argument(raw_re))
    end
    return cnum(re, im)
end

function mul_by_im(c::Coeff)
    tail = coeff_tail(c)
    tail isa Native && return mul_native(native_scalar(c), EXACT_IM)
    tail isa Poly && return tiered(poly_scale, tail, EXACT_IM)
    tail isa RatFunc && return ratfunc_scale_native(tail, CNUM_IM)
    return raw_coeff(im * tail.expr, false)
end

cnum(re::Num, im::Num) =
    to_cnum(SymbolicUtils.unwrap(re)) + mul_by_im(to_cnum(SymbolicUtils.unwrap(im)))

function from_poly(terms::Vector{Monomial{ExactComplex}})
    isempty(terms) && return CNUM_ZERO
    length(terms) == 1 && isempty(terms[1].syms) && return scalar_coeff(monomial_scalar(terms[1]))
    return poly_coeff(Poly(terms))
end
function from_poly(terms::Vector{Monomial{BigExactComplex}})
    all(fits_small, terms) && return from_poly(as_tier(ExactComplex, terms))
    return poly_coeff(Poly(terms))
end

@inline tier_result(terms::Vector{<:Monomial}) = from_poly(terms)
@inline tier_result(z::CoeffScalar) = scalar_coeff(z)

@inline is_big(::Vector{Monomial{BigExactComplex}}) = true
@inline is_big(::Union{BigExactComplex, BigInt, Rational{BigInt}}) = true
@inline is_big(p::Poly) = p.terms isa Vector{Monomial{BigExactComplex}}
@inline is_big(c::Coeff) = c.tail isa Poly && is_big(c.tail)
@inline is_big(parts::Vector{Poly}) = any(is_big, parts)
@inline is_big(_) = false

@inline as_tier(::Type{E}, p::Poly) where {E <: ExactScalar} = as_tier(E, p.terms)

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

Base.convert(::Type{Coeff}, x::Coeff) = x
Base.convert(::Type{Coeff}, x::Complex{Num}) = to_cnum(x)
Base.convert(::Type{Coeff}, x::Number) = to_cnum(x)

Coeff(x::Number) = to_cnum(x)

@inline is_constant_poly(p::Poly) = length(p.terms) == 1 && isempty(p.terms[1].syms)

function Base.isequal(a::Coeff, b::Coeff)
    ta, tb = coeff_tail(a), coeff_tail(b)
    if ta isa Native
        tb isa Native && return isequal(native_scalar(a), native_scalar(b))
        tb isa Poly && is_constant_poly(tb) &&
            return isequal(native_scalar(a), monomial_scalar(tb.terms[1]))
        return false
    elseif ta isa Poly
        tb isa Poly && return isequal(ta, tb)
        tb isa Native && is_constant_poly(ta) &&
            return isequal(monomial_scalar(ta.terms[1]), native_scalar(b))
        return false
    elseif ta isa RatFunc
        return tb isa RatFunc && isequal(ta, tb)
    else
        return tb isa RawSymbolicCoeff && ta.known_real == tb.known_real &&
            isequal(ta.expr, tb.expr)
    end
end
Base.:(==)(a::Coeff, b::Coeff) = isequal(a, b)
function Base.hash(c::Coeff, h::UInt)
    t = coeff_tail(c)
    t isa Native && return hash(native_scalar(c), hash(:CoeffNative, h))
    if t isa Poly
        is_constant_poly(t) && return hash(monomial_scalar(t.terms[1]), hash(:CoeffNative, h))
        return hash(t, hash(:CoeffSym, h))
    elseif t isa RatFunc
        return hash(t, hash(:CoeffRatFunc, h))
    end
    return hash(t.known_real, hash(t.expr, hash(:CoeffRaw, h)))
end

for op in (:isequal, :(==))
    @eval begin
        Base.$op(a::Coeff, b::Number) = isequal(a, to_cnum(b))
        Base.$op(a::Number, b::Coeff) = isequal(to_cnum(a), b)
    end
end

Base.broadcastable(c::Coeff) = Ref(c)
Base.copy(c::Coeff) = c

Base.isone(c::Coeff) = isequal(c, CNUM_ONE)
Base.adjoint(c::Coeff) = conj(c)
Base.transpose(c::Coeff) = c
Base.zero(::Type{Coeff}) = CNUM_ZERO
Base.one(::Type{Coeff}) = CNUM_ONE
Base.zero(::Coeff) = CNUM_ZERO
Base.one(::Coeff) = CNUM_ONE
Base.oneunit(::Type{Coeff}) = CNUM_ONE
Base.oneunit(::Coeff) = CNUM_ONE

function native_div(a::NativeScalar, b::NativeScalar)
    if a isa ExactComplex && b isa ExactComplex && !iszero(b)
        return tiered(exact_quotient, a, b)
    end
    return native(to_float_scalar(a) / to_float_scalar(b))
end
@inline exact_quotient(::Type{E}, a::E, b::E) where {E} = a * inv(b)

function inverse_terms(::Type{E}, terms::Vector{Monomial{E}}) where {E}
    monomial = only(terms)
    return monomial_terms(E, inv(monomial_scalar(monomial)), monomial.syms, -monomial.exps)
end
@inline divided_terms(::Type{E}, terms::Vector{Monomial{E}}, z::CoeffScalar) where {E} =
    poly_scale(terms, inv(as_tier(E, z)))

function Base.inv(c::Coeff)
    tail = coeff_tail(c)
    tail isa Native && return native_div(EXACT_ONE, native_scalar(c))
    if tail isa Poly
        length(tail.terms) == 1 && return tiered(inverse_terms, tail)
        rat = try_rationalize_radical(tail)
        rat !== nothing && return rat
        rf = ratfunc_div_poly(CNUM_ONE, tail)
        rf !== nothing && return rf
        return CNUM_ONE / c
    elseif tail isa RatFunc
        return ratfunc_inv(tail)
    end
    return raw_leaf(normalize_phase(inv(tail.expr)), tail.known_real)
end

Base.:-(a::Coeff, b::Coeff) = a + (-b)
function Base.:/(a::Coeff, b::Coeff)
    (is_native(a) && is_native(b)) && return native_div(native_scalar(a), native_scalar(b))
    ta, tb = coeff_tail(a), coeff_tail(b)
    if tb isa Native
        ta isa Poly && return tiered(divided_terms, ta, native_scalar(b))
        ta isa RatFunc && return ratfunc_scale_native(ta, native_div(EXACT_ONE, native_scalar(b)))
    elseif tb isa Poly
        if length(tb.terms) == 1
            inverse = inv(b)
            inverse_tail = inverse.tail
            inverse_tail isa Poly || return a * inverse
            ta isa Native && return poly_scale_native(inverse_tail, a)
            ta isa Poly && return tiered(poly_mul, ta, inverse_tail)
            ta isa RatFunc && return ratfunc_mul_poly(ta, inverse_tail)
            any(is_radical_atom, only(inverse_tail.terms).syms) && return a * inverse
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
        Base.$op(a::Coeff, b::CoeffOperand) = $op(a, to_cnum(b))
        Base.$op(a::CoeffOperand, b::Coeff) = $op(to_cnum(a), b)
    end
end

raw_conj(x::Number) = conj(x)
raw_conj(x::RawExpression) = SymbolicUtils.symtype(x) <: Real ? x : fold_tree(conj_leaf, x)
function conj_leaf(x::RawExpression)
    SymbolicUtils.symtype(x) <: Real && return x
    is_phase(x) && return expim_expanded(-phase_argument(x))
    is_call_of(x, conj) && return only(SymbolicUtils.arguments(x))
    if is_call_of(x, complex)
        args = SymbolicUtils.arguments(x)
        return raw_complex(raw_conj(args[1]), -raw_conj(args[2]))
    end
    return conj(x)
end

function has_nonradical_fractional_exp(terms::Vector{<:Monomial})
    @inbounds for m in terms, i in eachindex(m.syms)
        isone(denominator(m.exps[i])) && continue
        is_radical_atom(m.syms[i]) || return true
    end
    return false
end

function conj_poly(p::Poly)
    if has_nonradical_fractional_exp(p.terms)
        raw = poly_to_raw(p)
        conjugated = SymbolicUtils.symtype(raw) <: Real ?
            SymbolicUtils.term(conj, raw; type = Complex{Real}, shape = SCALAR_SHAPE) :
            raw_conj(raw)
        return raw_coeff(normalize_phase(conjugated), false)
    end
    return tiered(conj_terms, p)
end

function conj_terms(::Type{E}, source::Vector{Monomial{E}}) where {E}
    terms = Vector{Monomial{E}}(undef, length(source))
    @inbounds for k in eachindex(source)
        m = source[k]
        nsyms = Vector{RawExpression}(undef, length(m.syms))
        nexps = copy(m.exps)
        for i in eachindex(m.syms)
            s = m.syms[i]
            if is_phase(s)
                nsyms[i] = s
                nexps[i] = -nexps[i]
            else
                nsyms[i] = conj_leaf(s)
            end
        end
        sort_factors!(nsyms, nexps)
        terms[k] = Monomial{E}(conj(monomial_scalar(m)), nsyms, nexps)
    end
    return canonical_terms!(terms)
end

@inline function Base.conj(c::Coeff)
    t = coeff_tail(c)
    t isa Native && return native(conj(native_scalar(c)))
    t isa Poly && return conj_poly(t)
    t isa RatFunc && return ratfunc_conj(t)
    return raw_leaf(normalize_phase(raw_conj(t.expr)), t.known_real)
end

@inline function iszero_num(x::Num)
    v = SymbolicUtils.unwrap(x)
    v isa Number && return iszero(v)
    return isequal(x, NUM_ZERO)
end

@inline function Base.iszero(c::Coeff)
    is_native(c) && return iszero(native_scalar(c))
    t = coeff_tail(c)
    (t isa Poly || t isa RatFunc) && return false
    return is_const_zero((t::RawSymbolicCoeff).expr)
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

@inline function Base.:*(a::Coeff, b::Coeff)
    (is_native(a) && is_native(b)) && return mul_native(native_scalar(a), native_scalar(b))
    return mul_coeff_slow(a, b)
end

@noinline function mul_coeff_slow(a::Coeff, b::Coeff)
    ta, tb = coeff_tail(a), coeff_tail(b)
    if ta isa Poly && tb isa Poly
        return tiered(poly_mul, ta, tb)
    elseif ta isa Poly && tb isa Native
        return poly_scale_native(ta, b)
    elseif tb isa Poly && ta isa Native
        return poly_scale_native(tb, a)
    elseif ta isa RatFunc && tb isa RatFunc
        return ratfunc_mul(ta, tb)
    elseif ta isa RatFunc && tb isa Poly
        return ratfunc_mul_poly(ta, tb)
    elseif tb isa RatFunc && ta isa Poly
        return ratfunc_mul_poly(tb, ta)
    elseif ta isa RatFunc && tb isa Native
        return ratfunc_scale_native(ta, b)
    elseif tb isa RatFunc && ta isa Native
        return ratfunc_scale_native(tb, a)
    end
    raw = if is_native(a) || is_native(b)
        raw_binary(*, a, b)
    else
        raw_product(raw_tail(a), raw_tail(b))
    end
    return raw_leaf(normalize_phase(raw), cnum_is_real(a) && cnum_is_real(b))
end

@inline is_polynomial_coeff(c::Coeff) = c.tail isa Native || c.tail isa Poly

@inline negated_terms(terms::Vector{Monomial{E}}) where {E} =
    Monomial{E}[with_scalar(m, normalize_scalar(-monomial_scalar(m))) for m in terms]

@inline function Base.:-(a::Coeff)
    t = coeff_tail(a)
    t isa Native && return native(-native_scalar(a))
    t isa Poly && return poly_coeff(Poly(negated_terms(t.terms)))
    t isa RatFunc && return ratfunc_neg(t)
    return raw_coeff(-t.expr, t.known_real)
end

@inline function Base.:+(a::Coeff, b::Coeff)
    (is_native(a) && is_native(b)) && return add_native(native_scalar(a), native_scalar(b))
    is_native(a) && iszero(native_scalar(a)) && return b
    is_native(b) && iszero(native_scalar(b)) && return a
    return add_coeff_slow(a, b)
end

@noinline function add_coeff_slow(a::Coeff, b::Coeff)
    ta, tb = coeff_tail(a), coeff_tail(b)
    if ta isa Poly && tb isa Poly
        return tiered(poly_add, ta, tb)
    elseif ta isa Poly && tb isa Native
        return tiered(constant_added_terms, ta, native_scalar(b))
    elseif tb isa Poly && ta isa Native
        return tiered(constant_added_terms, tb, native_scalar(a))
    elseif ta isa RatFunc && tb isa RatFunc
        return ratfunc_add(ta, tb)
    elseif ta isa RatFunc && tb isa Poly
        return ratfunc_add_poly(ta, tb)
    elseif tb isa RatFunc && ta isa Poly
        return ratfunc_add_poly(tb, ta)
    elseif ta isa RatFunc && tb isa Native
        return ratfunc_add_native(ta, b)
    elseif tb isa RatFunc && ta isa Native
        return ratfunc_add_native(tb, a)
    end
    sum_is_zero(a, b) && return CNUM_ZERO
    raw = raw_binary(+, a, b)
    return raw_coeff(raw, cnum_is_real(a) && cnum_is_real(b))
end

function constant_added_terms(::Type{E}, terms::Vector{Monomial{E}}, z::CoeffScalar) where {E}
    c = constant_term(E, z)
    n = length(terms)
    @inbounds for i in 1:n
        m = terms[i]
        if isempty(m.syms)
            s = add_scalars(m, c)
            if scalar_iszero(s)
                out = Vector{Monomial{E}}(undef, n - 1)
                for j in 1:(i - 1)
                    out[j] = terms[j]
                end
                for j in (i + 1):n
                    out[j - 1] = terms[j]
                end
                return out
            end
            out = copy(terms)
            out[i] = s
            return out
        elseif term_less(c, m)
            out = Vector{Monomial{E}}(undef, n + 1)
            for j in 1:(i - 1)
                out[j] = terms[j]
            end
            out[i] = c
            for j in i:n
                out[j + 1] = terms[j]
            end
            return out
        end
    end
    out = Vector{Monomial{E}}(undef, n + 1)
    @inbounds for j in 1:n
        out[j] = terms[j]
    end
    @inbounds out[n + 1] = c
    return out
end

@inline function pow_cnum_nonnegative(base::Coeff, n::Int)
    result = CNUM_ONE
    while n > 0
        isodd(n) && (result = result * base)
        n >>= 1
        n > 0 && (base = base * base)
    end
    return result
end

function pow_cnum_integer(base::Coeff, n::Int)
    tb = coeff_tail(base)
    if tb isa RatFunc && n != typemin(Int)
        return ratfunc_pow(tb, n)
    end
    n >= 0 && return pow_cnum_nonnegative(base, n)
    n == typemin(Int) &&
        return CNUM_ONE / (pow_cnum_nonnegative(base, typemax(Int)) * base)
    return CNUM_ONE / pow_cnum_nonnegative(base, -n)
end

Base.:^(base::Coeff, n::Integer) = pow_cnum_integer(base, Int(n))

poly_is_real(p::Poly) = terms_are_real(p.terms)
function terms_are_real(terms::Vector{<:Monomial})
    for monomial in terms
        scalar_is_real(monomial) || return false
        @inbounds for i in eachindex(monomial.syms)
            symbol = monomial.syms[i]
            (is_phase(symbol) || is_imaginary_unit(symbol)) && return false
            SymbolicUtils.symtype(symbol) <: Real || return false
            if !isone(denominator(monomial.exps[i])) && !is_radical_atom(symbol)
                return false
            end
        end
    end
    return true
end

@inline raw_is_real(t::RawSymbolicCoeff) =
    t.known_real || SymbolicUtils.symtype(t.expr) <: Real

@inline function cnum_is_real(c::Coeff)
    t = coeff_tail(c)
    t isa Native && return iszero(imag(native_scalar(c)))
    t isa Poly && return poly_is_real(t)
    t isa RatFunc && return ratfunc_is_real(t)
    return raw_is_real(t)
end

LinearAlgebra.dot(a::Coeff, b::Coeff) = conj(a) * b
LinearAlgebra.dot(a::Coeff, b::Number) = LinearAlgebra.dot(a, to_cnum(b))
LinearAlgebra.dot(a::Number, b::Coeff) = LinearAlgebra.dot(to_cnum(a), b)

function LinearAlgebra.norm(c::Coeff, p::Real = 2)
    p == 0 && return iszero(c) ? NUM_ZERO : NUM_ONE
    return abs(c)
end

LinearAlgebra.symmetric(c::Coeff, ::Symbol = :U) = c
LinearAlgebra.symmetric_type(::Type{Coeff}) = Coeff
LinearAlgebra.hermitian(c::Coeff, ::Symbol = :U) = to_cnum(real(c))
LinearAlgebra.hermitian_type(::Type{Coeff}) = Coeff

LinearAlgebra.rmul!(A::AbstractArray{Coeff}, b::Coeff) = (A .= A .* b)
LinearAlgebra.lmul!(a::Coeff, B::AbstractArray{Coeff}) = (B .= a .* B)

function bird_det(A::Matrix{Coeff})
    n = size(A, 1)
    X = copy(A)
    M = Matrix{Coeff}(undef, n, n)
    next_X = Matrix{Coeff}(undef, n, n)
    for _ in 1:(n - 1)
        @inbounds for i in 1:n
            s = CNUM_ZERO
            for k in (i + 1):n
                s = s + X[k, k]
            end
            M[i, i] = -s
            for j in (i + 1):n
                M[i, j] = X[i, j]
            end
        end
        @inbounds for j in 1:n, i in 1:n
            acc = CNUM_ZERO
            for k in i:n
                m_ik = M[i, k]
                iszero(m_ik) && continue
                a_kj = A[k, j]
                iszero(a_kj) && continue
                acc = acc + m_ik * a_kj
            end
            next_X[i, j] = acc
        end
        X, next_X = next_X, X
    end
    return iseven(n) ? -X[1, 1] : X[1, 1]
end

function LinearAlgebra.det(A::AbstractMatrix{Coeff})
    LinearAlgebra.checksquare(A)
    rows, cols = axes(A)
    n = length(rows)
    n == 0 && return CNUM_ONE
    n == 1 && return A[first(rows), first(cols)]
    if istriu(A) || istril(A)
        return foldl((acc, ij) -> acc * A[ij[1], ij[2]], zip(rows, cols); init = CNUM_ONE)
    end
    if n == 2
        r1, r2 = rows[1], rows[2]
        c1, c2 = cols[1], cols[2]
        return A[r1, c1] * A[r2, c2] - A[r1, c2] * A[r2, c1]
    elseif n == 3
        r1, r2, r3 = rows[1], rows[2], rows[3]
        c1, c2, c3 = cols[1], cols[2], cols[3]
        return A[r1, c1] * (A[r2, c2] * A[r3, c3] - A[r2, c3] * A[r3, c2]) -
            A[r1, c2] * (A[r2, c1] * A[r3, c3] - A[r2, c3] * A[r3, c1]) +
            A[r1, c3] * (A[r2, c1] * A[r3, c2] - A[r2, c2] * A[r3, c1])
    end
    return bird_det(Matrix{Coeff}(A))
end

@inline function raw_depends_on(x, variable)
    isequal(x, variable) && return true
    x isa SymbolicUtils.BasicSymbolic || return false
    SymbolicUtils.iscall(x) || return false
    return any(argument -> raw_depends_on(argument, variable), SymbolicUtils.arguments(x))
end

function poly_depends_on(p::Poly, variable)::Bool
    return any(m -> any(s -> raw_depends_on(s, variable), m.syms), p.terms)
end

function coefficient_depends_on(c::Coeff, variable)
    tail = coeff_tail(c)
    tail isa Native && return false
    tail isa Poly && return poly_depends_on(tail, variable)
    if tail isa RatFunc
        poly_depends_on(tail.num, variable) && return true
        return any(p -> poly_depends_on(p.first, variable), tail.den)
    end
    return raw_depends_on(tail.expr, variable)
end
