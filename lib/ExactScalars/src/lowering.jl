@inline num_from_scalar(x::Union{Int, Float64}) = Num(x)
@inline num_from_scalar(x::Rational{Int}) =
    denominator(x) == 1 ? Num(Int(numerator(x))) : Num(x)
function num_from_scalar(x::Union{Rational{Int128}, Rational{BigInt}})
    fits_small(x) && return num_from_scalar(Rational{Int}(x))
    return denominator(x) == 1 ? Num(BigInt(numerator(x))) : Num(Rational{BigInt}(x))
end

is_complex_atom(s::RawExpression) =
    !(SymbolicUtils.symtype(s) <: Real) && !is_phase(s) && !is_imaginary_unit(s)

function csr_term_has_complex_atom(p::Poly, i::Int, skip_k::Int = 0)::Bool
    csr_has_complex_atom(p) || return false
    @inbounds for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
        k != skip_k && !iszero(p.var_flags[p.var_ids[k]] & VAR_COMPLEX) && return true
    end
    return false
end

function csr_term_to_num(
        p::Poly, scalars::Vector{E}, i::Int, skip_k::Int = 0,
    ) where {E <: ExactGaussian}
    raw = csr_factors_to_raw(p, i, num_power, skip_k)
    scalar = unpack_scalar(@inbounds scalars[i])
    re_s, im_s = real(scalar), imag(scalar)
    if csr_term_has_complex_atom(p, i, skip_k)
        re, im_ = raw_realimag(raw)
        return Complex(num_from_scalar(re_s), num_from_scalar(im_s)) * Complex(Num(re), Num(im_))
    end
    prod = Num(raw)
    return Complex(
        iszero(re_s) ? NUM_ZERO : num_from_scalar(re_s) * prod,
        iszero(im_s) ? NUM_ZERO : num_from_scalar(im_s) * prod,
    )
end

function csr_poly_to_num(p::Poly, scalars::Vector{E}) where {E <: ExactGaussian}
    isempty(scalars) && return Complex(NUM_ZERO, NUM_ZERO)
    acc = csr_term_to_num(p, scalars, 1)
    @inbounds for i in 2:length(scalars)
        acc = acc + csr_term_to_num(p, scalars, i)
    end
    return acc
end
poly_to_num(p::Poly) = csr_poly_to_num(p, p.scalars)

function csr_poly_part(p::Poly, scalars::Vector{E}, imaginary::Bool) where {E <: ExactGaussian}
    result = csr_term_part(p, scalars, 1, imaginary)
    @inbounds for i in 2:length(scalars)
        result += csr_term_part(p, scalars, i, imaginary)
    end
    return result
end
poly_part(p::Poly, imaginary::Bool) = csr_poly_part(p, p.scalars, imaginary)

function csr_term_part(
        p::Poly, scalars::Vector{E}, i::Int, imaginary::Bool,
    ) where {E <: ExactGaussian}
    pk = csr_term_phase_pos(p, i)
    if pk == 0
        a = csr_term_to_num(p, scalars, i)
        return imaginary ? imag(a) : real(a)
    end
    re, im_ = if csr_term_length(p, i) == 1
        s = unpack_scalar(@inbounds scalars[i])
        (num_from_scalar(real(s)), num_from_scalar(imag(s)))
    else
        reim(csr_term_to_num(p, scalars, i, pk))
    end
    phase_sym = @inbounds p.vars[p.var_ids[pk]]
    angle, flipped = canonical_angle(
        Num(only(SymbolicUtils.arguments(phase_sym))), numerator(@inbounds p.exps[pk]),
    )
    return imaginary ?
        combine(scale_trig(im_, cos, angle), scale_trig(re, sin, angle), flipped) :
        combine(scale_trig(re, cos, angle), scale_trig(im_, sin, angle), !flipped)
end

function scale_trig(a::Num, trig::F, angle::Num) where {F}
    iszero_num(a) && return NUM_ZERO
    isequal(a, NUM_ONE) && return trig(angle)
    isequal(a, NUM_NEG_ONE) && return -trig(angle)
    return a * trig(angle)
end

function combine(x::Num, y::Num, subtract::Bool)
    iszero_num(y) && return x
    iszero_num(x) && return subtract ? -y : y
    return subtract ? x - y : x + y
end

@inline function with_raw_number(g::G, z::ExactComplex) where {G}
    iszero(z.im) && return g(isone(z.den) ? z.re : z.re // z.den)
    return g(isone(z.den) ? Complex(z.re, z.im) : Complex(z.re // z.den, z.im // z.den))
end
@inline function with_raw_number(g::G, z::BigExactComplex) where {G}
    fits_small(z) && return with_raw_number(g, as_tier(ExactComplex, z))
    return g(iszero(z.im) ? real(z) : Complex(real(z), imag(z)))
end
@inline with_raw_number(g::G, z::ComplexF64) where {G} = iszero(imag(z)) ? g(real(z)) : g(z)

raw_power(symbol::RawExpression, exponent::Rational{Int}) =
    denominator(exponent) == 1 ? symbol^numerator(exponent) : symbol^exponent

function num_power(symbol::RawExpression, exponent::Rational{Int})
    if exponent < 0 && is_phase(symbol)
        symbol = SymbolicUtils.unwrap(expim_symbolic(-only(SymbolicUtils.arguments(symbol))))
        exponent = -exponent
    end
    q = div(numerator(exponent), denominator(exponent))
    whole = q >= 0 ? symbol^q : 1 / symbol^(-q)
    f = exponent - q
    f == 0 && return whole
    f == 1 // 2 && return whole * sqrt(symbol)
    f == -1 // 2 && return whole / sqrt(symbol)
    return whole * symbol^f
end

function csr_factors_to_raw(
        p::Poly, i::Int, power::F = raw_power, skip_k::Int = 0,
    )::RawExpression where {F}
    factors = RawExpression[]
    @inbounds for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
        k == skip_k && continue
        vid = p.var_ids[k]
        iszero(p.var_flags[vid] & VAR_RADICAL) && push!(factors, power(p.vars[vid], p.exps[k]))
    end
    for (f, n) in csr_radical_factors(p, i, skip_k)
        push!(factors, radical_expression(n, f))
    end
    return isempty(factors) ? RAW_ONE : reduce(*, factors)
end

function csr_term_to_raw(p::Poly, scalars::Vector{E}, i::Int)::RawExpression where {E <: ExactGaussian}
    factors = csr_factors_to_raw(p, i)
    scalar = unpack_scalar(@inbounds scalars[i])
    return isone(scalar) ? factors : with_raw_number(v -> v * factors, scalar)
end

function csr_poly_to_raw(p::Poly, scalars::Vector{E})::RawExpression where {E <: ExactGaussian}
    n = length(scalars)
    const_idx = findfirst(i -> csr_term_is_constant(p, i), 1:n)
    cidx = const_idx === nothing ? 0 : const_idx
    if cidx != 0 && n == 1
        return with_raw_number(SymbolicUtils.Const{SymbolicUtils.SymReal}, unpack_scalar(@inbounds scalars[cidx]))
    end
    first_i = cidx == 1 ? 2 : 1
    acc = csr_term_to_raw(p, scalars, first_i)
    @inbounds for i in (first_i + 1):n
        i == cidx || (acc = acc + csr_term_to_raw(p, scalars, i))
    end
    cidx == 0 && return acc
    variable = acc
    return with_raw_number(v -> variable + v, unpack_scalar(@inbounds scalars[cidx]))
end
poly_to_raw(p::Poly)::RawExpression = csr_poly_to_raw(p, p.scalars)

@inline function raw_tail(c::ExactScalar)
    tail = coeff_tail(c)
    tail isa Poly && return poly_to_raw(tail)
    tail isa RatFunc && return ratfunc_to_raw(tail)
    tail isa RawSymbolicCoeff && return tail.expr
    return with_raw_number(SymbolicUtils.Const{SymbolicUtils.SymReal}, native_scalar(c))
end

@inline function raw_binary(f::F, a::ExactScalar, b::ExactScalar) where {F}
    if is_native(a)
        y = raw_tail(b)
        return with_raw_number(v -> f(v, y), native_scalar(a))
    elseif is_native(b)
        x = raw_tail(a)
        return with_raw_number(v -> f(x, v), native_scalar(b))
    end
    return f(raw_tail(a), raw_tail(b))
end

function raw_realimag(x::RawExpression)
    SymbolicUtils.isconst(x) && return (real(x), imag(x))
    is_imaginary_unit(x) && return (RAW_ZERO, RAW_ONE)
    SymbolicUtils.symtype(x) <: Real && return (x, RAW_ZERO)
    is_phase(x) && (arg = phase_argument(x); return (cos(arg), sin(arg)))
    SymbolicUtils.iscall(x) || return (real(x), imag(x))
    op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
    if op === complex
        (SymbolicUtils.symtype(args[1]) <: Real && SymbolicUtils.symtype(args[2]) <: Real) &&
            return (args[1], args[2])
        r1, i1 = raw_realimag(args[1])
        r2, i2 = raw_realimag(args[2])
        return (r1 - i2, i1 + r2)
    elseif op === (+)
        re, im_ = RAW_ZERO, RAW_ZERO
        for a in args
            ar, ai = raw_realimag(a)
            re += ar
            im_ += ai
        end
        return (re, im_)
    elseif op === (*)
        re, im_ = RAW_ONE, RAW_ZERO
        for a in args
            ar, ai = raw_realimag(a)
            re, im_ = re * ar - im_ * ai, re * ai + im_ * ar
        end
        return (re, im_)
    elseif op === (/) && length(args) == 2 && SymbolicUtils.symtype(args[2]) <: Real
        re, im_ = raw_realimag(args[1])
        return (re / args[2], im_ / args[2])
    elseif op === conj
        re, im_ = raw_realimag(only(args))
        return (re, -im_)
    end
    return (real(x), imag(x))
end

function raw_parts(c::ExactScalar)
    expr = normalize_phase((coeff_tail(c)::RawSymbolicCoeff).expr)
    return cnum_is_real(c) ? (expr, RAW_ZERO) : raw_realimag(expr)
end

function native_part(c::ExactScalar, imaginary::Bool)::ExactScalar
    z = native_scalar(c)
    if z isa ComplexF64
        return native(ComplexF64(imaginary ? imag(z) : real(z), 0.0))
    end
    return native(normalized(imaginary ? z.im : z.re, 0, z.den))
end

function coefficient_part(c::ExactScalar, imaginary::Bool)
    t = coeff_tail(c)
    t isa Native && return num_from_scalar(imaginary ? imag(native_scalar(c)) : real(native_scalar(c)))
    t isa Poly && return poly_part(t, imaginary)
    t isa RatFunc && return ratfunc_part(t, imaginary)
    return Num(normalize_phase(raw_parts(c)[imaginary ? 2 : 1]))
end
@inline num_real(c::ExactScalar) = coefficient_part(c, false)
@inline num_imag(c::ExactScalar) = coefficient_part(c, true)
@inline realimag(c::ExactScalar) = reim(to_num(c))

function Base.real(c::ExactScalar)::ExactScalar
    isreal(c) && return c
    return c.tail isa Native ? native_part(c, false) : to_cnum(num_real(c))
end

function Base.imag(c::ExactScalar)::ExactScalar
    isreal(c) && return CNUM_ZERO
    return c.tail isa Native ? native_part(c, true) : to_cnum(num_imag(c))
end

function Base.abs2(c::ExactScalar)::ExactScalar
    if is_native(c)
        z = native_scalar(c)
        return z isa ComplexF64 ? native(ComplexF64(abs2(z))) : to_cnum(abs2(z))
    end
    return is_pure_phase(c) ? CNUM_ONE : throw(MethodError(abs2, (c,)))
end

function Base.abs(c::ExactScalar)::ExactScalar
    if is_native(c)
        z = native_scalar(c)
        return z isa ComplexF64 ? native(ComplexF64(abs(z))) : sqrt(to_cnum(abs2(z)))
    end
    return is_pure_phase(c) ? CNUM_ONE : throw(MethodError(abs, (c,)))
end

"""
    to_num(c::ExactScalar) -> Complex{Num}

Convert an `ExactScalar` to a `Complex{Num}` of Symbolics for interoperability with
Symbolics utilities such as `build_function`.

# Examples

```jldoctest
julia> using ExactScalars: exponential_form, to_num

julia> @variables θ;

julia> to_num(exponential_form(cos(θ))) isa Complex
true
```

See also `to_symbolic`, `ExactScalar`.
"""
function to_num(c::ExactScalar)
    t = coeff_tail(c)
    t isa Native && return Complex(num_from_scalar(real(native_scalar(c))), num_from_scalar(imag(native_scalar(c))))
    t isa Poly && return poly_to_num(t)
    t isa RatFunc && return ratfunc_to_num(t)
    re, im_ = raw_parts(c)
    return Complex(Num(normalize_phase(re)), Num(normalize_phase(im_)))
end

const COMPLEX_SLOT_REWRITER = SymbolicUtils.Rewriters.PassThrough(
    SymbolicUtils.Rewriters.Postwalk(
        x -> (x isa RawExpression && is_call_of(x, complex) && length(SymbolicUtils.arguments(x)) == 2) ?
            (a = SymbolicUtils.arguments(x); a[1] + im * a[2]) : x,
    ),
)
@inline lower_complex_slots(x) = COMPLEX_SLOT_REWRITER(x)

(D::Symbolics.Differential)(c::ExactScalar) = is_native(c) ? D(to_num(c)) : D(raw_rule(c))

function Symbolics.derivative(c::ExactScalar, var; simplify = false, kwargs...)
    is_native(c) && return CNUM_ZERO
    t = coeff_tail(c)
    if t isa RatFunc
        dn = Symbolics.derivative(poly_coeff(t.num), var; simplify, kwargs...)
        acc = if iszero(dn)
            CNUM_ZERO
        elseif is_polynomial(dn)
            ratfunc_build(coeff_as_poly(dn), copy(t.den))
        else
            dn / poly_coeff(den_product_poly(t.den))
        end
        for (f, e) in t.den
            df = Symbolics.derivative(poly_coeff(f), var; simplify, kwargs...)
            iszero(df) || (acc = acc - (to_cnum(e) * c * df) / poly_coeff(f))
        end
        return acc
    end
    return to_cnum(
        Symbolics.expand_derivatives(Symbolics.Differential(var)(raw_rule(c)), simplify; kwargs...),
    )
end
