"""
    expim(x)

Exact unit phase with real argument `x`.

`expim(x)` stands for ``e^{ix}`` and is kept as an exact symbol rather than a
generic exponential. Multiplying phases adds their arguments and opposite phases
cancel, so the factors produced by drives and frame changes do not pile up.

The argument has to be real; for a complex exponent use `exp`. Fractional powers
are refused, since they would have to pick a branch.

# Examples

```jldoctest
julia> using ExactScalars: expim

julia> using Symbolics: @variables

julia> @variables ω t θ;

julia> isequal(expim(ω * t) * expim(θ), expim(ω * t + θ))
true

julia> isone(conj(expim(ω * t)) * expim(ω * t))
true
```

See also [`trigonometric_form`](@ref), [`exponential_form`](@ref).
"""
expim(x::Real) = exp(im * x)
expim(x::Num) = phase_coeff(x)
expim(x::SymbolicUtils.BasicSymbolic) = phase_coeff(x)

@noinline nonreal_phase_argument(x) =
    throw(ArgumentError("`expim` requires a provably real argument; got `$x`"))
expim(x::Number) = nonreal_phase_argument(x)

@noinline fractional_phase_error() =
    throw(ArgumentError("a unit phase cannot have a fractional power"))

@inline is_call_of(x::SymbolicUtils.BasicSymbolic, op::F) where {F} =
    SymbolicUtils.iscall(x) && SymbolicUtils.operation(x) === op
@inline is_phase(b) = b isa RawExpression && is_call_of(b, expim)
@inline phase_argument(x::RawExpression) = only(SymbolicUtils.arguments(x))
@inline is_imaginary_unit(x) = isequal(x, Symbolics.IM)

const SCALAR_SHAPE = UnitRange{Int}[]
raw_complex(re, im) = SymbolicUtils.term(
    complex, SymbolicUtils.unwrap(re), SymbolicUtils.unwrap(im);
    type = Complex{Real}, shape = SCALAR_SHAPE,
)
expim_expanded(x) = SymbolicUtils.term(
    expim, SymbolicUtils.unwrap(x); type = Complex{Real}, shape = SCALAR_SHAPE,
)
expim_symbolic(x) = expim_expanded(expand(x))

SymbolicUtils.promote_symtype(::typeof(expim), ::SymbolicUtils.TypeT) = Complex{Real}
SymbolicUtils.promote_shape(::typeof(expim), ::SymbolicUtils.ShapeT) = SymbolicUtils.ShapeVecT()
Symbolics.@register_derivative expim(x) 1 im * expim_symbolic(x)

leading_sign(v) = 0
leading_sign(v::Num) = leading_sign(SymbolicUtils.unwrap(v))
leading_sign(v::Real) = isnan(v) ? 0 : Int(sign(v))
function leading_sign(u::RawExpression)
    SymbolicUtils.iscall(u) || return const_sign(u)
    op, args = SymbolicUtils.operation(u), SymbolicUtils.arguments(u)
    (op === (+) && !isempty(args)) && return leading_sign(args[1])
    if op === (*)
        for f in args
            s = const_sign(f)
            iszero(s) || return s
        end
        return 0
    elseif op === (/) && length(args) == 2
        s_num = leading_sign(args[1])
        iszero(s_num) && return 0
        s_den = leading_sign(args[2])
        return iszero(s_den) ? s_num : s_num * s_den
    end
    return const_sign(u)
end

function scale_expanded(a::Num, n::Int)
    isone(n) && return a
    raw = SymbolicUtils.unwrap(a)
    if is_call_of(raw, /) && length(SymbolicUtils.arguments(raw)) == 2
        args = SymbolicUtils.arguments(raw)
        return scale_expanded(Num(args[1]), n) / Num(args[2])
    end
    is_call_of(raw, +) || return n * a
    terms = SymbolicUtils.arguments(raw)
    result = n * Num(first(terms))
    for i in 2:length(terms)
        result += n * Num(terms[i])
    end
    return result
end

@inline unit_monomial_coeff(s::RawExpression, e::Rational{Int}) = poly_coeff(csr_unit_poly(s, e))

function validate_phase_arg(a::Num, u, check_real::Bool)::Union{Nothing, ExactScalar}
    if is_real_const(u)
        v = real_const_float(u)
        return iszero(v) ? CNUM_ONE : native(cis(v))
    end
    check_real && !(SymbolicUtils.symtype(u) <: Real) && return nonreal_phase_argument(a)
    return nothing
end

function phase_coeff_no_pi(a::Num, check_real::Bool = true)::ExactScalar
    c = validate_phase_arg(a, SymbolicUtils.unwrap(a), check_real)
    c !== nothing && return c
    angle, flipped = canonical_angle(a, 1)
    return unit_monomial_coeff(expim_expanded(angle), flipped ? (-1 // 1) : (1 // 1))
end

function phase_coeff(x, check_real::Bool = true)::ExactScalar
    a = Num(expand(x))
    u = SymbolicUtils.unwrap(a)
    c = validate_phase_arg(a, u, check_real)
    c !== nothing && return c
    found, pi_q, rest = split_pi_offset(u)
    if found
        if iszero(pi_q)
            return is_const_zero(rest) ? CNUM_ONE : phase_coeff_no_pi(Num(rest), check_real)
        end
        folded = expim_pi(pi_q)
        return is_const_zero(rest) ? folded : poly_or_native_mul(folded, phase_coeff_no_pi(Num(rest), check_real))
    end
    return phase_coeff_no_pi(a, check_real)
end

function canonical_angle(argument::Num, n::Int)
    angle = scale_expanded(argument, n)
    return leading_sign(angle) < 0 ? (scale_expanded(angle, -1), true) : (angle, false)
end

@inline function is_phase_power(x::RawExpression)
    is_phase(x) && return true
    is_call_of(x, ^) || return false
    args = SymbolicUtils.arguments(x)
    return length(args) == 2 && is_phase(args[1]) && is_const_int(args[2])
end
@inline function phase_power(x::RawExpression)
    is_phase(x) && return (phase_argument(x), 1)
    args = SymbolicUtils.arguments(x)
    return (phase_argument(args[1]), const_int(args[2]))
end

function split_phase_factors(factors)
    ordinary, angle, phase_factors, changed = RawExpression[], RAW_ZERO, 0, false
    for factor in factors
        if is_phase_power(factor)
            argument, exponent = phase_power(factor)
            angle += exponent * argument
            phase_factors += 1
            changed |= exponent != 1
        else
            push!(ordinary, factor)
        end
    end
    return (ordinary, angle, phase_factors, changed)
end

function rewrite_phase(x::RawExpression)
    SymbolicUtils.iscall(x) || return x
    op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
    if length(args) == 1 && is_phase(args[1])
        argument = phase_argument(args[1])
        op === conj && return expim_expanded(-argument)
        op === real && return cos(argument)
        op === imag && return sin(argument)
        (op === abs || op === abs2) && return RAW_ONE
    elseif op === (/) && length(args) == 2
        den = args[2]
        factors = is_call_of(den, *) ? SymbolicUtils.arguments(den) : (den,)
        any(is_phase_power, factors) || return x
        ordinary, angle, _, _ = split_phase_factors(factors)
        amplitude = isempty(ordinary) ? args[1] : args[1] / foldl(*, ordinary; init = RAW_ONE)
        return amplitude * expim_expanded(SymbolicUtils.expand(-angle))
    elseif op === (*)
        ordinary, angle, phase_factors, changed = split_phase_factors(args)
        (phase_factors >= 2 || changed) || return x
        expanded_angle = SymbolicUtils.expand(angle)
        no_phase = is_const_zero(expanded_angle)
        isempty(ordinary) && return no_phase ? RAW_ONE : expim_expanded(expanded_angle)
        amplitude = foldl(*, ordinary; init = RAW_ONE)
        no_phase && return amplitude
        amp = SymbolicUtils.symtype(amplitude) <: Real ? raw_complex(amplitude, 0 // 1) : amplitude
        return amp * expim_expanded(expanded_angle)
    elseif op === (^) && length(args) == 2 && is_phase(args[1]) && is_const_int(args[2])
        exponent = const_int(args[2])
        return iszero(exponent) ? RAW_ONE :
            expim_expanded(SymbolicUtils.expand(exponent * phase_argument(args[1])))
    end
    return x
end

const PHASE_NORMALIZER = SymbolicUtils.Rewriters.PassThrough(
    SymbolicUtils.Rewriters.Fixpoint(SymbolicUtils.Rewriters.Postwalk(rewrite_phase)),
)

normalize_phase(x::RawExpression) = PHASE_NORMALIZER(x)
simplify_raw(x; kwargs...) = normalize_phase(SymbolicUtils.simplify(normalize_phase(x); kwargs...))

@noinline function canonical_phase_factors!(
        ::Type{E},
        scalar::Union{ComplexF64, E},
        syms::Vector{RawExpression},
        exps::Vector{Rational{Int}},
    )::Tuple{Union{ComplexF64, E}, Vector{RawExpression}, Vector{Rational{Int}}} where {E <: ExactGaussian}
    flip = all(i -> !is_phase(syms[i]) || exps[i] < 0, eachindex(syms))
    angle = NUM_ZERO
    nsyms, nexps = RawExpression[], Rational{Int}[]
    sizehint!(nsyms, length(syms) + 2)
    sizehint!(nexps, length(exps) + 2)
    @inbounds for i in eachindex(syms)
        symbol, exponent = syms[i], exps[i]
        if is_phase(symbol)
            denominator(exponent) == 1 || fractional_phase_error()
            term = scale_expanded(Num(phase_argument(symbol)), flip ? -numerator(exponent) : numerator(exponent))
            angle = iszero_num(angle) ? term : angle + term
        else
            push!(nsyms, symbol)
            push!(nexps, exponent)
        end
    end
    u = SymbolicUtils.unwrap(angle)
    found, pi_q, rest_u = split_pi_offset(u)
    rem_u = u
    if found && 4 % denominator(pi_q) == 0
        if !iszero(pi_q)
            pi_fac = expim_pi(flip ? -pi_q : pi_q)
            if pi_fac.tail isa Native
                scalar = scalar_mul(scalar, as_tier(E, native_scalar(pi_fac)))
            else
                p = pi_fac.tail::Poly
                scalar = scalar_mul(scalar, as_tier(E, csr_term_scalar(p, 1)))
                @inbounds for k in Int(p.offsets[1]):(Int(p.offsets[2]) - 1)
                    push!(nsyms, p.vars[p.var_ids[k]])
                    push!(nexps, p.exps[k])
                end
            end
        end
        rem_u = rest_u
    end
    if !is_const_zero(rem_u)
        phase = phase_coeff_no_pi(Num(rem_u), false)
        if phase.tail isa Native
            unit = flip ? conj(native_scalar(phase)) : native_scalar(phase)
            scalar = scalar_mul(scalar, as_tier(E, unit))
        else
            p = phase.tail::Poly
            push!(nsyms, only(p.vars))
            push!(nexps, flip ? -only(p.exps) : only(p.exps))
        end
    end
    msyms, mexps = merge_factor_list(nsyms, nexps)
    return (scalar, msyms, mexps)
end

@inline unit_modulus(z::ComplexF64) = abs(abs2(z) - 1.0) <= 4 * eps(1.0)
@inline unit_modulus(z::ExactComplex) =
    widemul(z.re, z.re) + widemul(z.im, z.im) == widemul(z.den, z.den)
@inline unit_modulus(z::BigExactComplex) = isone(abs2(z))

is_pure_phase(c::ExactScalar) = c.tail isa Poly && is_pure_phase(c.tail)
function is_pure_phase(tail::Poly)::Bool
    return poly_nterms(tail) == 1 && csr_term_length(tail, 1) == 1 &&
        !iszero(@inbounds tail.var_flags[tail.var_ids[1]] & VAR_PHASE) &&
        denominator(@inbounds tail.exps[1]) == 1 &&
        unit_modulus(csr_term_scalar(tail, 1))
end

function split_phase_sign(arg)
    neg = leading_sign(arg) < 0
    return neg, neg ? SymbolicUtils.unwrap(expand(-arg)) : arg
end

function SymbolicUtils.show_call(io::IO, ::typeof(expim), x::SymbolicUtils.BasicSymbolic; kw...)
    neg, body = split_phase_sign(only(SymbolicUtils.arguments(x)))
    write(io, neg ? "exp(-im*" : "exp(im*")
    brace = is_call_of(body, +)
    brace && write(io, "(")
    print(io, body)
    brace && write(io, ")")
    write(io, ")")
    return io
end
