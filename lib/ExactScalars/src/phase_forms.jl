const ScalarInput = Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}

@inline function factor_cnum(s::RawExpression, e::Rational{Int})::ExactScalar
    iszero(e) && return CNUM_ONE
    if is_radical_atom(s) && (e <= 0 || e >= 1)
        return csr_single_term_coeff(EXACT_ONE, RawExpression[s], Rational{Int}[e])
    end
    return poly_coeff(csr_unit_poly(s, e))
end

function hyperbolic_exp_poly(p::Poly, scalars::Vector{E})::ExactScalar where {E <: ExactGaussian}
    acc = CNUM_ONE
    @inbounds for i in eachindex(scalars)
        s = unpack_scalar(scalars[i])
        term = if s isa ExactGaussian && iszero(s.im)
            if csr_term_is_constant(p, i)
                raw_leaf(SymbolicUtils.term(exp, csr_term_to_raw(p, scalars, i); type = Real, shape = SCALAR_SHAPE), true)
            elseif isone(s.den) && typemin(Int) < s.re <= typemax(Int)
                pow_cnum_integer(to_cnum(exp(csr_factors_to_raw(p, i))), Int(s.re))
            else
                to_cnum(exp(csr_term_to_raw(p, scalars, i)))
            end
        else
            to_cnum(exp(csr_term_to_raw(p, scalars, i)))
        end
        acc = acc * term
    end
    return acc
end

function hyperbolic_exp(argument)::ExactScalar
    arg_c = to_cnum(argument)
    iszero(arg_c) && return CNUM_ONE
    t = coeff_tail(arg_c)
    return t isa Poly ? hyperbolic_exp_poly(t, t.scalars) : to_cnum(exp(argument))
end

struct ExponentialMapper{H} end

function (::ExponentialMapper{H})(u::RawExpression)::ExactScalar where {H}
    (SymbolicUtils.iscall(u) && length(SymbolicUtils.arguments(u)) == 1) || return to_cnum(u)
    op, argument = SymbolicUtils.operation(u), only(SymbolicUtils.arguments(u))
    if op === exp
        re, im_ = realimag(to_cnum(argument))
        if iszero_num(re) && SymbolicUtils.symtype(SymbolicUtils.unwrap(im_)) <: Real
            return phase_coeff(im_)
        end
        return H ? hyperbolic_exp(argument) : to_cnum(u)
    elseif op === cis
        return phase_coeff(argument)
    elseif op === cos
        p = phase_coeff(argument)
        return CNUM_HALF * (p + conj(p))
    elseif op === sin
        p = phase_coeff(argument)
        return CNUM_NEG_IM * CNUM_HALF * (p - conj(p))
    elseif H && (op === cosh || op === sinh)
        e = hyperbolic_exp(argument)
        return CNUM_HALF * (op === cosh ? (e + inv(e)) : (e - inv(e)))
    end
    return to_cnum(u)
end

function (m::ExponentialMapper{H})(symbol::RawExpression, exponent::Rational{Int})::ExactScalar where {H}
    convertible = denominator(exponent) == 1 && (
        is_call_of(symbol, cos) || is_call_of(symbol, sin) || is_call_of(symbol, cis) ||
            (H && (is_call_of(symbol, cosh) || is_call_of(symbol, sinh) || is_call_of(symbol, exp)))
    )
    return convertible ? pow_cnum_integer(m(symbol), numerator(exponent)) : factor_cnum(symbol, exponent)
end

function map_poly_factors(f::F, p::Poly, scalars::Vector{E})::ExactScalar where {F, E <: ExactGaussian}
    result = CNUM_ZERO
    @inbounds for i in eachindex(scalars)
        term = scalar_coeff(unpack_scalar(scalars[i]))
        for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
            term = term * f(p.vars[p.var_ids[k]], p.exps[k])
        end
        result = result + term
    end
    return result
end

@inline map_poly_factors(f::F, p::Poly) where {F} = map_poly_factors(f, p, p.scalars)

function exponential_form_mapped(m::ExponentialMapper{H}, c::ExactScalar)::ExactScalar where {H}
    tail = coeff_tail(c)
    tail isa Native && return c
    tail isa Poly && return map_poly_factors(m, tail)
    tail isa RatFunc && return map_ratfunc(p -> map_poly_factors(m, p), tail)
    return fold_tree(m, tail.expr)
end

exponential_form_impl(c::ExactScalar, hyperbolic::Bool)::ExactScalar =
    hyperbolic ? exponential_form_mapped(ExponentialMapper{true}(), c) :
    exponential_form_mapped(ExponentialMapper{false}(), c)

exponential_form(c::ExactScalar; hyperbolic::Bool = false) = exponential_form_impl(c, hyperbolic)

function trigonometric_factor(symbol::RawExpression, exponent::Rational{Int})
    (is_phase(symbol) && denominator(exponent) == 1) || return factor_cnum(symbol, exponent)
    angle, flipped = canonical_angle(Num(phase_argument(symbol)), numerator(exponent))
    return to_cnum(cos(angle)) + (flipped ? CNUM_NEG_IM : CNUM_IM) * to_cnum(sin(angle))
end

const TRIGONOMETRIC_REWRITER = SymbolicUtils.Rewriters.PassThrough(
    SymbolicUtils.Rewriters.Postwalk(
        x -> is_phase(x) ? (a = phase_argument(x); cos(a) + im * sin(a)) : x,
    ),
)

function trigonometric_form(c::ExactScalar)
    tail = coeff_tail(c)
    tail isa Native && return c
    tail isa RawSymbolicCoeff &&
        return raw_leaf(simplify_raw(SymbolicUtils.expand(TRIGONOMETRIC_REWRITER(tail.expr))))
    tail isa RatFunc && return map_ratfunc(p -> map_poly_factors(trigonometric_factor, p), tail)
    result = map_poly_factors(trigonometric_factor, tail)
    rt = coeff_tail(result)
    return rt isa RawSymbolicCoeff ? raw_leaf(normalize_phase(rt.expr)) : result
end

"""
    exponential_form(x; hyperbolic::Bool = false)

Rewrite cosines, sines, `cis`, and `exp(im * θ)` in `x` as exact unit phases
[`expim`](@ref). When `hyperbolic = true`, also rewrite `cosh`, `sinh`, and real
integer-scaled exponentials into powers of elementary exponentials.

# Examples

```jldoctest
julia> using ExactScalars: exponential_form

julia> @variables ω t;

julia> isequal(exponential_form(cos(ω * t)), (expim(ω * t) + expim(-ω * t)) / 2)
true
```

See also [`trigonometric_form`](@ref), [`expim`](@ref), [`phase_terms`](@ref).
"""
function exponential_form(x::Union{Num, SymbolicUtils.BasicSymbolic}; hyperbolic::Bool = false)
    u = SymbolicUtils.unwrap(x)
    u isa RawExpression || return to_cnum(u)
    return hyperbolic ? fold_tree(ExponentialMapper{true}(), u) :
        fold_tree(ExponentialMapper{false}(), u)
end
exponential_form(x::Number; hyperbolic::Bool = false) = x
exponential_form(x::Complex{Num}; hyperbolic::Bool = false) =
    exponential_form_impl(to_cnum(x), hyperbolic)

"""
    PhaseTerm

One Fourier component of a coefficient, as returned by [`phase_terms`](@ref).

It stands for `amplitude * expim(phase)`, with the fields `amplitude`, an `ExactScalar`,
and `phase`, a real symbolic expression.

See also [`phase_terms`](@ref).
"""
struct PhaseTerm
    amplitude::ExactScalar
    phase::Num
end

@inline constant_phase_term(c::ExactScalar) = PhaseTerm(c, NUM_ZERO)

@noinline no_phase_decomposition_error() = throw(
    ArgumentError("a phase occurs inside an operation with no finite phase decomposition"),
)
@noinline phase_denominator_error() = throw(
    ArgumentError("a phase-bearing denominator does not have a finite phase decomposition"),
)

contains_phase(x) = has_subterm(is_phase, x)

function csr_phase_term(p::Poly, scalars::Vector{E}, i::Int)::PhaseTerm where {E <: ExactGaussian}
    phase_k = csr_term_phase_pos(p, i)
    @inbounds for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
        k != phase_k && contains_phase(p.vars[p.var_ids[k]]) && no_phase_decomposition_error()
    end
    phase_k == 0 && return constant_phase_term(csr_extract_term_coeff(p, scalars, i))
    exponent = @inbounds p.exps[phase_k]
    denominator(exponent) == 1 || fractional_phase_error()
    phase = scale_expanded(Num(phase_argument(@inbounds p.vars[p.var_ids[phase_k]])), numerator(exponent))
    return PhaseTerm(csr_extract_term_coeff(p, scalars, i, phase_k), phase)
end

function multiply_phase_terms(left::Vector{PhaseTerm}, right::Vector{PhaseTerm})
    result = PhaseTerm[]
    sizehint!(result, length(left) * length(right))
    for a in left, b in right
        push!(result, PhaseTerm(a.amplitude * b.amplitude, expand(a.phase + b.phase)))
    end
    return merge_phase_terms!(result)
end

function merge_phase_terms!(terms::Vector{PhaseTerm})
    slot = Dict{Num, Int}()
    kept = 0
    for term in terms
        k = get(slot, term.phase, 0)
        if iszero(k)
            kept += 1
            terms[kept] = term
            slot[term.phase] = kept
        else
            terms[k] = PhaseTerm(terms[k].amplitude + term.amplitude, term.phase)
        end
    end
    resize!(terms, kept)
    return filter!(term -> !iszero(term.amplitude), terms)
end

raw_phase_terms(x::Number) = PhaseTerm[constant_phase_term(to_cnum(x))]
function raw_phase_terms(x::RawExpression)
    is_numeric_const(x) && return PhaseTerm[constant_phase_term(const_coeff(x))]
    if is_phase_power(x)
        argument, exponent = phase_power(x)
        return PhaseTerm[PhaseTerm(CNUM_ONE, scale_expanded(Num(argument), exponent))]
    end
    SymbolicUtils.iscall(x) || return PhaseTerm[constant_phase_term(to_cnum(x))]
    op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
    if op === (+)
        result = PhaseTerm[]
        for argument in args
            append!(result, raw_phase_terms(argument))
        end
        return result
    elseif op === (*)
        return foldl(
            (acc, f) -> multiply_phase_terms(acc, raw_phase_terms(f)), args;
            init = PhaseTerm[constant_phase_term(CNUM_ONE)],
        )
    elseif op === (/) && length(args) == 2
        contains_phase(args[2]) && phase_denominator_error()
        den_c = to_cnum(args[2])
        return PhaseTerm[PhaseTerm(term.amplitude / den_c, term.phase) for term in raw_phase_terms(args[1])]
    elseif op === (^) && length(args) == 2
        if is_const_int(args[2])
            exponent = const_int(args[2])
            if exponent < 0
                contains_phase(args[1]) && phase_denominator_error()
                return PhaseTerm[constant_phase_term(pow_cnum_integer(to_cnum(args[1]), exponent))]
            end
            return binary_pow(
                multiply_phase_terms, PhaseTerm[constant_phase_term(CNUM_ONE)],
                raw_phase_terms(args[1]), exponent,
            )
        end
        contains_phase(args[1]) && fractional_phase_error()
        return PhaseTerm[constant_phase_term(to_cnum(x))]
    elseif op === conj && length(args) == 1
        return PhaseTerm[PhaseTerm(conj(term.amplitude), -term.phase) for term in raw_phase_terms(only(args))]
    end
    contains_phase(x) && no_phase_decomposition_error()
    return PhaseTerm[constant_phase_term(to_cnum(x))]
end

function poly_phase_terms_typed(p::Poly, scalars::Vector{E})::Vector{PhaseTerm} where {E <: ExactGaussian}
    return merge_phase_terms!(PhaseTerm[csr_phase_term(p, scalars, i) for i in eachindex(scalars)])
end
poly_phase_terms(p::Poly) = poly_phase_terms_typed(p, p.scalars)

"""
    phase_terms(c) -> Vector{PhaseTerm}

Split a scalar coefficient into its Fourier components `amplitude * expim(phase)`.

Cosines and sines must be converted to phases first with [`exponential_form`](@ref). Throws
an `ArgumentError` if `c` is not a finite sum of phases.

# Examples

```jldoctest
julia> using ExactScalars: phase_terms, exponential_form

julia> @variables ω t g;

julia> c = exponential_form(g * cos(ω * t));

julia> length(phase_terms(c))
2
```

See also [`PhaseTerm`](@ref), [`exponential_form`](@ref), [`expim`](@ref).
"""
function phase_terms(c::ExactScalar)
    normalized = exponential_form(c)
    tail = coeff_tail(normalized)
    tail isa Native && return iszero(normalized) ? PhaseTerm[] : PhaseTerm[constant_phase_term(normalized)]
    tail isa Poly && return poly_phase_terms(tail)
    if tail isa RatFunc
        any(p -> any(contains_phase, p.first.vars), tail.den) && phase_denominator_error()
        return PhaseTerm[
            PhaseTerm(ratfunc_build(coeff_as_poly(pt.amplitude), copy(tail.den)), pt.phase)
                for pt in poly_phase_terms(tail.num)
        ]
    end
    return merge_phase_terms!(raw_phase_terms(tail.expr))
end

"""
    trigonometric_form(x)

Rewrite unit phases [`expim`](@ref)`(θ)` in `x` as ``\\cos \\theta + i \\sin \\theta`` so
opposite phases combine into real trigonometric functions.

# Examples

```jldoctest
julia> using ExactScalars: trigonometric_form

julia> @variables ω t;

julia> isequal(trigonometric_form(expim(ω * t) + expim(-ω * t)), 2 * cos(ω * t))
true
```

See also [`exponential_form`](@ref), [`expim`](@ref).
"""
trigonometric_form(x::Union{Num, SymbolicUtils.BasicSymbolic, Complex{Num}}) = trigonometric_form(to_cnum(x))
trigonometric_form(x::Number) = x
