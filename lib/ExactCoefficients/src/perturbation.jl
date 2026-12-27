# Perturbation-theory inspection, exact rational powers/radicals, deterministic ordering,
# and AD-safe numeric lowering for `ExactCoefficients.Coeff`.

#########################
#  Universal Constructors & Exact Rational Powers
#########################

Coeff(x::Coeff) = x
Coeff(x::GaussianRational) = scalar_coeff(x)
Coeff(x::SymbolicUtils.BasicSymbolic) = to_cnum(x)

Base.://(a::Coeff, b::Coeff) = a / b
Base.://(a::Coeff, b::CoeffOperand) = a / to_cnum(b)
Base.://(a::CoeffOperand, b::Coeff) = to_cnum(a) / b

function expim(c::Coeff)::Coeff
    cnum_is_real(c) || nonreal_phase_argument(c)
    return phase_coeff(raw_tail(c))
end

function raw_pow_fallback(base::Coeff, r::Rational{Int})::RawExpression
    return SymbolicUtils.term(^, raw_tail(base), r; type = Complex{Real}, shape = SCALAR_SHAPE)
end

function monomial_rational_power(m::Monomial, r::Rational{Int})::Coeff
    scalar = monomial_scalar(m)
    fb = raw_power(term_to_raw(m), r)
    if any(is_phase, m.syms)
        length(m.syms) == 1 && isone(scalar) && fractional_phase_error()
        return raw_leaf(fb)
    end
    iszero(imag(scalar)) || return raw_leaf(fb)
    value = real(scalar)
    if value < 0
        if isempty(m.syms) && denominator(r) == 2
            value isa Float64 && return native(ComplexF64(value)^Float64(r))
            return negative_radical(Rational{BigInt}(value), r, fb, false)
        end
        return raw_leaf(fb)
    end
    magnitude = if value isa Float64
        native(ComplexF64(value^Float64(r)))
    else
        numeric_radical(Rational{BigInt}(value), r, fb)
    end
    is_raw_coeff(magnitude) && return raw_leaf(fb)
    isempty(m.syms) && return magnitude
    # Distributing a fractional power is sound over positive prime radical atoms and at
    # most one bare unit-exponent symbolic factor (matching recognize.jl:145-160).
    nonradical_count = 0
    @inbounds for i in eachindex(m.syms)
        is_radical_atom(m.syms[i]) && continue
        nonradical_count += 1
        (nonradical_count > 1 || m.exps[i] != 1) && return raw_leaf(fb)
    end
    new_exps = Rational{Int}[e * r for e in m.exps]
    return magnitude * tiered(monomial_terms, EXACT_ONE, copy(m.syms), new_exps)
end

function Base.:^(base::Coeff, e::Rational)::Coeff
    r = Rational{Int}(e)
    isone(denominator(r)) && return pow_cnum_integer(base, Int(numerator(r)))
    iszero(base) && return r > 0 ? CNUM_ZERO : throw(DivideError())
    t = coeff_tail(base)
    if t isa Native
        z = native_scalar(base)
        z isa ComplexF64 && return native(z^Float64(r))
        if iszero(z.im)
            q = Rational{BigInt}(z.re, z.den)
            fb = raw_pow_fallback(base, r)
            q >= 0 && return numeric_radical(q, r, fb)
            denominator(r) == 2 && return negative_radical(q, r, fb, false)
            return raw_leaf(fb)
        end
        if r == 1 // 2
            denested = denest_gaussian_sqrt(z)
            denested !== nothing && return denested
        end
        return raw_leaf(raw_pow_fallback(base, r))
    elseif t isa Poly
        if length(t.terms) == 1
            m = only(t.terms)
            if r == 1 // 2 && isempty(m.syms)
                s = monomial_scalar(m)
                if s isa ExactScalar && !iszero(s.im)
                    denested = denest_gaussian_sqrt(s)
                    denested !== nothing && return denested
                end
            end
            return monomial_rational_power(m, r)
        elseif r == 1 // 2 && length(t.terms) == 2
            denested = denest_quadratic_sqrt(t)
            denested !== nothing && return denested
        end
    end
    return raw_leaf(raw_pow_fallback(base, r))
end

Base.sqrt(c::Coeff)::Coeff = c^(1 // 2)

#########################
#  Deterministic Total Ordering (`Base.isless`)
#########################

@inline function coeff_order_rank(c::Coeff)::Int
    t = coeff_tail(c)
    t isa Native && return 0
    t isa Poly && return is_constant_poly(t) ? 0 : 1
    t isa RatFunc && return 2
    return 3
end

@inline function constant_coeff_scalar(c::Coeff)::CoeffScalar
    t = c.tail
    t isa Native && return native_scalar(c)
    return monomial_scalar((t::Poly).terms[1])
end

function Base.isless(a::Coeff, b::Coeff)::Bool
    ra, rb = coeff_order_rank(a), coeff_order_rank(b)
    ra == rb || return ra < rb
    if ra == 0
        return scalar_isless(constant_coeff_scalar(a), constant_coeff_scalar(b))
    elseif ra == 1
        return poly_isless(a.tail::Poly, b.tail::Poly)
    elseif ra == 2
        return ratfunc_isless(coeff_tail(a)::RatFunc, coeff_tail(b)::RatFunc)
    end
    ta, tb = coeff_tail(a)::RawSymbolicCoeff, coeff_tail(b)::RawSymbolicCoeff
    isequal(ta.expr, tb.expr) && return ta.known_real < tb.known_real
    return atom_less(ta.expr, tb.expr)
end

#########################
#  AD-Safe Numeric Lowering (`scalar_value`)
#########################

@inline exact_real_to(::Type{R}, num::Integer, den::Integer) where {R <: Base.IEEEFloat} =
    R(num // den)
@inline exact_real_to(::Type{R}, num::Integer, den::Integer) where {R <: Real} =
    convert(R, num) / convert(R, den)

"""
    scalar_value(::Type{T}, x[, env])

AD-safe, precision-preserving numeric lowering of a [`GaussianRational`](@ref) or
[`Coeff`](@ref) into target numeric type `T` (`Float64`, `Float32`, `BigFloat`,
`Complex{R}`, `ForwardDiff.Dual`, etc.) without intermediate `Float64` casts.

When `env` (an `AbstractDict` mapping variables or `Symbol`s to values) is supplied,
symbolic variables in polynomial or raw symbolic `Coeff` values are evaluated directly
in type `T`.
"""
@inline function scalar_value(::Type{R}, z::GaussianRational)::R where {R <: Real}
    iszero(z.im) || throw(InexactError(:scalar_value, R, z))
    return exact_real_to(R, z.re, z.den)
end

@inline function scalar_value(::Type{Complex{R}}, z::GaussianRational)::Complex{R} where {R <: Real}
    return Complex{R}(exact_real_to(R, z.re, z.den), exact_real_to(R, z.im, z.den))
end

@inline function scalar_to_target(::Type{R}, z::ComplexF64)::R where {R <: Real}
    iszero(imag(z)) || throw(InexactError(:scalar_value, R, z))
    return convert(R, real(z))
end
@inline function scalar_to_target(::Type{Complex{R}}, z::ComplexF64)::Complex{R} where {R <: Real}
    return Complex{R}(convert(R, real(z)), convert(R, imag(z)))
end
@inline scalar_to_target(::Type{T}, z::GaussianRational) where {T <: Number} =
    scalar_value(T, z)

@inline real_base_type(::Type{R}) where {R <: Real} = R
@inline real_base_type(::Type{Complex{R}}) where {R <: Real} = R

function eval_radical_power(::Type{T}, p::RadicalPrime, e::Rational{Int})::T where {T <: Number}
    R = real_base_type(T)
    base = convert(R, p)
    val = if e == 1 // 2
        sqrt(base)
    elseif e == -1 // 2
        inv(sqrt(base))
    elseif e == 1 // 3
        cbrt(base)
    else
        base^exact_real_to(R, numerator(e), denominator(e))
    end
    return convert(T, val)
end

function try_lookup_env(env::AbstractDict, sym::RawExpression)
    haskey(env, sym) && return (true, env[sym])
    n = Num(sym)
    haskey(env, n) && return (true, env[n])
    if SymbolicUtils.issym(sym)
        sname = nameof(sym)
        haskey(env, sname) && return (true, env[sname])
    end
    return (false, nothing)
end

function eval_const_to(::Type{T}, v)::T where {T <: Number}
    R = real_base_type(T)
    v isa Rational && return convert(T, exact_real_to(R, numerator(v), denominator(v)))
    if v isa Complex{<:Rational}
        re = exact_real_to(R, numerator(real(v)), denominator(real(v)))
        im_ = exact_real_to(R, numerator(imag(v)), denominator(imag(v)))
        T <: Real && !iszero(im_) && throw(InexactError(:scalar_value, T, v))
        return T <: Real ? convert(T, re) : Complex{R}(re, im_)
    end
    if v isa Complex && T <: Real
        iszero(imag(v)) || throw(InexactError(:scalar_value, T, v))
        return convert(T, real(v))
    end
    return convert(T, v)
end

function eval_power_in_target(::Type{T}, base::T, exponent::Rational{Int})::T where {T <: Number}
    R = real_base_type(T)
    isone(denominator(exponent)) && return base^Int(numerator(exponent))
    exponent == 1 // 2 && return sqrt(base)
    exponent == -1 // 2 && return inv(sqrt(base))
    if T <: Real && exponent == 1 // 3
        return cbrt(base)
    end
    return base^exact_real_to(R, numerator(exponent), denominator(exponent))
end

function eval_raw(::Type{T}, x::RawExpression, env::Union{Nothing, AbstractDict})::T where {T <: Number}
    if env !== nothing
        found, val = try_lookup_env(env, x)
        found && return convert(T, val)
    end
    if is_radical_atom(x)
        return convert(T, convert(real_base_type(T), x.val::RadicalPrime))
    elseif is_imaginary_unit(x)
        T <: Real && throw(InexactError(:scalar_value, T, im))
        return convert(T, im)
    elseif SymbolicUtils.isconst(x)
        return with_const(v -> eval_const_to(T, v), x)
    elseif SymbolicUtils.issym(x)
        env === nothing && throw(
            ArgumentError(
                "cannot lower symbolic variable `$(x)` in `scalar_value` without an `env` dictionary",
            ),
        )
        throw(KeyError(x))
    end
    SymbolicUtils.iscall(x) || throw(ArgumentError("cannot evaluate `$(x)` in `scalar_value`"))
    op = SymbolicUtils.operation(x)
    args = SymbolicUtils.arguments(x)
    if op === (+)
        acc = zero(T)
        for a in args
            acc += eval_raw(T, a, env)
        end
        return acc
    elseif op === (*)
        acc = one(T)
        for a in args
            acc *= eval_raw(T, a, env)
        end
        return acc
    elseif op === (-)
        length(args) == 1 && return -eval_raw(T, args[1], env)
        return eval_raw(T, args[1], env) - eval_raw(T, args[2], env)
    elseif op === (/) && length(args) == 2
        return eval_raw(T, args[1], env) / eval_raw(T, args[2], env)
    elseif op === (^) && length(args) == 2
        base = eval_raw(T, args[1], env)
        if is_const_int(args[2])
            return base^const_int(args[2])
        elseif is_rational_exponent(args[2])
            return eval_power_in_target(T, base, rational_exponent(args[2]))
        end
        return base^eval_raw(T, args[2], env)
    elseif op === expim && length(args) == 1
        R = real_base_type(T)
        angle = eval_raw(R, only(args), env)
        val = complex(cos(angle), sin(angle))
        if T <: Real
            iszero(imag(val)) || throw(InexactError(:scalar_value, T, val))
            return convert(T, real(val))
        end
        return convert(T, val)
    elseif op === complex && length(args) == 2
        R = real_base_type(T)
        re = eval_raw(R, args[1], env)
        im_ = eval_raw(R, args[2], env)
        if T <: Real
            iszero(im_) || throw(InexactError(:scalar_value, T, complex(re, im_)))
            return convert(T, re)
        end
        return Complex{R}(re, im_)
    elseif length(args) == 1
        arg = only(args)
        if op === identity
            return eval_raw(T, arg, env)
        elseif op === conj
            return conj(eval_raw(T, arg, env))
        elseif op === real
            return convert(T, real(eval_raw(Complex{real_base_type(T)}, arg, env)))
        elseif op === imag
            return convert(T, imag(eval_raw(Complex{real_base_type(T)}, arg, env)))
        elseif op === abs
            return convert(T, abs(eval_raw(Complex{real_base_type(T)}, arg, env)))
        elseif op === abs2
            return convert(T, abs2(eval_raw(Complex{real_base_type(T)}, arg, env)))
        elseif op === cos
            return cos(eval_raw(T, arg, env))
        elseif op === sin
            return sin(eval_raw(T, arg, env))
        elseif op === tan
            return tan(eval_raw(T, arg, env))
        elseif op === cosh
            return cosh(eval_raw(T, arg, env))
        elseif op === sinh
            return sinh(eval_raw(T, arg, env))
        elseif op === tanh
            return tanh(eval_raw(T, arg, env))
        elseif op === exp
            return exp(eval_raw(T, arg, env))
        elseif op === log
            return log(eval_raw(T, arg, env))
        elseif op === sqrt
            return sqrt(eval_raw(T, arg, env))
        elseif op === cbrt
            val = eval_raw(T, arg, env)
            return T <: Real ? cbrt(val) : val^exact_real_to(real_base_type(T), 1, 3)
        elseif op === cis
            val = cis(eval_raw(real_base_type(T), arg, env))
            if T <: Real
                iszero(imag(val)) || throw(InexactError(:scalar_value, T, val))
                return convert(T, real(val))
            end
            return convert(T, val)
        end
    end
    throw(ArgumentError("unsupported operation `$(op)` in `scalar_value` for `$(x)`"))
end

function eval_monomial_value(
        ::Type{T}, m::Monomial, env::Union{Nothing, AbstractDict},
    )::T where {T <: Number}
    acc = scalar_to_target(T, monomial_scalar(m))
    @inbounds for i in eachindex(m.syms)
        s = m.syms[i]
        e = m.exps[i]
        if is_radical_atom(s)
            acc *= eval_radical_power(T, s.val::RadicalPrime, e)
        else
            v = eval_raw(T, s, env)
            acc *= eval_power_in_target(T, v, e)
        end
    end
    return acc
end

function eval_poly_value(
        ::Type{T}, terms::Vector{Monomial{E}}, env::Union{Nothing, AbstractDict},
    )::T where {T <: Number, E <: ExactScalar}
    acc = zero(T)
    @inbounds for m in terms
        acc += eval_monomial_value(T, m, env)
    end
    return acc
end

function eval_ratfunc_value(
        ::Type{T}, r::RatFunc, env::Union{Nothing, AbstractDict},
    )::T where {T <: Number}
    num = eval_poly_value(T, r.num.terms, env)
    den = one(T)
    for (f, e) in r.den
        v = eval_poly_value(T, f.terms, env)
        den *= e == 1 ? v : v^e
    end
    return num / den
end

function scalar_value(::Type{T}, c::Coeff)::T where {T <: Number}
    t = coeff_tail(c)
    t isa Native && return scalar_to_target(T, native_scalar(c))
    t isa Poly && return eval_poly_value(T, t.terms, nothing)
    t isa RatFunc && return eval_ratfunc_value(T, t, nothing)
    return eval_raw(T, (t::RawSymbolicCoeff).expr, nothing)
end

function scalar_value(::Type{T}, c::Coeff, env::AbstractDict)::T where {T <: Number}
    t = coeff_tail(c)
    t isa Native && return scalar_to_target(T, native_scalar(c))
    t isa Poly && return eval_poly_value(T, t.terms, env)
    t isa RatFunc && return eval_ratfunc_value(T, t, env)
    return eval_raw(T, (t::RawSymbolicCoeff).expr, env)
end

#########################
#  Perturbation & Laurent-Polynomial Inspection API
#########################

@inline function unwrap_var_atom(v)::RawExpression
    if v isa RawExpression
        return v
    elseif v isa Num
        return SymbolicUtils.unwrap(v)
    elseif v isa Coeff
        t = v.tail
        if t isa Poly && length(t.terms) == 1
            m = only(t.terms)
            if length(m.syms) == 1 && isone(m.exps[1]) && isone(monomial_scalar(m))
                return m.syms[1]
            end
        end
        throw(ArgumentError("expected a single bare symbolic variable, got `$v`"))
    end
    return throw(ArgumentError("expected a symbolic variable, got `$(typeof(v))`: `$v`"))
end

"""
    variables(c::Coeff)::Vector{RawExpression}

Return the unique non-radical symbolic variable atoms occurring in `c`.
"""
function collect_poly_vars!(out::Vector{RawExpression}, p::Poly)
    for m in p.terms
        for s in m.syms
            is_radical_atom(s) && continue
            any(x -> x === s, out) || push!(out, s)
        end
    end
    return out
end

function variables(c::Coeff)::Vector{RawExpression}
    t = coeff_tail(c)
    out = RawExpression[]
    t isa Native && return out
    if t isa Poly
        return collect_poly_vars!(out, t)
    elseif t isa RatFunc
        collect_poly_vars!(out, t.num)
        for (f, _) in t.den
            collect_poly_vars!(out, f)
        end
        return out
    end
    collect_raw_vars!(out, t.expr)
    return out
end

function collect_raw_vars!(out::Vector{RawExpression}, x::RawExpression)
    if SymbolicUtils.issym(x)
        any(y -> y === x, out) || push!(out, x)
        return out
    elseif SymbolicUtils.iscall(x)
        for arg in SymbolicUtils.arguments(x)
            arg isa RawExpression && collect_raw_vars!(out, arg)
        end
    end
    return out
end

function monomial_coeff(m::Monomial{E})::Coeff where {E <: ExactScalar}
    isempty(m.syms) && return scalar_coeff(monomial_scalar(m))
    return from_poly(Monomial{E}[m])
end

"""
    poly_terms(c::Coeff)::Vector{Coeff}

Split `c` into its canonical monomial `Coeff` summands. Returns an empty vector for `0`.
"""
function poly_terms(c::Coeff)::Vector{Coeff}
    iszero(c) && return Coeff[]
    t = c.tail
    t isa Native && return Coeff[c]
    t isa Poly && return split_poly_terms(t.terms)
    return Coeff[c]
end

function split_poly_terms(terms::Vector{Monomial{E}})::Vector{Coeff} where {E <: ExactScalar}
    out = Vector{Coeff}(undef, length(terms))
    @inbounds for i in eachindex(terms)
        out[i] = monomial_coeff(terms[i])
    end
    return out
end

@inline function monomial_exponent(m::Monomial, atom::RawExpression)::Rational{Int}
    @inbounds for i in eachindex(m.syms)
        m.syms[i] === atom && return m.exps[i]
    end
    return 0 // 1
end

function poly_extremal_exponent(
        terms::Vector{Monomial{E}}, atom::RawExpression, take_max::Bool,
    )::Rational{Int} where {E <: ExactScalar}
    best = monomial_exponent(terms[1], atom)
    @inbounds for i in 2:length(terms)
        e = monomial_exponent(terms[i], atom)
        if take_max ? (e > best) : (e < best)
            best = e
        end
    end
    return best
end

"""
    max_exponent(c::Coeff, var)::Rational{Int}

Return the highest exact rational power of `var` appearing in polynomial `Coeff` `c`
(useful for large-`N` power counting and perturbation order extraction).
"""
function den_depends_on_atom(den::DenFactors, atom::RawExpression)::Bool
    return any(p -> poly_depends_on(p.first, atom), den)
end

function max_exponent(c::Coeff, var)::Rational{Int}
    iszero(c) && throw(ArgumentError("max_exponent is undefined for zero Coeff"))
    atom = unwrap_var_atom(var)
    t = coeff_tail(c)
    t isa Native && return 0 // 1
    t isa Poly && return poly_extremal_exponent(t.terms, atom, true)
    if t isa RatFunc && !den_depends_on_atom(t.den, atom)
        return poly_extremal_exponent(t.num.terms, atom, true)
    end
    return throw(ArgumentError("max_exponent requires a polynomial Coeff (or a RatFunc whose denominator is independent of `$var`), got `$c`"))
end

"""
    min_exponent(c::Coeff, var)::Rational{Int}

Return the lowest exact rational power of `var` appearing in polynomial `Coeff` `c`.
"""
function min_exponent(c::Coeff, var)::Rational{Int}
    iszero(c) && throw(ArgumentError("min_exponent is undefined for zero Coeff"))
    atom = unwrap_var_atom(var)
    t = coeff_tail(c)
    t isa Native && return 0 // 1
    t isa Poly && return poly_extremal_exponent(t.terms, atom, false)
    if t isa RatFunc && !den_depends_on_atom(t.den, atom)
        return poly_extremal_exponent(t.num.terms, atom, false)
    end
    return throw(ArgumentError("min_exponent requires a polynomial Coeff (or a RatFunc whose denominator is independent of `$var`), got `$c`"))
end

function truncate_poly_terms(
        terms::Vector{Monomial{E}},
        atom::RawExpression,
        min_exp::Union{Nothing, Rational{Int}},
        max_exp::Union{Nothing, Rational{Int}},
    )::Coeff where {E <: ExactScalar}
    kept = Monomial{E}[]
    @inbounds for m in terms
        e = monomial_exponent(m, atom)
        min_exp !== nothing && e < min_exp && continue
        max_exp !== nothing && e > max_exp && continue
        push!(kept, m)
    end
    return from_poly(kept)
end

"""
    truncate_exponent(c::Coeff, var; min=nothing, max=nothing)::Coeff

Retain only monomials of polynomial `Coeff` `c` whose exponent of `var` satisfies
`min <= exponent <= max`.
"""
function truncate_exponent(
        c::Coeff,
        var;
        min::Union{Nothing, Integer, Rational} = nothing,
        max::Union{Nothing, Integer, Rational} = nothing,
    )::Coeff
    iszero(c) && return CNUM_ZERO
    atom = unwrap_var_atom(var)
    min_r = min === nothing ? nothing : Rational{Int}(min)
    max_r = max === nothing ? nothing : Rational{Int}(max)
    t = coeff_tail(c)
    if t isa Native
        min_r !== nothing && (0 // 1) < min_r && return CNUM_ZERO
        max_r !== nothing && (0 // 1) > max_r && return CNUM_ZERO
        return c
    elseif t isa Poly
        return truncate_poly_terms(t.terms, atom, min_r, max_r)
    elseif t isa RatFunc && !den_depends_on_atom(t.den, atom)
        kept = truncate_poly_terms(t.num.terms, atom, min_r, max_r)
        iszero(kept) && return CNUM_ZERO
        return ratfunc_build(coeff_as_poly(kept), copy(t.den))
    end
    return throw(ArgumentError("truncate_exponent requires a polynomial Coeff (or a RatFunc whose denominator is independent of `$var`), got `$c`"))
end

function parse_monomial_pattern(mono)::Tuple{Vector{RawExpression}, Vector{Rational{Int}}}
    cm = to_cnum(mono)
    t = cm.tail
    if t isa Native
        isone(native_scalar(cm)) || throw(
            ArgumentError("expected a unit-coefficient monomial pattern, got `$mono`"),
        )
        return (RawExpression[], Rational{Int}[])
    elseif t isa Poly && length(t.terms) == 1
        m = only(t.terms)
        isone(monomial_scalar(m)) || throw(
            ArgumentError("expected a unit-coefficient monomial pattern, got `$mono`"),
        )
        syms = RawExpression[]
        exps = Rational{Int}[]
        for i in eachindex(m.syms)
            is_radical_atom(m.syms[i]) && throw(
                ArgumentError("monomial pattern cannot contain numeric radicals: `$mono`"),
            )
            push!(syms, m.syms[i])
            push!(exps, m.exps[i])
        end
        return (syms, exps)
    end
    return throw(ArgumentError("expected a single monomial pattern, got `$mono`"))
end

function resolve_check_vars(
        pat_syms::Vector{RawExpression}, vars,
    )::Vector{RawExpression}
    vars === nothing && return pat_syms
    out = copy(pat_syms)
    for v in vars
        a = unwrap_var_atom(v)
        any(x -> x === a, out) || push!(out, a)
    end
    return out
end

function monomial_matches_pattern(
        m::Monomial,
        pat_syms::Vector{RawExpression},
        pat_exps::Vector{Rational{Int}},
        check_vars::Vector{RawExpression},
    )::Bool
    @inbounds for i in eachindex(pat_syms)
        monomial_exponent(m, pat_syms[i]) == pat_exps[i] || return false
    end
    @inbounds for v in check_vars
        any(x -> x === v, pat_syms) && continue
        iszero(monomial_exponent(m, v)) || return false
    end
    return true
end

function strip_monomial_pattern(
        m::Monomial{E}, pat_syms::Vector{RawExpression},
    )::Monomial{E} where {E <: ExactScalar}
    isempty(pat_syms) && return m
    nsyms = RawExpression[]
    nexps = Rational{Int}[]
    @inbounds for i in eachindex(m.syms)
        s = m.syms[i]
        any(x -> x === s, pat_syms) && continue
        push!(nsyms, s)
        push!(nexps, m.exps[i])
    end
    return Monomial{E}(monomial_scalar(m), nsyms, nexps)
end

function extract_poly_sector(
        terms::Vector{Monomial{E}},
        pat_syms::Vector{RawExpression},
        pat_exps::Vector{Rational{Int}},
        check_vars::Vector{RawExpression},
        strip::Bool,
    )::Coeff where {E <: ExactScalar}
    kept = Monomial{E}[]
    @inbounds for m in terms
        monomial_matches_pattern(m, pat_syms, pat_exps, check_vars) || continue
        push!(kept, strip ? strip_monomial_pattern(m, pat_syms) : m)
    end
    return from_poly(kept)
end

"""
    sector(c::Coeff, mono; vars=nothing)::Coeff

Return the sub-expression of polynomial `Coeff` `c` matching the exact variable powers of
`mono`, preserving `mono` (so `c == sum(sector(c, m; vars) for m in ...)`).

When `vars` is omitted, matches every variable appearing in `mono`. When `vars` is given,
every variable in `vars` not in `mono` must appear with exponent `0`.
"""
function sector(c::Coeff, mono; vars = nothing)::Coeff
    iszero(c) && return CNUM_ZERO
    pat_syms, pat_exps = parse_monomial_pattern(mono)
    check_vars = resolve_check_vars(pat_syms, vars)
    t = coeff_tail(c)
    if t isa Native
        return isempty(pat_syms) ? c : CNUM_ZERO
    elseif t isa Poly
        return extract_poly_sector(t.terms, pat_syms, pat_exps, check_vars, false)
    elseif t isa RatFunc && !any(v -> den_depends_on_atom(t.den, v), check_vars)
        kept = extract_poly_sector(t.num.terms, pat_syms, pat_exps, check_vars, false)
        iszero(kept) && return CNUM_ZERO
        return ratfunc_build(coeff_as_poly(kept), copy(t.den))
    end
    return throw(ArgumentError("sector requires a polynomial Coeff (or a RatFunc whose denominator is independent of the matched variables), got `$c`"))
end

"""
    coeff(c::Coeff, mono; vars=nothing)::Coeff

Extract the coefficient multiplying monomial `mono` in polynomial `Coeff` `c`, stripping
`mono`. See [`sector`](@ref) for `vars` semantics.
"""
function coeff(c::Coeff, mono; vars = nothing)::Coeff
    iszero(c) && return CNUM_ZERO
    pat_syms, pat_exps = parse_monomial_pattern(mono)
    check_vars = resolve_check_vars(pat_syms, vars)
    t = coeff_tail(c)
    if t isa Native
        return isempty(pat_syms) ? c : CNUM_ZERO
    elseif t isa Poly
        return extract_poly_sector(t.terms, pat_syms, pat_exps, check_vars, true)
    elseif t isa RatFunc && !any(v -> den_depends_on_atom(t.den, v), check_vars)
        kept = extract_poly_sector(t.num.terms, pat_syms, pat_exps, check_vars, true)
        iszero(kept) && return CNUM_ZERO
        return ratfunc_build(coeff_as_poly(kept), copy(t.den))
    end
    return throw(ArgumentError("coeff requires a polynomial Coeff (or a RatFunc whose denominator is independent of the matched variables), got `$c`"))
end

function SymbolicUtils.substitute(c::Coeff, rules::Pair...)
    isempty(rules) && return c
    d = ScalarRules()
    for (from, to) in rules
        add_scalar_rule!(d, from, to)
    end
    return substitute_cnum(c, d)
end
