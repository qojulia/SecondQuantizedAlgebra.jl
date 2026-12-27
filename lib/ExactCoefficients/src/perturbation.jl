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

function _monomial_rational_power(m::Monomial, r::Rational{Int})::Coeff
    scalar = monomial_scalar(m)
    if any(is_phase, m.syms)
        length(m.syms) == 1 && isone(scalar) && fractional_phase_error()
        return raw_leaf(raw_power(term_to_raw(m), r))
    end
    iszero(imag(scalar)) || return raw_leaf(raw_power(term_to_raw(m), r))
    value = real(scalar)
    if value < 0
        # Handle negative real scalar on even/odd denominator
        if denominator(r) == 2 && isempty(m.syms)
            pos = _monomial_rational_power(with_scalar(m, -scalar), r)
            return mul_by_im(pos)
        end
        return raw_leaf(raw_power(term_to_raw(m), r))
    end
    magnitude = if value isa Float64
        native(ComplexF64(value^Float64(r)))
    else
        numeric_radical(Rational{BigInt}(value), r, raw_power(term_to_raw(m), r))
    end
    magnitude.tail isa RawSymbolicCoeff && return raw_leaf(raw_power(term_to_raw(m), r))
    isempty(m.syms) && return magnitude
    new_exps = Rational{Int}[e * r for e in m.exps]
    return magnitude * tiered(monomial_terms, EXACT_ONE, copy(m.syms), new_exps)
end

function _raw_pow_fallback(base::Coeff, r::Rational{Int})::RawExpression
    return SymbolicUtils.term(^, raw_tail(base), r; type=Complex{Real}, shape=SCALAR_SHAPE)
end

function Base.:^(base::Coeff, e::Rational)::Coeff
    r = Rational{Int}(e)
    isone(denominator(r)) && return pow_cnum_integer(base, Int(numerator(r)))
    iszero(base) && return r > 0 ? CNUM_ZERO : throw(DivideError())
    t = base.tail
    if t isa Native
        z = native_scalar(base)
        if z isa ExactComplex
            if iszero(z.im)
                q = Rational{BigInt}(z.re, z.den)
                fb = _raw_pow_fallback(base, r)
                if q >= 0
                    return numeric_radical(q, r, fb)
                elseif denominator(r) == 2
                    return negative_radical(q, r, fb, false)
                end
            end
        end
        return native(to_float_scalar(z)^Float64(r))
    elseif t isa Poly && length(t.terms) == 1
        return _monomial_rational_power(only(t.terms), r)
    end
    return raw_leaf(_raw_pow_fallback(base, r))
end

Base.sqrt(c::Coeff)::Coeff = c^(1 // 2)

#########################
#  Deterministic Total Ordering (`Base.isless`)
#########################

@inline function _scalar_tuple(z::ExactComplex)
    return (0, z.re // z.den, z.im // z.den, 0.0, 0.0)
end
@inline function _scalar_tuple(z::BigExactComplex)
    return (0, real(z), imag(z), 0.0, 0.0)
end
@inline function _scalar_tuple(z::ComplexF64)
    return (1, 0 // 1, 0 // 1, real(z), imag(z))
end

function _scalar_isless(a::CoeffScalar, b::CoeffScalar)::Bool
    ta, tb = _scalar_tuple(a), _scalar_tuple(b)
    ta[1] == tb[1] || return ta[1] < tb[1]
    if ta[1] == 0
        ta[2] == tb[2] || return ta[2] < tb[2]
        return ta[3] < tb[3]
    else
        ta[4] == tb[4] || return ta[4] < tb[4]
        return ta[5] < tb[5]
    end
end

function _monomial_isless(a::Monomial, b::Monomial)::Bool
    if !same_factors(a, b)
        return term_less(a, b)
    end
    return _scalar_isless(monomial_scalar(a), monomial_scalar(b))
end

function _poly_isless(a::Poly, b::Poly)::Bool
    ta, tb = a.terms, b.terms
    na, nb = length(ta), length(tb)
    n = min(na, nb)
    @inbounds for i in 1:n
        if !same_factors(ta[i], tb[i]) || !scalar_isequal(ta[i], tb[i])
            return _monomial_isless(ta[i], tb[i])
        end
    end
    return na < nb
end

function Base.isless(a::Coeff, b::Coeff)::Bool
    ta, tb = a.tail, b.tail
    ra = ta isa Native ? 0 : (ta isa Poly ? 1 : 2)
    rb = tb isa Native ? 0 : (tb isa Poly ? 1 : 2)
    ra == rb || return ra < rb
    if ta isa Native && tb isa Native
        return _scalar_isless(native_scalar(a), native_scalar(b))
    elseif ta isa Poly && tb isa Poly
        return _poly_isless(ta, tb)
    else
        ra_e = (ta::RawSymbolicCoeff).expr
        rb_e = (tb::RawSymbolicCoeff).expr
        isequal(ra_e, rb_e) && return (ta::RawSymbolicCoeff).known_real < (tb::RawSymbolicCoeff).known_real
        return fkey(ra_e) < fkey(rb_e)
    end
end

#########################
#  AD-Safe Numeric Lowering (`scalar_value`)
#########################

@inline function _exact_real_to(::Type{R}, num::Integer, den::Integer)::R where {R<:Real}
    return convert(R, num) / convert(R, den)
end

"""
    scalar_value(::Type{T}, x[, env])

AD-safe, precision-preserving numeric lowering of a [`GaussianRational`](@ref) or
[`Coeff`](@ref) into target numeric type `T` (`Float64`, `Float32`, `BigFloat`,
`Complex{R}`, `ForwardDiff.Dual`, etc.) without intermediate `Float64` casts.

When `env` (an `AbstractDict` mapping variables or `Symbol`s to values) is supplied,
symbolic variables in polynomial `Coeff` values are evaluated in type `T`.
"""
@inline function scalar_value(::Type{R}, z::GaussianRational)::R where {R<:Real}
    iszero(z.im) || throw(InexactError(:scalar_value, R, z))
    return _exact_real_to(R, z.re, z.den)
end

@inline function scalar_value(::Type{Complex{R}}, z::GaussianRational)::Complex{R} where {R<:Real}
    return Complex{R}(_exact_real_to(R, z.re, z.den), _exact_real_to(R, z.im, z.den))
end

@inline function _scalar_to_target(::Type{R}, z::ComplexF64)::R where {R<:Real}
    iszero(imag(z)) || throw(InexactError(:scalar_value, R, z))
    return convert(R, real(z))
end
@inline function _scalar_to_target(::Type{Complex{R}}, z::ComplexF64)::Complex{R} where {R<:Real}
    return Complex{R}(convert(R, real(z)), convert(R, imag(z)))
end
@inline _scalar_to_target(::Type{T}, z::GaussianRational) where {T<:Number} =
    scalar_value(T, z)

@inline function _real_base_type(::Type{R}) where {R<:Real}
    return R
end
@inline function _real_base_type(::Type{Complex{R}}) where {R<:Real}
    return R
end

function _eval_radical_power(::Type{T}, p::RadicalPrime, e::Rational{Int})::T where {T<:Number}
    R = _real_base_type(T)
    base = convert(R, p)
    val = if e == 1 // 2
        sqrt(base)
    elseif e == -1 // 2
        inv(sqrt(base))
    else
        base^(_exact_real_to(R, numerator(e), denominator(e)))
    end
    return convert(T, val)
end

function _lookup_env_var(env::AbstractDict, sym::RawExpression)
    haskey(env, sym) && return env[sym]
    n = Num(sym)
    haskey(env, n) && return env[n]
    if SymbolicUtils.issym(sym)
        sname = Symbol(string(sym))
        haskey(env, sname) && return env[sname]
    end
    return throw(KeyError(sym))
end

function _eval_monomial_value(
    ::Type{T}, m::Monomial, env::Union{Nothing,AbstractDict}
)::T where {T<:Number}
    acc = _scalar_to_target(T, monomial_scalar(m))
    R = _real_base_type(T)
    @inbounds for i in eachindex(m.syms)
        s = m.syms[i]
        e = m.exps[i]
        if is_radical_atom(s)
            acc *= _eval_radical_power(T, s.val::RadicalPrime, e)
        elseif env !== nothing
            v = convert(T, _lookup_env_var(env, s))
            if isone(denominator(e))
                acc *= v^Int(numerator(e))
            elseif e == 1 // 2
                acc *= sqrt(v)
            elseif e == -1 // 2
                acc *= inv(sqrt(v))
            else
                acc *= v^(_exact_real_to(R, numerator(e), denominator(e)))
            end
        else
            throw(
                ArgumentError(
                    "cannot lower symbolic variable `$(s)` in `scalar_value` without an `env` dictionary",
                ),
            )
        end
    end
    return acc
end

function _eval_poly_value(
    ::Type{T}, terms::Vector{Monomial{E}}, env::Union{Nothing,AbstractDict}
)::T where {T<:Number,E<:ExactScalar}
    acc = zero(T)
    @inbounds for m in terms
        acc += _eval_monomial_value(T, m, env)
    end
    return acc
end

function scalar_value(::Type{T}, c::Coeff)::T where {T<:Number}
    t = c.tail
    t isa Native && return _scalar_to_target(T, native_scalar(c))
    if t isa Poly
        return _eval_poly_value(T, t.terms, nothing)
    end
    return throw(
        ArgumentError("cannot lower raw symbolic Coeff `$(c)` in `scalar_value` without `env`")
    )
end

function scalar_value(::Type{T}, c::Coeff, env::AbstractDict)::T where {T<:Number}
    t = c.tail
    t isa Native && return _scalar_to_target(T, native_scalar(c))
    if t isa Poly
        return _eval_poly_value(T, t.terms, env)
    end
    subbed = substitute_cnum(c, env)
    return scalar_value(T, subbed)
end

#########################
#  Perturbation & Laurent-Polynomial Inspection API
#########################

@inline function _unwrap_var_atom(v)::RawExpression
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
function variables(c::Coeff)::Vector{RawExpression}
    t = c.tail
    out = RawExpression[]
    t isa Native && return out
    if t isa Poly
        for m in t.terms
            for s in m.syms
                is_radical_atom(s) && continue
                any(x -> x === s, out) || push!(out, s)
            end
        end
        return out
    end
    # Fallback for RawSymbolicCoeff: collect symbolic leaves
    _collect_raw_vars!(out, t.expr)
    return out
end

function _collect_raw_vars!(out::Vector{RawExpression}, x::RawExpression)
    if SymbolicUtils.issym(x)
        any(y -> y === x, out) || push!(out, x)
        return out
    elseif SymbolicUtils.iscall(x)
        for arg in SymbolicUtils.arguments(x)
            arg isa RawExpression && _collect_raw_vars!(out, arg)
        end
    end
    return out
end

function _monomial_coeff(m::Monomial{E})::Coeff where {E<:ExactScalar}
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
    if t isa Poly
        return _split_poly_terms(t.terms)
    end
    return Coeff[c]
end

function _split_poly_terms(terms::Vector{Monomial{E}})::Vector{Coeff} where {E<:ExactScalar}
    out = Vector{Coeff}(undef, length(terms))
    @inbounds for i in eachindex(terms)
        out[i] = _monomial_coeff(terms[i])
    end
    return out
end

@inline function _monomial_exponent(m::Monomial, atom::RawExpression)::Rational{Int}
    @inbounds for i in eachindex(m.syms)
        m.syms[i] === atom && return m.exps[i]
    end
    return 0 // 1
end

function _poly_extremal_exponent(
    terms::Vector{Monomial{E}}, atom::RawExpression, take_max::Bool
)::Rational{Int} where {E<:ExactScalar}
    best = _monomial_exponent(terms[1], atom)
    @inbounds for i in 2:length(terms)
        e = _monomial_exponent(terms[i], atom)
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
function max_exponent(c::Coeff, var)::Rational{Int}
    iszero(c) && throw(ArgumentError("max_exponent is undefined for zero Coeff"))
    atom = _unwrap_var_atom(var)
    t = c.tail
    t isa Native && return 0 // 1
    t isa Poly && return _poly_extremal_exponent(t.terms, atom, true)
    return throw(ArgumentError("max_exponent requires a polynomial Coeff, got `$c`"))
end

"""
    min_exponent(c::Coeff, var)::Rational{Int}

Return the lowest exact rational power of `var` appearing in polynomial `Coeff` `c`.
"""
function min_exponent(c::Coeff, var)::Rational{Int}
    iszero(c) && throw(ArgumentError("min_exponent is undefined for zero Coeff"))
    atom = _unwrap_var_atom(var)
    t = c.tail
    t isa Native && return 0 // 1
    t isa Poly && return _poly_extremal_exponent(t.terms, atom, false)
    return throw(ArgumentError("min_exponent requires a polynomial Coeff, got `$c`"))
end

function _truncate_poly_terms(
    terms::Vector{Monomial{E}},
    atom::RawExpression,
    min_exp::Union{Nothing,Rational{Int}},
    max_exp::Union{Nothing,Rational{Int}},
)::Coeff where {E<:ExactScalar}
    kept = Monomial{E}[]
    @inbounds for m in terms
        e = _monomial_exponent(m, atom)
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
    min::Union{Nothing,Integer,Rational}=nothing,
    max::Union{Nothing,Integer,Rational}=nothing,
)::Coeff
    iszero(c) && return CNUM_ZERO
    atom = _unwrap_var_atom(var)
    min_r = min === nothing ? nothing : Rational{Int}(min)
    max_r = max === nothing ? nothing : Rational{Int}(max)
    t = c.tail
    if t isa Native
        min_r !== nothing && (0 // 1) < min_r && return CNUM_ZERO
        max_r !== nothing && (0 // 1) > max_r && return CNUM_ZERO
        return c
    elseif t isa Poly
        return _truncate_poly_terms(t.terms, atom, min_r, max_r)
    end
    return throw(ArgumentError("truncate_exponent requires a polynomial Coeff, got `$c`"))
end

function _parse_monomial_pattern(mono)::Tuple{Vector{RawExpression},Vector{Rational{Int}}}
    cm = to_cnum(mono)
    t = cm.tail
    if t isa Native
        isone(native_scalar(cm)) || throw(
            ArgumentError("expected a unit-coefficient monomial pattern, got `$mono`")
        )
        return (RawExpression[], Rational{Int}[])
    elseif t isa Poly && length(t.terms) == 1
        m = only(t.terms)
        isone(monomial_scalar(m)) || throw(
            ArgumentError("expected a unit-coefficient monomial pattern, got `$mono`")
        )
        syms = RawExpression[]
        exps = Rational{Int}[]
        for i in eachindex(m.syms)
            is_radical_atom(m.syms[i]) && throw(
                ArgumentError("monomial pattern cannot contain numeric radicals: `$mono`")
            )
            push!(syms, m.syms[i])
            push!(exps, m.exps[i])
        end
        return (syms, exps)
    end
    return throw(ArgumentError("expected a single monomial pattern, got `$mono`"))
end

function _resolve_check_vars(
    pat_syms::Vector{RawExpression}, vars
)::Vector{RawExpression}
    vars === nothing && return pat_syms
    out = copy(pat_syms)
    for v in vars
        a = _unwrap_var_atom(v)
        any(x -> x === a, out) || push!(out, a)
    end
    return out
end

function _monomial_matches_pattern(
    m::Monomial,
    pat_syms::Vector{RawExpression},
    pat_exps::Vector{Rational{Int}},
    check_vars::Vector{RawExpression},
)::Bool
    @inbounds for i in eachindex(pat_syms)
        _monomial_exponent(m, pat_syms[i]) == pat_exps[i] || return false
    end
    @inbounds for v in check_vars
        any(x -> x === v, pat_syms) && continue
        iszero(_monomial_exponent(m, v)) || return false
    end
    return true
end

function _strip_monomial_pattern(
    m::Monomial{E}, pat_syms::Vector{RawExpression}
)::Monomial{E} where {E<:ExactScalar}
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

function _extract_poly_sector(
    terms::Vector{Monomial{E}},
    pat_syms::Vector{RawExpression},
    pat_exps::Vector{Rational{Int}},
    check_vars::Vector{RawExpression},
    strip::Bool,
)::Coeff where {E<:ExactScalar}
    kept = Monomial{E}[]
    @inbounds for m in terms
        _monomial_matches_pattern(m, pat_syms, pat_exps, check_vars) || continue
        push!(kept, strip ? _strip_monomial_pattern(m, pat_syms) : m)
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
function sector(c::Coeff, mono; vars=nothing)::Coeff
    iszero(c) && return CNUM_ZERO
    pat_syms, pat_exps = _parse_monomial_pattern(mono)
    check_vars = _resolve_check_vars(pat_syms, vars)
    t = c.tail
    if t isa Native
        return isempty(pat_syms) ? c : CNUM_ZERO
    elseif t isa Poly
        return _extract_poly_sector(t.terms, pat_syms, pat_exps, check_vars, false)
    end
    return throw(ArgumentError("sector requires a polynomial Coeff, got `$c`"))
end

"""
    coeff(c::Coeff, mono; vars=nothing)::Coeff

Extract the coefficient multiplying monomial `mono` in polynomial `Coeff` `c`, stripping
`mono`. See [`sector`](@ref) for `vars` semantics.
"""
function coeff(c::Coeff, mono; vars=nothing)::Coeff
    iszero(c) && return CNUM_ZERO
    pat_syms, pat_exps = _parse_monomial_pattern(mono)
    check_vars = _resolve_check_vars(pat_syms, vars)
    t = c.tail
    if t isa Native
        return isempty(pat_syms) ? c : CNUM_ZERO
    elseif t isa Poly
        return _extract_poly_sector(t.terms, pat_syms, pat_exps, check_vars, true)
    end
    return throw(ArgumentError("coeff requires a polynomial Coeff, got `$c`"))
end

function SymbolicUtils.substitute(c::Coeff, rules::Pair...)
    isempty(rules) && return c
    d = ScalarRules()
    for (from, to) in rules
        add_scalar_rule!(d, from, to)
    end
    return substitute_cnum(c, d)
end
