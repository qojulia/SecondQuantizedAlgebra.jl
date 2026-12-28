@inline provably_real_replacement(::Real) = true
@inline provably_real_replacement(x::Union{Num, SymbolicUtils.BasicSymbolic}) =
    SymbolicUtils.symtype(x) <: Real
@inline provably_real_replacement(_) = false

const ScalarRules = Dict{RawExpression, RawExpression}
const PhaseRules = Vector{Pair{RawExpression, RawExpression}}
const EMPTY_PHASE_SUBSTITUTIONS = PhaseRules()

raw_rule(x::RawExpression) = x
raw_rule(x::Num) = raw_rule(SymbolicUtils.unwrap(x))
raw_rule(x::Complex{Num}) = lower_complex_slots(raw_tail(to_cnum(x)))
raw_rule(x::ExactScalar) = lower_complex_slots(raw_tail(x))
raw_rule(x::Number) = SymbolicUtils.Const{SymbolicUtils.SymReal}(x)
raw_rule(x) = throw(ArgumentError("unsupported scalar substitution `$x` of type $(typeof(x))"))

function build_scalar_rules(itr)::ScalarRules
    out = ScalarRules()
    for (from, to) in itr
        from isa Union{Number, RawExpression, ExactScalar} && (out[raw_rule(from)] = raw_rule(to))
    end
    return out
end

function add_conjugate_rules!(scalars::ScalarRules)::ScalarRules
    extras = Pair{RawExpression, RawExpression}[
        cf => raw_conj(to) for (from, to) in scalars
            for cf in (raw_conj(from),) if !isequal(cf, from) && !haskey(scalars, cf)
    ]
    for (k, v) in extras
        scalars[k] = v
    end
    return scalars
end

nonreal_phase_substitutions(d::ScalarRules) = isempty(d) ? EMPTY_PHASE_SUBSTITUTIONS :
    PhaseRules([from => to for (from, to) in d if !provably_real_replacement(to)])

@noinline function validate_phase_substitutions(c::ExactScalar, phase_rules::PhaseRules)
    isempty(phase_rules) && return c
    function check(x)
        is_phase(x) || return false
        arg = phase_argument(x)
        for (from, to) in phase_rules
            raw_depends_on(arg, from) && nonreal_phase_argument(to)
        end
        return false
    end
    tail = coeff_tail(c)
    if tail isa Poly
        for symbol in tail.vars
            has_subterm(check, symbol)
        end
    elseif tail isa RawSymbolicCoeff
        has_subterm(check, tail.expr)
    end
    return c
end

function substitute_nonrat(c::ExactScalar, d::ScalarRules, phase_rules::PhaseRules)::ExactScalar
    validate_phase_substitutions(c, phase_rules)
    raw = raw_rule(c)
    new_raw = SymbolicUtils.substitute(raw, d)
    return isequal(new_raw, raw) ? c : to_cnum(new_raw)
end

function substitute_cnum(c::ExactScalar, d::ScalarRules, phase_rules::PhaseRules)::ExactScalar
    (isempty(d) || is_native(c)) && return c
    t = coeff_tail(c)
    return t isa RatFunc ?
        map_ratfunc(f -> substitute_nonrat(poly_coeff(f), d, phase_rules), t, false) :
        substitute_nonrat(c, d, phase_rules)
end
substitute_cnum(c::ExactScalar, d::ScalarRules)::ExactScalar =
    (isempty(d) || is_native(c)) ? c : substitute_cnum(c, d, nonreal_phase_substitutions(d))
substitute_cnum(c::ExactScalar, d::AbstractDict)::ExactScalar =
    (isempty(d) || is_native(c)) ? c : substitute_cnum(c, build_scalar_rules(d))

"""
    SubstitutionRules

Pre-parsed scalar substitution rules together with their non-real phase validation table.
Build with [`compile_rules`](@ref) and apply via `SymbolicUtils.substitute(c, rules)`.

See also [`compile_rules`](@ref).
"""
struct SubstitutionRules
    scalars::ScalarRules
    phases::PhaseRules
end

const EMPTY_COMPILED_RULES = SubstitutionRules(ScalarRules(), EMPTY_PHASE_SUBSTITUTIONS)

function finalize_compiled_rules(scalars::ScalarRules, conjugates::Bool)::SubstitutionRules
    isempty(scalars) && return EMPTY_COMPILED_RULES
    conjugates && add_conjugate_rules!(scalars)
    return SubstitutionRules(scalars, nonreal_phase_substitutions(scalars))
end

"""
    compile_rules(rules; conjugates::Bool = false) -> SubstitutionRules
    compile_rules(pairs::Pair...; conjugates::Bool = false) -> SubstitutionRules

Pre-compile a dictionary or `from => to` pairs for repeated substitution on [`ExactScalar`](@ref)
values via `SymbolicUtils.substitute(c, rules)`.

When `conjugates = true`, automatically adds `conj(from) => conj(to)` for every non-real
key not already present.

# Examples

```jldoctest
julia> using ExactScalars: compile_rules

julia> using SymbolicUtils: substitute

julia> @variables g Δ;

julia> rules = compile_rules(g => 1 // 2, Δ => 2);

julia> substitute(ExactScalar(g^2 / Δ), rules)
1//8
```

See also [`SubstitutionRules`](@ref).
"""
compile_rules(r::SubstitutionRules; conjugates::Bool = false) =
    conjugates ? with_conjugate_rules(r) : r
compile_rules(d::AbstractDict; conjugates::Bool = false) =
    isempty(d) ? EMPTY_COMPILED_RULES : finalize_compiled_rules(build_scalar_rules(d), conjugates)
compile_rules(pairs::Pair...; conjugates::Bool = false) =
    isempty(pairs) ? EMPTY_COMPILED_RULES : finalize_compiled_rules(build_scalar_rules(pairs), conjugates)

"""
    with_conjugate_rules(r::SubstitutionRules) -> SubstitutionRules

Return a copy of `r` augmented with conjugate counterparts `conj(from) => conj(to)` for
every non-real rule key not already present in `r`.
"""
with_conjugate_rules(r::SubstitutionRules) =
    isempty(r) ? r : finalize_compiled_rules(copy(r.scalars), true)

Base.isempty(r::SubstitutionRules) = isempty(r.scalars)
Base.iterate(r::SubstitutionRules) = iterate(r.scalars)
Base.iterate(r::SubstitutionRules, state) = iterate(r.scalars, state)
Base.length(r::SubstitutionRules) = length(r.scalars)

SymbolicUtils.substitute(c::ExactScalar, rules::AbstractDict) = substitute_cnum(c, rules)
SymbolicUtils.substitute(c::ExactScalar, r::SubstitutionRules) = substitute_cnum(c, r.scalars, r.phases)
SymbolicUtils.substitute(x::RawExpression, r::SubstitutionRules) = SymbolicUtils.substitute(x, r.scalars)
SymbolicUtils.substitute(c::ExactScalar, rules::Pair...) =
    (isempty(rules) || is_native(c)) ? c : substitute_cnum(c, build_scalar_rules(rules))
