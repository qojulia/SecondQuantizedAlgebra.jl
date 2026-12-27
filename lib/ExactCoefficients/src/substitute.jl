@inline provably_real_replacement(x::Real) = true
@inline provably_real_replacement(x::Union{Num, SymbolicUtils.BasicSymbolic}) =
    SymbolicUtils.symtype(x) <: Real
@inline provably_real_replacement(x) = false

const ScalarRules = Dict{RawExpression, RawExpression}
const PhaseRules = Vector{Pair{RawExpression, RawExpression}}

const EMPTY_PHASE_SUBSTITUTIONS = PhaseRules()

raw_rule(x::RawExpression) = x
raw_rule(x::Num) = raw_rule(SymbolicUtils.unwrap(x))
raw_rule(x::Coeff) = lower_complex_slots(raw_tail(x))
raw_rule(x::Number) = SymbolicUtils.Const{SymbolicUtils.SymReal}(x)
raw_rule(x) = throw(ArgumentError("unsupported scalar substitution `$x` of type $(typeof(x))"))

scalar_substitution_rules(d::ScalarRules) = d
function scalar_substitution_rules(d::AbstractDict)
    out = ScalarRules()
    for (from, to) in d
        add_scalar_rule!(out, from, to)
    end
    return out
end

function add_scalar_rule!(rules::ScalarRules, from::Union{Number, RawExpression, Coeff}, to)
    rules[raw_rule(from)] = raw_rule(to)
    return rules
end
add_scalar_rule!(rules::ScalarRules, from, to) = rules

function nonreal_phase_substitutions(d::ScalarRules)
    isempty(d) && return EMPTY_PHASE_SUBSTITUTIONS
    rules = PhaseRules()
    for (from, to) in d
        provably_real_replacement(to) || push!(rules, from => to)
    end
    return rules
end

@noinline function validate_phase_substitutions(c::Coeff, phase_rules::PhaseRules)
    isempty(phase_rules) && return c
    function check(x)
        is_phase(x) || return false
        argument = only(SymbolicUtils.arguments(x))
        for (from, to) in phase_rules
            raw_depends_on(argument, from) && nonreal_phase_argument(to)
        end
        return false
    end
    tail = coeff_tail(c)
    if tail isa Poly
        for monomial in tail.terms, symbol in monomial.syms
            has_subterm(check, symbol)
        end
    elseif tail isa RatFunc
        for monomial in tail.num.terms, symbol in monomial.syms
            has_subterm(check, symbol)
        end
        for (f, _) in tail.den, monomial in f.terms, symbol in monomial.syms
            has_subterm(check, symbol)
        end
    elseif tail isa RawSymbolicCoeff
        has_subterm(check, tail.expr)
    end
    return c
end

function substitute_cnum(c::CNum, d::ScalarRules, phase_rules::PhaseRules = nonreal_phase_substitutions(d))
    isempty(d) && return c
    is_native(c) && return c
    validate_phase_substitutions(c, phase_rules)
    t = coeff_tail(c)
    if t isa RatFunc
        new_num = substitute_cnum(poly_coeff(t.num), d, phase_rules)
        new_den = CNUM_ONE
        for (f, e) in t.den
            sf = substitute_cnum(poly_coeff(f), d, phase_rules)
            new_den = new_den * pow_cnum_integer(sf, e)
        end
        return new_num / new_den
    end
    raw = raw_rule(c)
    new_raw = SymbolicUtils.substitute(raw, d)
    isequal(new_raw, raw) && return c
    return to_cnum(new_raw)
end
substitute_cnum(c::CNum, d::AbstractDict) = substitute_cnum(c, scalar_substitution_rules(d))

SymbolicUtils.substitute(c::Coeff, rules::AbstractDict) = substitute_cnum(c, rules)
