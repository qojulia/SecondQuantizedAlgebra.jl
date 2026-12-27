struct ParamRelation
    hi::Num
    lo::Num
    sign::Int8
end

as_num(x::Num) = x
as_num(x) = Num(x)
ParamRelation(hi, lo, sign::Integer) =
    ParamRelation(as_num(hi), as_num(lo), Int8(sign))

function is_usable_rel(r::ParamRelation)
    return is_sym_member(r.hi) && is_sym_member(r.lo)
end

function is_sym_member(x::Num)
    u = SymbolicUtils.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic || return false
    return SymbolicUtils.iscall(u) || SymbolicUtils.issym(u)
end

@inline function find_factor(m::Monomial, s)
    @inbounds for i in eachindex(m.syms)
        m.syms[i] === s && return i
    end
    return 0
end

function replace_exps(m::Monomial{E}, i::Int, ei::Rational{Int}, j::Int, ej::Rational{Int}) where {E}
    n = length(m.syms)
    syms = RawExpression[]
    exps = Rational{Int}[]
    sizehint!(syms, n)
    sizehint!(exps, n)
    @inbounds for k in 1:n
        e = k == i ? ei : (k == j ? ej : m.exps[k])
        iszero(e) && continue
        push!(syms, m.syms[k])
        push!(exps, e)
    end
    return Monomial{E}(monomial_scalar(m), syms, exps)
end

@inline reducible_power(m::Monomial, i::Int) =
    i != 0 && denominator(m.exps[i]) == 1 && numerator(m.exps[i]) >= 2

const MAX_RELATION_TERMS = 4096

function binomial_power(
        ::Type{E}, lo::SymbolicUtils.BasicSymbolic, sign::Int8, k::Int,
    ) where {E <: ExactScalar}
    out = Vector{Monomial{E}}(undef, k + 1)
    out[1] = constant_term(E, one(E))
    c = one(E)
    for j in 1:k
        c = c * E(k - j + 1, 0) * inv(E(j, 0))
        s = (sign < 0 && isodd(j)) ? -c : c
        out[j + 1] = Monomial{E}(s, RawExpression[lo], Rational{Int}[2j])
    end
    return out
end

function exceeds_relation_budget(terms::Vector{<:Monomial}, hi)
    projected = 0
    for m in terms
        i = find_factor(m, hi)
        add = if reducible_power(m, i)
            numerator(m.exps[i]) ÷ 2 + 1
        else
            1
        end
        add > MAX_RELATION_TERMS - projected && return true
        projected += add
    end
    return false
end

function reduce_pythagorean(terms::Vector{Monomial{E}}, hi, lo, sign::Int8) where {E}
    any(m -> reducible_power(m, find_factor(m, hi)), terms) || return (terms, false)
    exceeds_relation_budget(terms, hi) && return (terms, false)
    out = Monomial{E}[]
    pow = Monomial{E}[]
    last_k = -1
    for m in terms
        i = find_factor(m, hi)
        if !reducible_power(m, i)
            push!(out, m)
            continue
        end
        n = numerator(m.exps[i])
        k = n ÷ 2
        if k != last_k
            pow = binomial_power(E, lo, sign, k)
            last_k = k
        end
        base = replace_exps(m, i, Rational{Int}(n % 2), 0, 0 // 1)
        for p in pow
            push!(out, term_mul(base, p))
        end
    end
    return (canonical_terms!(out), true)
end

const MAX_REDUCE_PASSES = 8

function reduce_terms(::Type{E}, terms::Vector{Monomial{E}}, rels::Vector{ParamRelation}, gated::Bool) where {E}
    isempty(rels) && return terms
    cur = terms
    for _ in 1:MAX_REDUCE_PASSES
        progress = false
        for r in rels
            new, changed = reduce_pythagorean(
                cur, SymbolicUtils.unwrap(r.hi), SymbolicUtils.unwrap(r.lo), r.sign,
            )
            changed || continue
            cur = new
            progress = true
        end
        progress || break
    end
    if gated && !isempty(cur) && length(cur) >= length(terms)
        return terms
    end
    return cur
end

@inline function strip_conj(s)
    (s isa SymbolicUtils.BasicSymbolic && is_call_of(s, conj)) &&
        return (SymbolicUtils.arguments(s)[1], true)
    return (s, false)
end

@inline is_unary_call(x) =
    x isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(x) &&
    length(SymbolicUtils.arguments(x)) == 1

function trig_relations!(rels::Vector{ParamRelation}, p::Poly)
    from = length(rels) + 1
    trig_relations!(rels, p.vars)
    return sort_rels!(rels, from)
end

const TrigKey = Tuple{UInt, Bool, UInt8}

function trig_relations!(rels::Vector{ParamRelation}, factors)
    lows = Dict{TrigKey, RawExpression}()
    heads = Tuple{RawExpression, TrigKey, Int8}[]
    for s in factors
        core, wrapped = strip_conj(s)
        is_unary_call(core) || continue
        op = SymbolicUtils.operation(core)
        family = trig_family(op)
        iszero(family) && continue
        key = (objectid(only(SymbolicUtils.arguments(core))), wrapped, family)
        if op === sin || op === sinh
            lows[key] = s
        else
            push!(heads, (s, key, family == 1 ? Int8(-1) : Int8(1)))
        end
    end
    for (head, key, sign) in heads
        haskey(lows, key) || continue
        any(q -> SymbolicUtils.unwrap(q.hi) === head, rels) && continue
        push!(rels, ParamRelation(Num(head), Num(lows[key]), sign))
    end
    return rels
end

trig_family(op) = (op === cos || op === sin) ? UInt8(1) :
    ((op === cosh || op === sinh) ? UInt8(2) : UInt8(0))
is_trig(op) = !iszero(trig_family(op))

function sort_rels!(rels::Vector{ParamRelation}, from::Int)
    @inbounds for i in (from + 1):length(rels)
        r = rels[i]
        key = hash(SymbolicUtils.unwrap(r.hi))
        j = i - 1
        while j >= from && hash(SymbolicUtils.unwrap(rels[j].hi)) > key
            rels[j + 1] = rels[j]
            j -= 1
        end
        rels[j + 1] = r
    end
    return rels
end

reduce_tail(t::Poly, rels::Vector{ParamRelation}, gated::Bool) =
    tiered(reduce_terms, t, rels, gated)

function reduce_trig(c::Coeff)
    t = c.tail
    t isa Poly || return c
    csr_has_trig_factor(t) || return c
    rels = trig_relations!(ParamRelation[], t)
    isempty(rels) && return c
    return reduce_tail(t, rels, true)
end

function has_trig_factor(terms::Vector{<:Monomial})
    for m in terms, s in m.syms
        core = first(strip_conj(s))
        is_unary_call(core) || continue
        op = SymbolicUtils.operation(core)
        (op === cos || op === cosh) && return true
    end
    return false
end

function fresh_transient!(occupied::Vector{RawExpression})
    while true
        raw = SymbolicUtils.Sym{SymbolicUtils.SymReal}(gensym(:sqa_rel); type = Real)
        any(s -> isequal(s, raw), occupied) && continue
        push!(occupied, raw)
        return Num(raw)
    end
    return
end

function reduce_raw_via_transient(
        c::Coeff, rels::Vector{ParamRelation}, gated::Bool,
    )
    tail = coeff_tail(c)
    tail isa RawSymbolicCoeff || return c
    raw = tail.expr
    fwd = Dict{Num, Num}()
    back = Dict{Num, Num}()
    seen_hi = Set{Num}()
    trels = ParamRelation[]
    occupied = RawExpression[]
    append!(occupied, Symbolics.get_variables(Num(raw)))
    for r in rels
        r.hi in seen_hi && continue
        push!(seen_hi, r.hi)
        th = get!(fwd, r.hi) do
            t = fresh_transient!(occupied)
            back[t] = r.hi
            return t
        end
        tl = get!(fwd, r.lo) do
            t = fresh_transient!(occupied)
            back[t] = r.lo
            return t
        end
        push!(trels, ParamRelation(th, tl, r.sign))
    end
    substituted = SymbolicUtils.unwrap(Symbolics.substitute(Num(raw), fwd))
    sub = to_cnum(substituted)
    sub.tail isa Poly || return c
    reduced = reduce_tail(sub.tail, trels, gated)
    isequal(reduced, sub) && return c
    reduced.tail isa Native && return reduced
    result = SymbolicUtils.unwrap(Symbolics.substitute(Num(raw_tail(reduced)), back))
    return to_cnum(result)
end

is_trig_call(x::SymbolicUtils.BasicSymbolic) = SymbolicUtils.iscall(x) && is_trig(SymbolicUtils.operation(x))
has_symbolic_trig(x) = has_subterm(is_trig_call, x)

@inline is_trig_relation(r::ParamRelation) =
    has_symbolic_trig(SymbolicUtils.unwrap(r.hi)) ||
    has_symbolic_trig(SymbolicUtils.unwrap(r.lo))

function raw_uses_trig_relation(x, r::ParamRelation)
    for member in (r.hi, r.lo), trig in collect_trig!(RawExpression[], SymbolicUtils.unwrap(member))
        raw_depends_on(x, only(SymbolicUtils.arguments(trig))) && return true
    end
    return false
end

function collect_trig!(store::Vector{RawExpression}, x)
    x isa SymbolicUtils.BasicSymbolic || return store
    SymbolicUtils.iscall(x) || return store
    args = SymbolicUtils.arguments(x)
    if length(args) == 1 && is_trig(SymbolicUtils.operation(x))
        args[1] isa SymbolicUtils.BasicSymbolic && !any(y -> y === x, store) && push!(store, x)
        return store
    end
    for arg in args
        collect_trig!(store, arg)
    end
    return store
end

function reduce_all(
        c::Coeff, rels::Vector{ParamRelation}, gated::Bool,
        scratch::Vector{ParamRelation},
    )
    t = coeff_tail(c)
    t isa Native && return c
    empty!(scratch)
    append!(scratch, rels)
    if t isa Poly
        csr_has_trig_factor(t) && trig_relations!(scratch, t)
        isempty(scratch) && return c
        return reduce_tail(t, scratch, gated)
    elseif t isa RatFunc
        num = reduce_all(poly_coeff(t.num), rels, gated, ParamRelation[])
        den = CNUM_ONE
        for (f, e) in t.den
            rf = reduce_all(poly_coeff(f), rels, gated, ParamRelation[])
            den = den * pow_cnum_integer(rf, e)
        end
        return num / den
    end
    if has_symbolic_trig(t.expr)
        trig_relations!(scratch, collect_trig!(RawExpression[], t.expr))
    elseif all(is_trig_relation, rels)
        any(r -> raw_uses_trig_relation(t.expr, r), rels) || return c
    end
    isempty(scratch) && return c
    return reduce_raw_via_transient(c, scratch, gated)
end

function simplify_raw_component(x; kwargs...)
    return Num(SymbolicUtils.simplify(SymbolicUtils.expand(x); kwargs...))
end

contains_division(x) = has_subterm(y -> is_call_of(y, /), x)

function poly_has_phase_and_trig(p::Poly)::Bool
    csr_has_flag(p, VAR_PHASE) || return false
    return any(is_trig_call, p.vars)
end

function simplify_prefactor(x::CNum; kwargs...)
    is_native(x) && return x
    tail = coeff_tail(x)
    if tail isa Poly
        if poly_has_phase_and_trig(tail) && iszero(exponential_form(x))
            return CNUM_ZERO
        end
        return reduce_trig(x)
    elseif tail isa RatFunc
        if poly_has_phase_and_trig(tail.num) && iszero(exponential_form(x))
            return CNUM_ZERO
        end
        num = reduce_trig(poly_coeff(tail.num))
        den = CNUM_ONE
        for (f, e) in tail.den
            rf = reduce_trig(poly_coeff(f))
            den = den * pow_cnum_integer(rf, e)
        end
        return num / den
    end
    if contains_phase(tail.expr) && has_symbolic_trig(tail.expr)
        iszero(exponential_form(x)) && return CNUM_ZERO
    end
    if !contains_phase(tail.expr) && !contains_division(tail.expr)
        re, im = raw_realimag(tail.expr)
        return cnum(
            simplify_raw_component(re; kwargs...), simplify_raw_component(im; kwargs...),
        )
    end
    expanded = SymbolicUtils.expand(tail.expr)
    return to_cnum(simplify_raw(expanded; kwargs...))
end

SymbolicUtils.simplify(c::Coeff; kwargs...) = simplify_prefactor(c; kwargs...)
