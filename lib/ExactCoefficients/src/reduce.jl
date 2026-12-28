"""
    ParamRelation(hi, lo, sign)

A quadratic parameter relation `hi^2 == 1 + sign * lo^2` (`sign = -1` for circular
Pythagorean identities such as `cos(θ)^2 + sin(θ)^2 == 1`, `sign = +1` for hyperbolic
identities such as `cosh(r)^2 - sinh(r)^2 == 1`) used by [`reduce_relations`](@ref).
"""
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
            iszero(rf) && (rf = poly_coeff(f))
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

function poly_has_trig_or_hyp(p::Poly)::Tuple{Bool, Bool}
    has_circ = false
    all_circ_real = true
    has_hyp = false
    @inbounds for s in p.vars
        core = first(strip_conj(s))
        is_unary_call(core) || continue
        op = SymbolicUtils.operation(core)
        if op === cos || op === sin
            arg = only(SymbolicUtils.arguments(core))
            if SymbolicUtils.symtype(arg) <: Real
                has_circ = true
            else
                all_circ_real = false
            end
        elseif op === cosh || op === sinh
            has_hyp = true
        end
    end
    return (has_circ && all_circ_real, has_hyp)
end

function simplify_prefactor(x::CNum; kwargs...)
    is_native(x) && return x
    tail = coeff_tail(x)
    if tail isa Poly
        r = reduce_trig(x)
        iszero(r) && return CNUM_ZERO
        has_circ, has_hyp = poly_has_trig_or_hyp(tail)
        if has_circ && poly_nterms(tail) <= 64
            iszero(exponential_form_impl(r, has_hyp)) && return CNUM_ZERO
        elseif has_hyp && poly_nterms(tail) <= 64
            iszero(exponential_form_impl(r, true)) && return CNUM_ZERO
        end
        return r
    elseif tail isa RatFunc
        has_circ, has_hyp = poly_has_trig_or_hyp(tail.num)
        if (has_circ || has_hyp) && poly_nterms(tail.num) <= 64
            iszero(exponential_form_impl(x, has_hyp)) && return CNUM_ZERO
        end
        num = reduce_trig(poly_coeff(tail.num))
        den = CNUM_ONE
        for (f, e) in tail.den
            rf = reduce_trig(poly_coeff(f))
            iszero(rf) && (rf = poly_coeff(f))
            den = den * pow_cnum_integer(rf, e)
        end
        return num / den
    end
    if contains_phase(tail.expr) && has_symbolic_trig(tail.expr)
        iszero(exponential_form_impl(x, false)) && return CNUM_ZERO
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

#########################
#  Generalized AlgebraicRelation & Bounded Groebner Completion
#########################

"""
    AlgebraicRelation(poly)
    AlgebraicRelation(lhs, rhs)

Polynomial identity `poly == 0` (or `lhs == rhs`) oriented under `degrevlex` as a
terminating rewrite rule `LM(poly) -> tail` with monic leading monomial.

Supports Bogoliubov ``|u|^2 - |v|^2 = 1``, ``\\mathrm{SU}(2)`` ``|\\alpha|^2 + |\\beta|^2 = 1``,
dressed-state dispersion ``\\Omega^2 = \\Delta^2 + 4g^2``, and coupled polynomial identities.

# Examples

```jldoctest
julia> using ExactCoefficients: AlgebraicRelation, reduce_relations

julia> @variables Ω Δ g;

julia> disp = AlgebraicRelation(Ω^2, Δ^2 + 4g^2);

julia> reduce_relations(Coeff(Δ^2 + 4g^2), disp) == Coeff(Ω^2)
true
```

See also [`complete_relations`](@ref), [`reduce_relations`](@ref).
"""
struct AlgebraicRelation
    lead_syms::Vector{RawExpression}
    lead_exps::Vector{Rational{Int}}
    tail::Coeff
    poly::Poly
end

function verify_nonneg_int_poly(p::Poly)::Bool
    @inbounds for e in p.exps
        (denominator(e) == 1 && numerator(e) >= 0) || return false
    end
    return true
end

function poly_degrevlex_degree(p::Poly)::Int
    poly_is_empty(p) && return 0
    lt = poly_term(p, poly_nterms(p))
    d = 0
    @inbounds for e in lt.exps
        d += Int(numerator(e))
    end
    return d
end

function AlgebraicRelation(c::Coeff)
    t = coeff_tail(c)
    t isa Poly || throw(ArgumentError("AlgebraicRelation requires a non-constant polynomial, got `$c`"))
    csr_has_float(t) && throw(ArgumentError("AlgebraicRelation requires exact polynomial coefficients, got `$c`"))
    csr_has_flag(t, VAR_PHASE) && throw(ArgumentError("AlgebraicRelation does not support phase atoms, got `$c`"))
    verify_nonneg_int_poly(t) || throw(
        ArgumentError("AlgebraicRelation requires non-negative integer exponents, got `$c`"),
    )
    n = poly_nterms(t)
    n >= 1 || throw(ArgumentError("AlgebraicRelation cannot be zero"))
    lt = poly_term(t, n)
    isempty(lt.syms) && throw(ArgumentError("AlgebraicRelation cannot be a nonzero constant `$c`"))
    lc = monomial_scalar(lt)
    monic_c = isone(lc) ? c : c * inv(scalar_coeff(lc))
    mp = monic_c.tail::Poly
    mlt = poly_term(mp, poly_nterms(mp))
    lead_c = from_poly(Monomial{ExactComplex}[Monomial{ExactComplex}(EXACT_ONE, mlt.syms, mlt.exps)])
    tail_c = lead_c - monic_c
    return AlgebraicRelation(copy(mlt.syms), copy(mlt.exps), tail_c, mp)
end

AlgebraicRelation(expr) = AlgebraicRelation(to_cnum(expr))
AlgebraicRelation(lhs, rhs) = AlgebraicRelation(to_cnum(lhs) - to_cnum(rhs))
function AlgebraicRelation(r::ParamRelation)
    hi = to_cnum(r.hi)
    lo = to_cnum(r.lo)
    # ParamRelation encodes hi^2 = 1 + sign * lo^2, i.e. hi^2 - sign * lo^2 - 1 == 0.
    return AlgebraicRelation(hi * hi - Int(r.sign) * lo * lo - CNUM_ONE)
end

Base.isequal(a::AlgebraicRelation, b::AlgebraicRelation) = isequal(a.poly, b.poly)
Base.:(==)(a::AlgebraicRelation, b::AlgebraicRelation) = isequal(a, b)
Base.hash(a::AlgebraicRelation, h::UInt) = hash(:AlgebraicRelation, hash(a.poly, h))

function monomial_divides_lead(
        m::Monomial, r::AlgebraicRelation,
    )::Bool
    @inbounds for i in eachindex(r.lead_syms)
        j = find_factor(m, r.lead_syms[i])
        j == 0 && return false
        em = m.exps[j]
        (denominator(em) == 1 && em >= r.lead_exps[i]) || return false
    end
    return true
end

function monomial_quotient_by_lead(
        m::Monomial{E}, r::AlgebraicRelation,
    )::Coeff where {E <: ExactScalar}
    nsyms = RawExpression[]
    nexps = Rational{Int}[]
    @inbounds for i in eachindex(m.syms)
        s = m.syms[i]
        e = m.exps[i]
        k = 0
        for j in eachindex(r.lead_syms)
            if r.lead_syms[j] === s
                k = j
                break
            end
        end
        ne = k == 0 ? e : (e - r.lead_exps[k])
        iszero(ne) && continue
        push!(nsyms, s)
        push!(nexps, ne)
    end
    if isempty(nsyms)
        return scalar_coeff(monomial_scalar(m))
    end
    return from_poly(Monomial{E}[Monomial{E}(monomial_scalar(m), nsyms, nexps)])
end

const MAX_ALGEBRAIC_STEPS = 4096

function csr_prefix_poly(p::Poly, n::Int)::Coeff
    n <= 0 && return CNUM_ZERO
    n >= poly_nterms(p) && return poly_coeff(p)
    hi = Int(p.offsets[n + 1]) - 1
    out_off = p.offsets[1:(n + 1)]
    out_ids = p.var_ids[1:hi]
    out_exps = p.exps[1:hi]
    s = p.scalars
    out_s = s isa Vector{ExactComplex} ? s[1:n] : (s::Vector{BigExactComplex})[1:n]
    return from_csr_poly(trim_unused_vars(p.vars, p.var_flags, out_s, out_off, out_ids, out_exps))
end

function reduce_poly_mod_relations(
        p::Poly, rels::Vector{AlgebraicRelation},
    )::Coeff
    isempty(rels) && return poly_coeff(p)
    cur_poly = p
    top = poly_nterms(cur_poly)
    rem = CoeffAccumulator()
    steps = 0
    while top >= 1 && steps < MAX_ALGEBRAIC_STEPS
        top > MAX_RELATION_TERMS && return poly_coeff(p)
        lt = poly_term(cur_poly, top)
        reduced = false
        for r in rels
            if monomial_divides_lead(lt, r)
                q = monomial_quotient_by_lead(lt, r)
                prefix = top == poly_nterms(cur_poly) ? poly_coeff(cur_poly) : csr_prefix_poly(cur_poly, top)
                next_c = prefix - q * poly_coeff(r.poly)
                steps += 1
                if iszero(next_c)
                    top = 0
                elseif next_c.tail isa Native
                    accumulate!(rem, next_c)
                    top = 0
                else
                    cur_poly = next_c.tail::Poly
                    top = poly_nterms(cur_poly)
                end
                reduced = true
                break
            end
        end
        if !reduced
            accumulate!(rem, monomial_coeff(lt))
            top -= 1
        end
    end
    return top == 0 ? build(rem) : poly_coeff(p)
end

function leads_are_coprime(a::AlgebraicRelation, b::AlgebraicRelation)::Bool
    @inbounds for sa in a.lead_syms
        for sb in b.lead_syms
            sa === sb && return false
        end
    end
    return true
end

function lcm_lead_monomial(
        a::AlgebraicRelation, b::AlgebraicRelation,
    )::Tuple{Int, Vector{RawExpression}, Vector{Rational{Int}}}
    syms = copy(a.lead_syms)
    exps = copy(a.lead_exps)
    @inbounds for j in eachindex(b.lead_syms)
        sb = b.lead_syms[j]
        eb = b.lead_exps[j]
        idx = 0
        for i in eachindex(syms)
            if syms[i] === sb
                idx = i
                break
            end
        end
        if idx == 0
            push!(syms, sb)
            push!(exps, eb)
        else
            exps[idx] = max(exps[idx], eb)
        end
    end
    # Sort ascending by `atom_less` to match canonical Monomial order.
    perm = sortperm(syms; lt = atom_less)
    syms = syms[perm]
    exps = exps[perm]
    deg = 0
    @inbounds for e in exps
        deg += Int(numerator(e))
    end
    return (deg, syms, exps)
end

function s_polynomial(a::AlgebraicRelation, b::AlgebraicRelation, lcm_syms::Vector{RawExpression}, lcm_exps::Vector{Rational{Int}})::Coeff
    m = Monomial{ExactComplex}(EXACT_ONE, lcm_syms, lcm_exps)
    qa = monomial_quotient_by_lead(m, a)
    qb = monomial_quotient_by_lead(m, b)
    return qa * poly_coeff(a.poly) - qb * poly_coeff(b.poly)
end

function interreduce_relations(rels::Vector{AlgebraicRelation})::Vector{AlgebraicRelation}
    cur = copy(rels)
    changed = true
    passes = 0
    while changed && passes < 8
        changed = false
        passes += 1
        i = 1
        while i <= length(cur)
            others = AlgebraicRelation[]
            sizehint!(others, length(cur) - 1)
            for j in eachindex(cur)
                j == i && continue
                push!(others, cur[j])
            end
            r = reduce_poly_mod_relations(cur[i].poly, others)
            if iszero(r)
                deleteat!(cur, i)
                changed = true
                continue
            end
            rt = coeff_tail(r)
            if rt isa Poly && !isequal(rt, cur[i].poly)
                if !is_constant_poly(rt) && verify_nonneg_int_poly(rt)
                    cur[i] = AlgebraicRelation(r)
                    changed = true
                end
            end
            i += 1
        end
    end
    return cur
end

"""
    complete_relations(rels::AbstractVector{AlgebraicRelation}; max_rels = 8, max_degree = 4) -> Vector{AlgebraicRelation}

Run bounded Buchberger S-polynomial completion and inter-reduction on `rels` under
`degrevlex`, producing a compact confluent rewrite system capped at `max_rels` relations
and total degree `max_degree`.

See also [`AlgebraicRelation`](@ref), [`reduce_relations`](@ref).
"""
function complete_relations(
        rels::AbstractVector{AlgebraicRelation};
        max_rels::Int = 8,
        max_degree::Int = 4,
    )::Vector{AlgebraicRelation}
    isempty(rels) && return AlgebraicRelation[]
    G = AlgebraicRelation[]
    for r in rels
        any(g -> isequal(g, r), G) || push!(G, r)
    end
    G = interreduce_relations(G)
    length(G) <= 1 && return G
    pairs = Tuple{Int, Int}[]
    for i in 1:length(G), j in (i + 1):length(G)
        push!(pairs, (i, j))
    end
    idx = 1
    while idx <= length(pairs) && length(G) < max_rels
        i, j = pairs[idx]
        idx += 1
        ga = G[i]
        gb = G[j]
        leads_are_coprime(ga, gb) && continue
        deg, lsyms, lexps = lcm_lead_monomial(ga, gb)
        deg > max_degree && continue
        sp = s_polynomial(ga, gb, lsyms, lexps)
        iszero(sp) && continue
        spt = coeff_tail(sp)
        spt isa Poly || continue
        rem = reduce_poly_mod_relations(spt, G)
        iszero(rem) && continue
        rt = coeff_tail(rem)
        rt isa Poly || continue
        (!is_constant_poly(rt) && verify_nonneg_int_poly(rt)) || continue
        poly_degrevlex_degree(rt) > max_degree && continue
        new_rel = AlgebraicRelation(rem)
        any(g -> isequal(g, new_rel), G) && continue
        push!(G, new_rel)
        new_idx = length(G)
        for k in 1:(new_idx - 1)
            push!(pairs, (k, new_idx))
        end
    end
    return interreduce_relations(G)
end

@inline function coeff_term_count(c::Coeff)::Int
    t = coeff_tail(c)
    t isa Native && return iszero(c) ? 0 : 1
    t isa Poly && return poly_nterms(t)
    return typemax(Int)
end

function reduce_algebraic_impl(
        c::Coeff, basis::Vector{AlgebraicRelation}, gated::Bool,
    )::Coeff
    isempty(basis) && return c
    t = coeff_tail(c)
    t isa Native && return c
    if t isa Poly
        reduced = reduce_poly_mod_relations(t, basis)
        if gated && !iszero(reduced) && coeff_term_count(reduced) >= poly_nterms(t)
            return c
        end
        return reduced
    elseif t isa RatFunc
        num_r = reduce_algebraic_impl(poly_coeff(t.num), basis, gated)
        iszero(num_r) && return CNUM_ZERO
        den = CNUM_ONE
        for (f, e) in t.den
            rf = reduce_algebraic_impl(poly_coeff(f), basis, gated)
            iszero(rf) && (rf = poly_coeff(f))
            den = den * pow_cnum_integer(rf, e)
        end
        return num_r / den
    end
    return c
end

function reduce_relations(
        c::Coeff,
        rels::AbstractVector{AlgebraicRelation};
        gated::Bool = true,
        complete::Bool = true,
        max_rels::Int = 8,
        max_degree::Int = 4,
    )::Coeff
    isempty(rels) && return c
    basis = complete ? complete_relations(rels; max_rels, max_degree) :
        (rels isa Vector{AlgebraicRelation} ? rels : collect(AlgebraicRelation, rels))
    return reduce_algebraic_impl(c, basis, gated)
end

reduce_relations(c::Coeff, rel::AlgebraicRelation; gated::Bool = true)::Coeff =
    reduce_algebraic_impl(c, AlgebraicRelation[rel], gated)
