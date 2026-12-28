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

ParamRelation(hi, lo, sign::Integer) =
    ParamRelation(hi isa Num ? hi : Num(hi), lo isa Num ? lo : Num(lo), Int8(sign))

"""
    is_usable_relation(r::ParamRelation) -> Bool

Whether both `r.hi` and `r.lo` are symbolic atoms or calls that can be matched inside
polynomial [`ExactScalar`](@ref) expressions.
"""
function is_usable_relation(r::ParamRelation)::Bool
    return is_sym_member(r.hi) && is_sym_member(r.lo)
end

function is_sym_member(x::Num)::Bool
    u = SymbolicUtils.unwrap(x)
    return u isa SymbolicUtils.BasicSymbolic && (SymbolicUtils.iscall(u) || SymbolicUtils.issym(u))
end

"""
    AlgebraicRelation(poly)
    AlgebraicRelation(lhs, rhs)

Polynomial identity `poly == 0` (or `lhs == rhs`) oriented under `degrevlex` as a
terminating rewrite rule `LM(poly) -> tail` with monic leading monomial.

Supports Bogoliubov ``|u|^2 - |v|^2 = 1``, ``\\mathrm{SU}(2)`` ``|\\alpha|^2 + |\\beta|^2 = 1``,
dressed-state dispersion ``\\Omega^2 = \\Delta^2 + 4g^2``, and coupled polynomial identities.

# Examples

```jldoctest
julia> using ExactScalars: AlgebraicRelation, reduce_relations

julia> @variables Ω Δ g;

julia> disp = AlgebraicRelation(Ω^2, Δ^2 + 4g^2);

julia> reduce_relations(ExactScalar(Δ^2 + 4g^2), disp) == ExactScalar(Ω^2)
true
```

See also [`complete_relations`](@ref), [`reduce_relations`](@ref).
"""
struct AlgebraicRelation
    lead_syms::Vector{RawExpression}
    lead_exps::Vector{Rational{Int}}
    poly::Poly
end

function AlgebraicRelation(c::ExactScalar)
    t = coeff_tail(c)
    t isa Poly || throw(ArgumentError("AlgebraicRelation requires a non-constant polynomial, got `$c`"))
    csr_is_ufd_poly(t) || throw(
        ArgumentError("AlgebraicRelation requires an exact polynomial with non-negative integer exponents and no phase or radical atoms, got `$c`"),
    )
    n = poly_nterms(t)
    lo = Int(@inbounds t.offsets[n])
    hi = Int(@inbounds t.offsets[n + 1]) - 1
    lo > hi && throw(ArgumentError("AlgebraicRelation cannot be a nonzero constant `$c`"))
    len = hi - lo + 1
    lead_syms = Vector{RawExpression}(undef, len)
    lead_exps = Vector{Rational{Int}}(undef, len)
    @inbounds for j in 1:len
        k = lo + j - 1
        lead_syms[j] = t.vars[t.var_ids[k]]
        lead_exps[j] = t.exps[k]
    end
    lc = csr_term_scalar(t, n)
    monic_c = isone(lc) ? c : c * inv(scalar_coeff(lc))
    return AlgebraicRelation(lead_syms, lead_exps, monic_c.tail::Poly)
end

AlgebraicRelation(expr) = AlgebraicRelation(to_cnum(expr))
AlgebraicRelation(lhs, rhs) = AlgebraicRelation(to_cnum(lhs) - to_cnum(rhs))

struct ParamRewrite
    lead_syms::Vector{RawExpression}
    lead_exps::Vector{Rational{Int}}
    poly::Poly
    lead_idx::Int
end

@inline rel_lead_idx(r::AlgebraicRelation)::Int = poly_nterms(r.poly)
@inline rel_lead_idx(r::ParamRewrite)::Int = r.lead_idx
@inline rel_is_descending(::AlgebraicRelation)::Bool = true
@inline rel_is_descending(r::ParamRewrite)::Bool = r.lead_idx == poly_nterms(r.poly)

const QUAD_REL_OFFSETS = Int32[Int32(1), Int32(1), Int32(2), Int32(3)]
const QUAD_REL_IDS = UInt32[UInt32(2), UInt32(1)]
const QUAD_REL_EXPS = Rational{Int}[2 // 1, 2 // 1]

@inline is_atomic_param_pair(hi_raw, lo_raw, s::Int)::Bool =
    (s == 1 || s == -1) && hi_raw isa RawExpression && lo_raw isa RawExpression &&
    is_atom(hi_raw) && is_atom(lo_raw) && !(hi_raw === lo_raw || isequal(hi_raw, lo_raw))

function build_param_rewrite(
        hi_raw::RawExpression, lo_raw::RawExpression, hf::UInt8, lf::UInt8, s::Int,
    )::ParamRewrite
    if atom_less(hi_raw, lo_raw)
        vars, flags = RawExpression[hi_raw, lo_raw], UInt8[hf, lf]
        scalars = ExactComplex[EXACT_NEG1, ExactComplex(-s, 0), EXACT_ONE]
        lead_idx = 3
    else
        vars, flags = RawExpression[lo_raw, hi_raw], UInt8[lf, hf]
        scalars = ExactComplex[EXACT_NEG1, EXACT_ONE, ExactComplex(-s, 0)]
        lead_idx = 2
    end
    poly = Poly(vars, flags, scalars, QUAD_REL_OFFSETS, QUAD_REL_IDS, QUAD_REL_EXPS)
    return ParamRewrite(RawExpression[hi_raw], Rational{Int}[2 // 1], poly, lead_idx)
end

@inline function cached_atom_flags(p::Poly, atom::RawExpression)::UInt8
    vid = find_var_id(p, atom)
    return iszero(vid) ? atom_flags(atom) : (@inbounds p.var_flags[vid])
end

function push_param_rewrite!(
        out::Vector{ParamRewrite}, r::ParamRelation, p::Poly = EMPTY_POLY,
    )::Vector{ParamRewrite}
    hi_raw, lo_raw, s = SymbolicUtils.unwrap(r.hi), SymbolicUtils.unwrap(r.lo), Int(r.sign)
    if is_atomic_param_pair(hi_raw, lo_raw, s)
        hf, lf = cached_atom_flags(p, hi_raw), cached_atom_flags(p, lo_raw)
        if iszero((hf | lf) & (VAR_PHASE | VAR_RADICAL))
            push!(out, build_param_rewrite(hi_raw, lo_raw, hf, lf, s))
            return out
        end
    end
    c = to_cnum(r.hi)^2 - s * to_cnum(r.lo)^2 - CNUM_ONE
    t = coeff_tail(c)
    if t isa Poly && csr_is_ufd_poly(t) && !is_constant_poly(t)
        ar = AlgebraicRelation(c)
        push!(out, ParamRewrite(ar.lead_syms, ar.lead_exps, ar.poly, poly_nterms(ar.poly)))
    end
    return out
end

function AlgebraicRelation(r::ParamRelation)
    hi_raw, lo_raw, s = SymbolicUtils.unwrap(r.hi), SymbolicUtils.unwrap(r.lo), Int(r.sign)
    if is_atomic_param_pair(hi_raw, lo_raw, s)
        hf, lf = atom_flags(hi_raw), atom_flags(lo_raw)
        if iszero((hf | lf) & (VAR_PHASE | VAR_RADICAL))
            if atom_less(hi_raw, lo_raw)
                vars, flags = RawExpression[hi_raw, lo_raw], UInt8[hf, lf]
                scalars = ExactComplex[EXACT_NEG1, ExactComplex(-s, 0), EXACT_ONE]
                lead = RawExpression[hi_raw]
            else
                vars, flags = RawExpression[lo_raw, hi_raw], UInt8[lf, hf]
                scalars = ExactComplex[ExactComplex(s, 0), ExactComplex(-s, 0), EXACT_ONE]
                lead = RawExpression[lo_raw]
            end
            poly = Poly(vars, flags, scalars, QUAD_REL_OFFSETS, QUAD_REL_IDS, QUAD_REL_EXPS)
            return AlgebraicRelation(lead, Rational{Int}[2 // 1], poly)
        end
    end
    hi, lo = to_cnum(r.hi), to_cnum(r.lo)
    return AlgebraicRelation(hi * hi - s * lo * lo - CNUM_ONE)
end

Base.isequal(a::AlgebraicRelation, b::AlgebraicRelation) = isequal(a.poly, b.poly)
Base.:(==)(a::AlgebraicRelation, b::AlgebraicRelation) = isequal(a, b)
Base.hash(a::AlgebraicRelation, h::UInt) = hash(:AlgebraicRelation, hash(a.poly, h))

#########################
#  Unified CSR-Native Polynomial Reduction Engine
#########################

const MAX_RELATION_TERMS = 4096
const MAX_ALGEBRAIC_STEPS = 4096

struct CompiledRel{E <: ExactGaussian}
    lead_ids::Vector{UInt32}
    lead_exps::Vector{Rational{Int}}
    tail_keys::Vector{CsrMonomialKey}
    tail_scalars::Vector{E}
end

@inline function slot_mul(::Type{E}, sa::ExactGaussian, sb::ExactGaussian)::E where {E <: ExactGaussian}
    ua = as_tier(E, unpack_scalar(sa))
    ub = as_tier(E, unpack_scalar(sb))
    return pack_scalar(E, normalize_scalar(scalar_mul(ua, ub)))
end

function csr_mapped_key(p::Poly, i::Int, vmap::M)::CsrMonomialKey where {M}
    lo = Int(@inbounds p.offsets[i])
    hi = Int(@inbounds p.offsets[i + 1]) - 1
    lo > hi && return EMPTY_CSR_KEY
    len = hi - lo + 1
    ids = Vector{UInt32}(undef, len)
    exps = Vector{Rational{Int}}(undef, len)
    @inbounds for m in 1:len
        idx = lo + m - 1
        ids[m] = vmap[p.var_ids[idx]]
        exps[m] = p.exps[idx]
    end
    return CsrMonomialKey(ids, exps)
end

function key_divides(
        k::CsrMonomialKey, lead_ids::Vector{UInt32}, lead_exps::Vector{Rational{Int}},
    )::Bool
    ks, ke = k.syms, k.exps
    nk, nl = length(ks), length(lead_ids)
    nk < nl && return false
    ik = 1
    @inbounds for il in 1:nl
        lid = lead_ids[il]
        while ik <= nk && ks[ik] < lid
            ik += 1
        end
        (ik <= nk && ks[ik] == lid) || return false
        e = ke[ik]
        (isone(denominator(e)) && e >= lead_exps[il]) || return false
        ik += 1
    end
    return true
end

function key_quotient(
        k::CsrMonomialKey, lead_ids::Vector{UInt32}, lead_exps::Vector{Rational{Int}},
    )::CsrMonomialKey
    ks, ke = k.syms, k.exps
    nk, nl = length(ks), length(lead_ids)
    ids, exps = UInt32[], Rational{Int}[]
    sizehint!(ids, nk)
    sizehint!(exps, nk)
    il = 1
    @inbounds for ik in 1:nk
        if il <= nl && ks[ik] == lead_ids[il]
            ne = ke[ik] - lead_exps[il]
            il += 1
            iszero(ne) && continue
            push!(ids, ks[ik])
            push!(exps, ne)
        else
            push!(ids, ks[ik])
            push!(exps, ke[ik])
        end
    end
    return isempty(ids) ? EMPTY_CSR_KEY : CsrMonomialKey(ids, exps)
end

function key_mul(a::CsrMonomialKey, b::CsrMonomialKey)::CsrMonomialKey
    isempty(a.syms) && return b
    isempty(b.syms) && return a
    ids, exps = csr_merge_mapped_factors(
        a.syms, a.exps, 1, length(a.syms), ID_MAP,
        b.syms, b.exps, 1, length(b.syms), ID_MAP,
    )
    return isempty(ids) ? EMPTY_CSR_KEY : CsrMonomialKey(ids, exps)
end

function active_add!(
        ::Type{E}, keys::Vector{CsrMonomialKey}, vals::Vector{E},
        k::CsrMonomialKey, v::E,
    ) where {E <: ExactGaussian}
    slot_iszero(v) && return nothing
    lo, hi = 1, length(keys)
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        km = keys[mid]
        if isequal(km, k)
            is_z, summed = slot_add(E, vals[mid], v)
            if is_z
                deleteat!(keys, mid)
                deleteat!(vals, mid)
            else
                vals[mid] = summed
            end
            return nothing
        elseif csr_key_less(km, k)
            lo = mid + 1
        else
            hi = mid - 1
        end
    end
    insert!(keys, lo, k)
    insert!(vals, lo, v)
    return nothing
end

function vars_contain_all(vars::Vector{RawExpression}, target::Vector{RawExpression})::Bool
    @inbounds for v in target
        iszero(find_var_id(vars, v)) && return false
    end
    return true
end

function map_var_ids(vars::Vector{RawExpression}, sub::Vector{RawExpression})::Vector{UInt32}
    out = Vector{UInt32}(undef, length(sub))
    @inbounds for i in eachindex(sub)
        out[i] = find_var_id(vars, sub[i])
    end
    return out
end

function csr_can_reduce(
        p::Poly, rels::Vector{R}, skip::Int,
    )::Bool where {R <: Union{AlgebraicRelation, ParamRewrite}}
    nt = poly_nterms(p)
    @inbounds for j in eachindex(rels)
        j == skip && continue
        r = rels[j]
        nlead = length(r.lead_syms)
        if nlead == 1
            vid = find_var_id(p, r.lead_syms[1])
            iszero(vid) && continue
            re = r.lead_exps[1]
            for i in 1:nt
                k = csr_find_var_in_term(p, i, vid)
                (!iszero(k) && isone(denominator(p.exps[k])) && p.exps[k] >= re) && return true
            end
        else
            lead_vids = map_var_ids(p.vars, r.lead_syms)
            any(iszero, lead_vids) && continue
            for i in 1:nt
                ok = true
                for m in 1:nlead
                    k = csr_find_var_in_term(p, i, lead_vids[m])
                    if iszero(k) || !isone(denominator(p.exps[k])) || p.exps[k] < r.lead_exps[m]
                        ok = false
                        break
                    end
                end
                ok && return true
            end
        end
    end
    return false
end

function compile_relation_typed(
        ::Type{E}, r::R, rscalars::Vector{S}, vars::Vector{RawExpression},
    )::CompiledRel{E} where {E <: ExactGaussian, S <: ExactGaussian, R <: Union{AlgebraicRelation, ParamRewrite}}
    rp = r.poly
    rmap = map_var_ids(vars, rp.vars)
    lead_ids = map_var_ids(vars, r.lead_syms)
    lead_idx = rel_lead_idx(r)
    n = length(rscalars)
    tail_keys = Vector{CsrMonomialKey}(undef, n - 1)
    tail_scalars = Vector{E}(undef, n - 1)
    pos = 0
    @inbounds for i in 1:n
        i == lead_idx && continue
        pos += 1
        tail_keys[pos] = csr_mapped_key(rp, i, rmap)
        tail_scalars[pos] = -as_tier(E, rscalars[i])
    end
    return CompiledRel{E}(lead_ids, r.lead_exps, tail_keys, tail_scalars)
end

function init_active_keys(p::Poly, n::Int, vmap::M)::Vector{CsrMonomialKey} where {M}
    out = Vector{CsrMonomialKey}(undef, n)
    @inbounds for i in 1:n
        out[i] = csr_mapped_key(p, i, vmap)
    end
    return out
end

function reduce_poly_in_tier(
        ::Type{E}, p::Poly, scalars::Vector{S}, rels::Vector{R}, skip::Int,
    )::ExactScalar where {E <: ExactGaussian, S <: ExactGaussian, R <: Union{AlgebraicRelation, ParamRewrite}}
    vars, flags = p.vars, p.var_flags
    descending = true
    @inbounds for j in eachindex(rels)
        j == skip && continue
        r = rels[j]
        descending &= rel_is_descending(r)
        rp = r.poly
        if !vars_contain_all(vars, rp.vars)
            vars, flags, _, _ = unify_vars(vars, flags, rp.vars, rp.var_flags)
        end
    end
    compiled = CompiledRel{E}[]
    sizehint!(compiled, length(rels))
    @inbounds for j in eachindex(rels)
        j == skip && continue
        r = rels[j]
        push!(compiled, compile_relation_typed(E, r, r.poly.scalars, vars))
    end
    n = length(scalars)
    active_keys = vars === p.vars ?
        init_active_keys(p, n, ID_MAP) :
        init_active_keys(p, n, map_var_ids(vars, p.vars))
    active_vals = Vector{E}(undef, n)
    @inbounds for i in 1:n
        active_vals[i] = rebind_slot(E, scalars[i])
    end
    rem_keys, rem_vals = CsrMonomialKey[], E[]
    steps = 0
    while !isempty(active_keys) && steps < MAX_ALGEBRAIC_STEPS
        length(active_keys) + length(rem_keys) > MAX_RELATION_TERMS && return poly_coeff(p)
        k_top = pop!(active_keys)
        s_top = pop!(active_vals)
        slot_iszero(s_top) && continue
        reduced = false
        @inbounds for r in compiled
            if key_divides(k_top, r.lead_ids, r.lead_exps)
                q_key = key_quotient(k_top, r.lead_ids, r.lead_exps)
                for m in eachindex(r.tail_keys)
                    nv = slot_mul(E, s_top, r.tail_scalars[m])
                    slot_iszero(nv) && continue
                    active_add!(E, active_keys, active_vals, key_mul(q_key, r.tail_keys[m]), nv)
                end
                steps += 1
                reduced = true
                break
            end
        end
        if !reduced
            if descending
                push!(rem_keys, k_top)
                push!(rem_vals, s_top)
            else
                active_add!(E, rem_keys, rem_vals, k_top, s_top)
            end
        end
    end
    !isempty(active_keys) && return poly_coeff(p)
    isempty(rem_keys) && return CNUM_ZERO
    if length(rem_keys) == 1 && isempty(rem_keys[1].syms)
        return scalar_coeff(unpack_scalar(rem_vals[1]))
    end
    return from_csr_poly(csr_pack_ordered_poly(vars, flags, rem_keys, rem_vals, descending))
end

function reduce_poly_mod_relations(
        p::Poly, rels::Vector{R}, skip::Int = 0,
    )::ExactScalar where {R <: Union{AlgebraicRelation, ParamRewrite}}
    (isempty(rels) || (length(rels) == 1 && skip == 1)) && return poly_coeff(p)
    csr_can_reduce(p, rels, skip) || return poly_coeff(p)
    need_big = is_big(p)
    if !need_big
        @inbounds for j in eachindex(rels)
            j == skip && continue
            if is_big(rels[j].poly)
                need_big = true
                break
            end
        end
    end
    need_big && return reduce_poly_in_tier(BigExactComplex, p, p.scalars, rels, skip)
    try
        return reduce_poly_in_tier(ExactComplex, p, p.scalars, rels, skip)
    catch err
        err isa OverflowError || rethrow()
        return reduce_poly_in_tier(BigExactComplex, p, p.scalars, rels, skip)
    end
end

#########################
#  Trig Auto-Discovery & Transient Raw Reduction
#########################

@inline function strip_conj(s)
    (s isa SymbolicUtils.BasicSymbolic && is_call_of(s, conj)) &&
        return (SymbolicUtils.arguments(s)[1], true)
    return (s, false)
end

@inline is_unary_call(x) =
    x isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(x) &&
    length(SymbolicUtils.arguments(x)) == 1

is_trig(op) = op === cos || op === sin || op === cosh || op === sinh
is_trig_call(x::SymbolicUtils.BasicSymbolic) =
    SymbolicUtils.iscall(x) && is_trig(SymbolicUtils.operation(x))
has_symbolic_trig(x) = has_subterm(is_trig_call, x)
@inline is_trig_relation(r::ParamRelation) =
    is_trig_call(SymbolicUtils.unwrap(r.hi)) && is_trig_call(SymbolicUtils.unwrap(r.lo))

function for_trig_pairs(f::F, factors::Vector{RawExpression}) where {F}
    @inbounds for i in eachindex(factors)
        core, wrapped = strip_conj(factors[i])
        is_unary_call(core) || continue
        op = SymbolicUtils.operation(core)
        (op === cos || op === cosh) || continue
        target = op === cos ? sin : sinh
        sign = op === cos ? Int8(-1) : Int8(1)
        arg = only(SymbolicUtils.arguments(core))
        for j in eachindex(factors)
            j == i && continue
            ccore, cwrapped = strip_conj(factors[j])
            (cwrapped == wrapped && is_unary_call(ccore) && SymbolicUtils.operation(ccore) === target) ||
                continue
            carg = only(SymbolicUtils.arguments(ccore))
            if carg === arg || isequal(carg, arg)
                f(i, j, sign)
                break
            end
        end
    end
    return nothing
end

function collect_trig!(store::Vector{RawExpression}, x)
    (x isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(x)) || return store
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

function reduce_raw_via_transient(
        c::ExactScalar, rels::Vector{ParamRelation}, gated::Bool,
    )::ExactScalar
    tail = coeff_tail(c)
    tail isa RawSymbolicCoeff || return c
    fwd, back, seen_hi = Dict{Num, Num}(), Dict{Num, Num}(), Set{Num}()
    trels = ParamRelation[]
    tag = string(gensym(:sqa_rel))
    idx = 0
    transient_for(member::Num) = get!(fwd, member) do
        idx += 1
        sym = Symbol(tag, '_', lpad(idx, 6, '0'))
        t = Num(SymbolicUtils.Sym{SymbolicUtils.SymReal}(sym; type = Real))
        back[t] = member
        return t
    end
    for r in rels
        r.hi in seen_hi && continue
        push!(seen_hi, r.hi)
        push!(trels, ParamRelation(transient_for(r.hi), transient_for(r.lo), r.sign))
    end
    isempty(trels) && return c
    sub = to_cnum(SymbolicUtils.unwrap(Symbolics.substitute(Num(tail.expr), fwd)))
    reduced = reduce_param_impl(sub, trels, gated)
    isequal(reduced, sub) && return c
    reduced.tail isa Native && return reduced
    return to_cnum(SymbolicUtils.unwrap(Symbolics.substitute(Num(raw_tail(reduced)), back)))
end

#########################
#  Bounded Buchberger Completion
#########################

function has_relation(rels::Vector{AlgebraicRelation}, r::AlgebraicRelation)::Bool
    @inbounds for g in rels
        isequal(g, r) && return true
    end
    return false
end

function leads_are_coprime(a::AlgebraicRelation, b::AlgebraicRelation)::Bool
    @inbounds for sa in a.lead_syms
        iszero(find_var_id(b.lead_syms, sa)) || return false
    end
    return true
end

function lcm_lead_monomial(
        a::AlgebraicRelation, b::AlgebraicRelation,
    )::Tuple{Int, Vector{RawExpression}, Vector{Rational{Int}}}
    asyms, aexps, bsyms, bexps = a.lead_syms, a.lead_exps, b.lead_syms, b.lead_exps
    na, nb = length(asyms), length(bsyms)
    syms, exps = RawExpression[], Rational{Int}[]
    ia, ib, deg = 1, 1, 0
    @inbounds while ia <= na || ib <= nb
        if ib > nb || (ia <= na && atom_less(asyms[ia], bsyms[ib]))
            s, e = asyms[ia], aexps[ia]
            ia += 1
        elseif ia > na || atom_less(bsyms[ib], asyms[ia])
            s, e = bsyms[ib], bexps[ib]
            ib += 1
        else
            s, e = asyms[ia], max(aexps[ia], bexps[ib])
            ia += 1
            ib += 1
        end
        push!(syms, s)
        push!(exps, e)
        deg += Int(numerator(e))
    end
    return (deg, syms, exps)
end

function factors_quotient_by_lead(
        syms::Vector{RawExpression}, exps::Vector{Rational{Int}}, r::AlgebraicRelation,
    )::ExactScalar
    qvars, qexps = RawExpression[], Rational{Int}[]
    @inbounds for i in eachindex(syms)
        j = Int(find_var_id(r.lead_syms, syms[i]))
        ne = j == 0 ? exps[i] : (exps[i] - r.lead_exps[j])
        if !iszero(ne)
            push!(qvars, syms[i])
            push!(qexps, ne)
        end
    end
    isempty(qvars) && return CNUM_ONE
    nq = length(qvars)
    return from_csr_poly(
        Poly(qvars, build_var_flags(qvars), ExactComplex[EXACT_ONE], Int32[Int32(1), Int32(nq + 1)], UInt32[UInt32(i) for i in 1:nq], qexps),
    )
end

function poly_lead_degree(p::Poly)::Int
    d = 0
    @inbounds for k in csr_term_range(p, poly_nterms(p))
        d += Int(numerator(p.exps[k]))
    end
    return d
end

function interreduce_relations(rels::Vector{AlgebraicRelation})::Vector{AlgebraicRelation}
    cur = copy(rels)
    changed, passes = true, 0
    while changed && passes < 8
        changed = false
        passes += 1
        i = 1
        while i <= length(cur)
            r = reduce_poly_mod_relations(cur[i].poly, cur, i)
            if iszero(r)
                deleteat!(cur, i)
                changed = true
                continue
            end
            rt = coeff_tail(r)
            if rt isa Poly && !isequal(rt, cur[i].poly) && !is_constant_poly(rt) && csr_is_ufd_poly(rt)
                cur[i] = AlgebraicRelation(r)
                changed = true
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
    initial = AlgebraicRelation[]
    for r in rels
        has_relation(initial, r) || push!(initial, r)
    end
    G = interreduce_relations(initial)
    length(G) <= 1 && return G
    pairs = Tuple{Int, Int}[]
    for i in 1:length(G), j in (i + 1):length(G)
        push!(pairs, (i, j))
    end
    idx = 1
    while idx <= length(pairs) && length(G) < max_rels
        i, j = pairs[idx]
        idx += 1
        ga, gb = G[i], G[j]
        leads_are_coprime(ga, gb) && continue
        deg, lsyms, lexps = lcm_lead_monomial(ga, gb)
        deg > max_degree && continue
        sp = factors_quotient_by_lead(lsyms, lexps, ga) * poly_coeff(ga.poly) -
            factors_quotient_by_lead(lsyms, lexps, gb) * poly_coeff(gb.poly)
        spt = coeff_tail(sp)
        spt isa Poly || continue
        rem = reduce_poly_mod_relations(spt, G)
        rt = coeff_tail(rem)
        rt isa Poly || continue
        (!is_constant_poly(rt) && csr_is_ufd_poly(rt)) || continue
        poly_lead_degree(rt) > max_degree && continue
        new_rel = AlgebraicRelation(rem)
        has_relation(G, new_rel) && continue
        push!(G, new_rel)
        new_idx = length(G)
        for k in 1:(new_idx - 1)
            push!(pairs, (k, new_idx))
        end
    end
    return interreduce_relations(G)
end

#########################
#  Reduction Entry Points & Simplification
#########################

const EMPTY_PARAM_RELS = ParamRelation[]

@inline function coeff_term_count(c::ExactScalar)::Int
    t = coeff_tail(c)
    t isa Native && return iszero(c) ? 0 : 1
    t isa Poly && return poly_nterms(t)
    return typemax(Int)
end

function reduce_poly_gated(
        t::Poly, basis::Vector{R}, gated::Bool,
    )::ExactScalar where {R <: Union{AlgebraicRelation, ParamRewrite}}
    reduced = reduce_poly_mod_relations(t, basis)
    if gated && !iszero(reduced) && coeff_term_count(reduced) >= poly_nterms(t)
        return poly_coeff(t)
    end
    return reduced
end

function reduce_algebraic_impl(c::ExactScalar, basis::Vector{AlgebraicRelation}, gated::Bool)::ExactScalar
    isempty(basis) && return c
    t = coeff_tail(c)
    t isa Poly && return reduce_poly_gated(t, basis, gated)
    t isa RatFunc && return map_ratfunc(f -> reduce_poly_gated(f, basis, gated), t, true)
    return c
end

function param_rel_relevant(p::Poly, r::ParamRelation)::Bool
    hi_raw = SymbolicUtils.unwrap(r.hi)
    (hi_raw isa RawExpression && is_atom(hi_raw)) || return true
    return !iszero(find_var_id(p, hi_raw))
end

function reduce_poly_param_rels(t::Poly, rels::Vector{ParamRelation}, gated::Bool)::ExactScalar
    has_trig = csr_has_trig_factor(t)
    (has_trig || any(r -> param_rel_relevant(t, r), rels)) || return poly_coeff(t)
    rewrites = ParamRewrite[]
    sizehint!(rewrites, length(rels) + 2)
    for r in rels
        push_param_rewrite!(rewrites, r, t)
    end
    if has_trig
        for_trig_pairs(t.vars) do i, j, sign
            head = @inbounds t.vars[i]
            tail = @inbounds t.vars[j]
            any(r -> length(r.lead_syms) == 1 && (r.lead_syms[1] === head || r.lead_syms[1] === tail), rewrites) &&
                return nothing
            push!(
                rewrites,
                build_param_rewrite(head, tail, @inbounds(t.var_flags[i]), @inbounds(t.var_flags[j]), Int(sign)),
            )
            return nothing
        end
    end
    isempty(rewrites) && return poly_coeff(t)
    return reduce_poly_gated(t, rewrites, gated)
end

function reduce_param_impl(c::ExactScalar, rels::Vector{ParamRelation}, gated::Bool)::ExactScalar
    t = coeff_tail(c)
    t isa Poly && return reduce_poly_param_rels(t, rels, gated)
    t isa RatFunc && return map_ratfunc(f -> reduce_poly_param_rels(f, rels, gated), t, true)
    return c
end

function reduce_all(
        c::ExactScalar, rels::Vector{ParamRelation}, gated::Bool, scratch::Vector{ParamRelation},
    )::ExactScalar
    t = coeff_tail(c)
    t isa Native && return c
    t isa Poly && return reduce_poly_param_rels(t, rels, gated)
    t isa RatFunc && return map_ratfunc(f -> reduce_poly_param_rels(f, rels, gated), t, true)
    empty!(scratch)
    append!(scratch, rels)
    if has_symbolic_trig(t.expr)
        trigs = collect_trig!(RawExpression[], t.expr)
        for_trig_pairs(trigs) do i, j, sign
            head = @inbounds trigs[i]
            any(q -> SymbolicUtils.unwrap(q.hi) === head, scratch) && return nothing
            push!(scratch, ParamRelation(Num(head), Num(@inbounds trigs[j]), sign))
            return nothing
        end
    elseif all(is_trig_relation, rels)
        return c
    end
    isempty(scratch) && return c
    return reduce_raw_via_transient(c, scratch, gated)
end

reduce_trig(c::ExactScalar)::ExactScalar =
    (t = coeff_tail(c); t isa Poly ? reduce_poly_param_rels(t, EMPTY_PARAM_RELS, true) : c)

"""
    reduce_relations(c::ExactScalar, rel::AlgebraicRelation; gated::Bool = true) -> ExactScalar
    reduce_relations(c::ExactScalar, rels::AbstractVector{AlgebraicRelation}; gated::Bool = true, complete::Bool = true, max_rels::Int = 8, max_degree::Int = 4) -> ExactScalar
    reduce_relations(c::ExactScalar, rels::AbstractVector{ParamRelation}; gated::Bool = true) -> ExactScalar

Reduce `c` modulo one or more polynomial [`AlgebraicRelation`](@ref)s (optionally completed
via [`complete_relations`](@ref)). When
`gated = true`, a reduction is kept only if it simplifies to zero or strictly reduces term
count.

# Examples

```jldoctest
julia> using ExactScalars: AlgebraicRelation, reduce_relations

julia> @variables u v;

julia> rel = AlgebraicRelation(u^2 - v^2, 1);

julia> reduce_relations(ExactScalar(u^2 - v^2), rel)
1
```

See also [`AlgebraicRelation`](@ref), [`complete_relations`](@ref).
"""
function reduce_relations(
        c::ExactScalar,
        rels::AbstractVector{AlgebraicRelation};
        gated::Bool = true,
        complete::Bool = true,
        max_rels::Int = 8,
        max_degree::Int = 4,
    )::ExactScalar
    isempty(rels) && return c
    basis = complete ? complete_relations(rels; max_rels, max_degree) :
        (rels isa Vector{AlgebraicRelation} ? rels : collect(AlgebraicRelation, rels))
    return reduce_algebraic_impl(c, basis, gated)
end

reduce_relations(c::ExactScalar, rel::AlgebraicRelation; gated::Bool = true)::ExactScalar =
    reduce_algebraic_impl(c, AlgebraicRelation[rel], gated)

function reduce_relations(
        c::ExactScalar, rels::AbstractVector{ParamRelation}; gated::Bool = true,
    )::ExactScalar
    rel_vec = rels isa Vector{ParamRelation} ? rels : collect(ParamRelation, rels)
    return reduce_all(c, rel_vec, gated, ParamRelation[])
end

simplify_raw_component(x; kwargs...) = Num(SymbolicUtils.simplify(SymbolicUtils.expand(x); kwargs...))
contains_division(x) = has_subterm(y -> is_call_of(y, /), x)

function poly_has_trig_or_hyp(p::Poly)::Tuple{Bool, Bool}
    has_circ, all_circ_real, has_hyp = false, true, false
    @inbounds for s in p.vars
        core = first(strip_conj(s))
        is_unary_call(core) || continue
        op = SymbolicUtils.operation(core)
        if op === cos || op === sin
            SymbolicUtils.symtype(only(SymbolicUtils.arguments(core))) <: Real ?
                (has_circ = true) : (all_circ_real = false)
        elseif op === cosh || op === sinh
            has_hyp = true
        end
    end
    return (has_circ && all_circ_real, has_hyp)
end

function simplify_prefactor(x::ExactScalar; kwargs...)
    is_native(x) && return x
    tail = coeff_tail(x)
    if tail isa Poly
        r = reduce_trig(x)
        iszero(r) && return CNUM_ZERO
        rt = coeff_tail(r)
        if rt isa Poly && poly_nterms(rt) <= 64
            has_circ, has_hyp = poly_has_trig_or_hyp(rt)
            if (has_circ || has_hyp) && iszero(exponential_form_impl(r, has_hyp))
                return CNUM_ZERO
            end
        end
        return r
    elseif tail isa RatFunc
        has_circ, has_hyp = poly_has_trig_or_hyp(tail.num)
        if (has_circ || has_hyp) && poly_nterms(tail.num) <= 64
            iszero(exponential_form_impl(x, has_hyp)) && return CNUM_ZERO
        end
        return map_ratfunc(f -> reduce_trig(poly_coeff(f)), tail, true)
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
    return to_cnum(simplify_raw(SymbolicUtils.expand(tail.expr); kwargs...))
end

SymbolicUtils.simplify(c::ExactScalar; kwargs...) = simplify_prefactor(c; kwargs...)
