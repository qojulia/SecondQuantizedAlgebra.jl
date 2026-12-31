# Zero-global-state per-Poly Compressed Sparse Row (CSR) storage and hot kernels.
#
# Every `Poly` owns a compact sorted table `vars` of the unique atoms appearing in its
# terms, a parallel `var_flags` bitmask for O(V) structural queries, a contiguous scalar
# array (`Vector{ExactComplex}` or `Vector{BigExactComplex}`), CSR `offsets`, and parallel
# `var_ids::Vector{UInt32}` / `exps::Vector{Rational{Int}}` slices. Because `vars` contains
# only active atoms sorted strictly ascending by `atom_less`, equal polynomials have
# identical `vars`, `offsets`, `var_ids`, and `exps`.

@inline function op_name(@nospecialize(op))::Symbol
    (op isa Function || op isa DataType) && return nameof(op)
    op isa RawExpression && SymbolicUtils.issym(op) && return nameof(op)::Symbol
    return Symbol(typeof(op))
end

@inline function atom_rank(a::RawExpression)::Int
    is_radical_atom(a) && return 0
    SymbolicUtils.issym(a) && return 1
    SymbolicUtils.isconst(a) && return 2
    SymbolicUtils.iscall(a) && return 3
    return 4
end

@noinline fallback_raw_less(a::RawExpression, b::RawExpression)::Bool =
    sprint(show, a) < sprint(show, b)

@inline function fallback_arg_rank(@nospecialize(a))::Int
    a isa Int && return 0
    a isa Symbol && return 1
    a isa RawExpression && return 2
    return 3
end

@noinline function fallback_arg_less(@nospecialize(a), @nospecialize(b))::Bool
    ra, rb = fallback_arg_rank(a), fallback_arg_rank(b)
    ra != rb && return ra < rb
    ra == 0 && return (a::Int) < (b::Int)
    ra == 1 && return (a::Symbol) < (b::Symbol)
    ra == 2 && return fallback_raw_less(a::RawExpression, b::RawExpression)
    isequal(a, b) && return false
    ha, hb = hash(a), hash(b)
    ha != hb && return ha < hb
    return sprint(show, a) < sprint(show, b)
end

function atom_less(a::RawExpression, b::RawExpression)::Bool
    a === b && return false
    ra, rb = atom_rank(a), atom_rank(b)
    ra != rb && return ra < rb
    if ra == 0
        pa = a.val::RadicalPrime
        pb = b.val::RadicalPrime
        return pa < pb
    elseif ra == 1
        na = nameof(a)::Symbol
        nb = nameof(b)::Symbol
        na != nb && return na < nb
        isequal(a, b) && return false
        return hash(a) < hash(b)
    elseif ra == 2
        isequal(a, b) && return false
        return fallback_raw_less(a, b)
    elseif ra == 3
        oa_raw = SymbolicUtils.operation(a)
        ob_raw = SymbolicUtils.operation(b)
        oa = op_name(oa_raw)
        ob = op_name(ob_raw)
        oa != ob && return oa < ob
        if oa_raw !== ob_raw && oa_raw isa RawExpression && ob_raw isa RawExpression
            atom_less(oa_raw, ob_raw) && return true
            atom_less(ob_raw, oa_raw) && return false
        end
        aa, ab = SymbolicUtils.arguments(a), SymbolicUtils.arguments(b)
        la, lb = length(aa), length(ab)
        la != lb && return la < lb
        @inbounds for i in 1:la
            ai, bi = aa[i], ab[i]
            ai === bi && continue
            if ai isa RawExpression && bi isa RawExpression
                atom_less(ai, bi) && return true
                atom_less(bi, ai) && return false
            else
                fallback_arg_less(ai, bi) && return true
                fallback_arg_less(bi, ai) && return false
            end
        end
        isequal(a, b) && return false
        fallback_raw_less(a, b) && return true
        fallback_raw_less(b, a) && return false
        return hash(a) < hash(b)
    end
    isequal(a, b) && return false
    return fallback_raw_less(a, b)
end

function insertion_sort!(v::AbstractVector, lt::F) where {F}
    @inbounds for i in 2:length(v)
        x = v[i]
        j = i - 1
        while j >= 1 && lt(x, v[j])
            v[j + 1] = v[j]
            j -= 1
        end
        v[j + 1] = x
    end
    return v
end

@inline function small_sort!(v::AbstractVector, lt::F) where {F}
    length(v) <= 32 && return insertion_sort!(v, lt)
    return sort!(v; alg = MergeSort, lt = lt)
end

function sort_factors!(syms::Vector{RawExpression}, exps::Vector{Rational{Int}})
    @inbounds for i in 2:length(syms)
        s = syms[i]
        e = exps[i]
        j = i - 1
        while j >= 1 && atom_less(s, syms[j])
            syms[j + 1] = syms[j]
            exps[j + 1] = exps[j]
            j -= 1
        end
        j == i - 1 && continue
        syms[j + 1] = s
        exps[j + 1] = e
    end
    return syms
end

@inline function is_merged(syms::Vector{RawExpression}, exps::Vector{Rational{Int}})
    @inbounds for i in eachindex(syms)
        iszero(exps[i]) && return false
        i > 1 && (syms[i] === syms[i - 1] || isequal(syms[i], syms[i - 1])) && return false
    end
    return true
end

function merge_factor_list(syms::Vector{RawExpression}, exps::Vector{Rational{Int}})
    n = length(syms)
    n <= 1 && return (syms, exps)
    sort_factors!(syms, exps)
    is_merged(syms, exps) && return (syms, exps)
    osyms = RawExpression[]
    oexps = Rational{Int}[]
    sizehint!(osyms, n)
    sizehint!(oexps, n)
    i = 1
    @inbounds while i <= n
        s = syms[i]
        e = exps[i]
        j = i + 1
        while j <= n && (syms[j] === s || isequal(syms[j], s))
            e += exps[j]
            j += 1
        end
        e != 0 && (push!(osyms, s); push!(oexps, e))
        i = j
    end
    return (osyms, oexps)
end

struct FactorKey{T}
    syms::Vector{T}
    exps::Vector{Rational{Int}}
end
const CsrMonomialKey = FactorKey{UInt32}

Base.isequal(a::FactorKey{UInt32}, b::FactorKey{UInt32}) = a.syms == b.syms && a.exps == b.exps
function Base.isequal(a::FactorKey{RawExpression}, b::FactorKey{RawExpression})
    length(a.syms) == length(b.syms) || return false
    a.exps == b.exps || return false
    @inbounds for i in eachindex(a.syms)
        (a.syms[i] === b.syms[i] || isequal(a.syms[i], b.syms[i])) || return false
    end
    return true
end
Base.:(==)(a::FactorKey{T}, b::FactorKey{T}) where {T} = isequal(a, b)
function Base.hash(k::FactorKey, h::UInt)
    h = hash(length(k.syms), h)
    @inbounds for i in eachindex(k.syms)
        h = hash(k.exps[i], hash(k.syms[i], h))
    end
    return h
end

const VAR_RADICAL = UInt8(1)
const VAR_PHASE = UInt8(2)
const VAR_COMPLEX = UInt8(4)
const VAR_REAL = UInt8(8)
const VAR_TRIG = UInt8(16)

"""
    Poly

A sparse multivariate polynomial over named parameters stored in a flat per-polynomial CSR
layout (zero global state, zero per-term vector allocations), kept off SymbolicUtils
hashconsing and lowered to `Complex{Num}` only at the symbolic boundaries.
"""
struct Poly
    vars::Vector{RawExpression}
    var_flags::Vector{UInt8}
    scalars::Union{Vector{ExactComplex}, Vector{BigExactComplex}}
    offsets::Vector{Int32}
    var_ids::Vector{UInt32}
    exps::Vector{Rational{Int}}
end

const EMPTY_VARS = RawExpression[]
const EMPTY_FLAGS = UInt8[]
const EMPTY_OFFSETS = Int32[1]
const CONST_OFFSETS = Int32[1, 1]
const EMPTY_VAR_IDS = UInt32[]
const EMPTY_EXPS = Rational{Int}[]
const EMPTY_CSR_KEY = CsrMonomialKey(EMPTY_VAR_IDS, EMPTY_EXPS)

@inline constant_poly(x::E) where {E <: ExactGaussian} =
    Poly(EMPTY_VARS, EMPTY_FLAGS, E[x], CONST_OFFSETS, EMPTY_VAR_IDS, EMPTY_EXPS)

const EMPTY_POLY = Poly(EMPTY_VARS, EMPTY_FLAGS, ExactComplex[], EMPTY_OFFSETS, EMPTY_VAR_IDS, EMPTY_EXPS)
const POLY_ONE = constant_poly(one(ExactComplex))

@inline function atom_flags(s::RawExpression)::UInt8
    f = UInt8(0)
    is_radical_atom(s) && (f |= VAR_RADICAL)
    is_phase(s) && (f |= VAR_PHASE)
    is_complex_atom(s) && (f |= VAR_COMPLEX)
    if !is_phase(s) && !is_imaginary_unit(s) && SymbolicUtils.symtype(s) <: Real
        f |= VAR_REAL
    end
    core = first(strip_conj(s))
    if is_unary_call(core)
        op = SymbolicUtils.operation(core)
        (op === cos || op === cosh) && (f |= VAR_TRIG)
    end
    return f
end

function build_var_flags(vars::Vector{RawExpression})::Vector{UInt8}
    flags = Vector{UInt8}(undef, length(vars))
    @inbounds for i in eachindex(vars)
        flags[i] = atom_flags(vars[i])
    end
    return flags
end

@inline poly_nterms(p::Poly)::Int = length(p.scalars)
@inline poly_is_empty(p::Poly)::Bool = isempty(p.scalars)
@inline is_constant_poly(p::Poly)::Bool = length(p.scalars) == 1 && p.offsets[1] == p.offsets[2]
@inline poly_constant_scalar(p::Poly) = unpack_scalar(p.scalars[1])

@inline csr_term_range(p::Poly, i::Int) = Int(@inbounds p.offsets[i]):(Int(@inbounds p.offsets[i + 1]) - 1)
@inline csr_term_length(p::Poly, i::Int)::Int = Int(@inbounds p.offsets[i + 1]) - Int(@inbounds p.offsets[i])
@inline csr_term_is_constant(p::Poly, i::Int)::Bool = (@inbounds p.offsets[i]) == (@inbounds p.offsets[i + 1])

@inline function csr_term_scalar(p::Poly, i::Int)::CoeffScalar
    s = p.scalars
    return s isa Vector{ExactComplex} ? unpack_scalar(@inbounds s[i]) : unpack_scalar(@inbounds s[i])
end

@inline function csr_find_var_in_term(p::Poly, i::Int, vid::UInt32)::Int
    iszero(vid) && return 0
    lo = Int(@inbounds p.offsets[i])
    hi = Int(@inbounds p.offsets[i + 1]) - 1
    @inbounds for k in lo:hi
        v = p.var_ids[k]
        v == vid && return k
        v > vid && return 0
    end
    return 0
end

@inline function csr_term_exp(p::Poly, i::Int, vid::UInt32)::Rational{Int}
    k = csr_find_var_in_term(p, i, vid)
    return iszero(k) ? (0 // 1) : @inbounds p.exps[k]
end

@inline function csr_term_phase_pos(p::Poly, i::Int)::Int
    lo = Int(@inbounds p.offsets[i])
    hi = Int(@inbounds p.offsets[i + 1]) - 1
    @inbounds for k in lo:hi
        !iszero(p.var_flags[p.var_ids[k]] & VAR_PHASE) && return k
    end
    return 0
end

function csr_extract_term_coeff(
        p::Poly, scalars::Vector{E}, i::Int, skip_k::Int = 0,
    )::ExactScalar where {E <: ExactGaussian}
    lo = Int(@inbounds p.offsets[i])
    hi = Int(@inbounds p.offsets[i + 1]) - 1
    len = hi - lo + 1 - (lo <= skip_k <= hi ? 1 : 0)
    s = @inbounds scalars[i]
    len == 0 && return scalar_coeff(unpack_scalar(s))
    vars = Vector{RawExpression}(undef, len)
    flags = Vector{UInt8}(undef, len)
    ids = Vector{UInt32}(undef, len)
    exps = Vector{Rational{Int}}(undef, len)
    pos = 1
    @inbounds for k in lo:hi
        k == skip_k && continue
        vid = p.var_ids[k]
        vars[pos] = p.vars[vid]
        flags[pos] = p.var_flags[vid]
        ids[pos] = UInt32(pos)
        exps[pos] = p.exps[k]
        pos += 1
    end
    return from_csr_poly(Poly(vars, flags, E[s], Int32[Int32(1), Int32(len + 1)], ids, exps))
end

@inline function csr_unit_poly(s::RawExpression, e::Rational{Int})::Poly
    return Poly(
        RawExpression[s],
        UInt8[atom_flags(s)],
        ExactComplex[one(ExactComplex)],
        Int32[Int32(1), Int32(2)],
        UInt32[UInt32(1)],
        Rational{Int}[e],
    )
end

function canonicalize_term_factors!(
        ::Type{E},
        scalar::Union{ComplexF64, E},
        syms::Vector{RawExpression},
        exps::Vector{Rational{Int}},
    )::Tuple{Union{ComplexF64, E}, Vector{RawExpression}, Vector{Rational{Int}}} where {E <: ExactGaussian}
    n = length(syms)
    if n == 0
        return (normalize_scalar(scalar), EMPTY_VARS, EMPTY_EXPS)
    elseif n == 1 && iszero(@inbounds exps[1])
        return (normalize_scalar(scalar), EMPTY_VARS, EMPTY_EXPS)
    end
    several_phases = count(is_phase, syms) > 1
    csyms, cexps = merge_factor_list(syms, exps)
    sc::Union{ComplexF64, E} = scalar
    if several_phases && any(is_phase, csyms)
        sc, csyms, cexps = canonical_phase_factors!(E, sc, csyms, cexps)
    end
    sc = normalize_scalar(sc)
    if needs_radical_fold(csyms, cexps)
        sc, csyms, cexps = fold_radicals(E, sc, csyms, cexps)
    end
    return (sc, csyms, cexps)
end

function csr_single_term(
        ::Type{E},
        scalar::Union{ComplexF64, E},
        syms::Vector{RawExpression},
        exps::Vector{Rational{Int}},
    )::Poly where {E <: ExactGaussian}
    sc, csyms, cexps = canonicalize_term_factors!(E, scalar, syms, exps)
    iszero(sc) && return Poly(EMPTY_VARS, EMPTY_FLAGS, E[], EMPTY_OFFSETS, EMPTY_VAR_IDS, EMPTY_EXPS)
    k = length(csyms)
    k == 0 && return constant_poly(pack_scalar(E, sc))
    var_flags = build_var_flags(csyms)
    var_ids = UInt32[UInt32(i) for i in 1:k]
    return Poly(csyms, var_flags, E[pack_scalar(E, sc)], Int32[Int32(1), Int32(k + 1)], var_ids, cexps)
end

function csr_single_term_coeff(
        scalar::CoeffScalar,
        syms::Vector{RawExpression},
        exps::Vector{Rational{Int}},
    )::ExactScalar
    if scalar isa BigExactComplex
        return from_csr_poly(csr_single_term(BigExactComplex, scalar, syms, exps))
    end
    try
        return from_csr_poly(csr_single_term(ExactComplex, scalar, syms, exps))
    catch err
        err isa OverflowError || rethrow()
        return from_csr_poly(csr_single_term(BigExactComplex, as_tier(BigExactComplex, scalar), syms, exps))
    end
end

@inline function slot_add_raw(::Type{E}, sa::ExactGaussian, sb::ExactGaussian)::E where {E <: ExactGaussian}
    ua = as_tier(E, unpack_scalar(sa))
    ub = as_tier(E, unpack_scalar(sb))
    return pack_scalar(E, normalize_scalar(scalar_add(ua, ub)))
end

@inline function register_csr_var!(
        vars::Vector{RawExpression}, var_index::Dict{RawExpression, UInt32}, atom::RawExpression,
    )::UInt32
    id = get(var_index, atom, UInt32(0))
    iszero(id) || return id
    push!(vars, atom)
    nid = UInt32(length(vars))
    var_index[atom] = nid
    return nid
end

mutable struct CSRBuilder{E <: ExactGaussian}
    vars::Vector{RawExpression}
    var_index::Dict{RawExpression, UInt32}
    keys::Vector{CsrMonomialKey}
    scalars::Vector{E}
    key_index::Dict{CsrMonomialKey, Int}
end

function CSRBuilder{E}(hint::Int = 0) where {E <: ExactGaussian}
    keys = CsrMonomialKey[]
    scalars = E[]
    kidx = Dict{CsrMonomialKey, Int}()
    if hint > 0
        sizehint!(keys, hint)
        sizehint!(scalars, hint)
        sizehint!(kidx, hint)
    end
    return CSRBuilder{E}(RawExpression[], Dict{RawExpression, UInt32}(), keys, scalars, kidx)
end

@inline csr_builder_var_id!(b::CSRBuilder, atom::RawExpression)::UInt32 =
    register_csr_var!(b.vars, b.var_index, atom)

@inline function push_csr_acc!(
        acc::Dict{CsrMonomialKey, Int},
        keys_vec::Vector{CsrMonomialKey},
        vals_vec::Vector{E},
        key::CsrMonomialKey,
        slot::E,
    ) where {E <: ExactGaussian}
    pos = get(acc, key, 0)
    if iszero(pos)
        push!(keys_vec, key)
        push!(vals_vec, slot)
        acc[key] = length(keys_vec)
    else
        vals_vec[pos] = slot_add_raw(E, vals_vec[pos], slot)
    end
    return nothing
end

function csr_builder_push_key!(
        b::CSRBuilder{E}, slot::E, key::CsrMonomialKey,
    )::CSRBuilder{E} where {E <: ExactGaussian}
    slot_iszero(slot) && return b
    push_csr_acc!(b.key_index, b.keys, b.scalars, key, slot)
    return b
end

function csr_builder_push_raw!(
        b::CSRBuilder{E},
        scalar::Union{ComplexF64, E},
        syms::Vector{RawExpression},
        exps::Vector{Rational{Int}},
    )::CSRBuilder{E} where {E <: ExactGaussian}
    sc, csyms, cexps = canonicalize_term_factors!(E, scalar, syms, exps)
    iszero(sc) && return b
    k = length(csyms)
    if k == 0
        return csr_builder_push_key!(b, pack_scalar(E, sc), EMPTY_CSR_KEY)
    end
    ids = Vector{UInt32}(undef, k)
    @inbounds for j in 1:k
        ids[j] = csr_builder_var_id!(b, csyms[j])
    end
    return csr_builder_push_key!(b, pack_scalar(E, sc), CsrMonomialKey(ids, cexps))
end

function csr_for_mapped_terms(
        push_fn::F,
        vars::Vector{RawExpression},
        var_index::Dict{RawExpression, UInt32},
        p::Poly,
        scalars::Vector{S},
    ) where {F, S <: ExactGaussian}
    nv = length(p.vars)
    var_map = Vector{UInt32}(undef, nv)
    @inbounds for v in 1:nv
        var_map[v] = register_csr_var!(vars, var_index, p.vars[v])
    end
    @inbounds for i in eachindex(scalars)
        slot = scalars[i]
        slot_iszero(slot) && continue
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        len = hi - lo + 1
        key = if len == 0
            EMPTY_CSR_KEY
        else
            ids = Vector{UInt32}(undef, len)
            exps = Vector{Rational{Int}}(undef, len)
            for j in 1:len
                idx = lo + j - 1
                ids[j] = var_map[p.var_ids[idx]]
                exps[j] = p.exps[idx]
            end
            CsrMonomialKey(ids, exps)
        end
        push_fn(key, slot)
    end
    return nothing
end

function csr_builder_add_poly_typed!(
        b::CSRBuilder{E}, p::Poly, scalars::Vector{S},
    )::CSRBuilder{E} where {E <: ExactGaussian, S <: ExactGaussian}
    csr_for_mapped_terms(b.vars, b.var_index, p, scalars) do key, slot
        csr_builder_push_key!(b, rebind_slot(E, slot), key)
    end
    return b
end

@inline csr_builder_add_poly!(b::CSRBuilder{E}, p::Poly) where {E <: ExactGaussian} =
    csr_builder_add_poly_typed!(b, p, p.scalars)

function csr_pack_ordered_poly(
        vars::Vector{RawExpression},
        flags::Vector{UInt8},
        keys::Vector{CsrMonomialKey},
        vals::Vector{E},
        rev::Bool,
    )::Poly where {E <: ExactGaussian}
    nr = length(vals)
    total_nnz = 0
    @inbounds for i in 1:nr
        total_nnz += length(keys[i].syms)
    end
    out_s = Vector{E}(undef, nr)
    out_off = Vector{Int32}(undef, nr + 1)
    out_ids = total_nnz == 0 ? EMPTY_VAR_IDS : Vector{UInt32}(undef, total_nnz)
    out_exps = total_nnz == 0 ? EMPTY_EXPS : Vector{Rational{Int}}(undef, total_nnz)
    pos = 1
    @inbounds for k in 1:nr
        src = rev ? (nr - k + 1) : k
        out_s[k] = vals[src]
        out_off[k] = Int32(pos)
        kv = keys[src]
        for m in eachindex(kv.syms)
            out_ids[pos] = kv.syms[m]
            out_exps[pos] = kv.exps[m]
            pos += 1
        end
    end
    @inbounds out_off[nr + 1] = Int32(pos)
    return trim_unused_vars(vars, flags, out_s, out_off, out_ids, out_exps)
end

function csr_pack_active_poly(
        final_vars::Vector{RawExpression},
        final_flags::Vector{UInt8},
        keys::Vector{CsrMonomialKey},
        scalars::Vector{E},
        active::Vector{Int},
        total_nnz::Int,
        vmap::M,
    )::Poly where {E <: ExactGaussian, M}
    lt_idx = (i, j) -> csr_term_less(
        keys[i].syms, keys[i].exps, 1, length(keys[i].syms), vmap,
        keys[j].syms, keys[j].exps, 1, length(keys[j].syms), vmap,
    )
    small_sort!(active, lt_idx)
    na = length(active)
    out_s = Vector{E}(undef, na)
    out_off = Vector{Int32}(undef, na + 1)
    out_ids = total_nnz == 0 ? EMPTY_VAR_IDS : Vector{UInt32}(undef, total_nnz)
    out_exps = total_nnz == 0 ? EMPTY_EXPS : Vector{Rational{Int}}(undef, total_nnz)
    pos = 1
    @inbounds for (k, idx) in enumerate(active)
        out_s[k] = scalars[idx]
        out_off[k] = Int32(pos)
        kv = keys[idx]
        for m in eachindex(kv.syms)
            out_ids[pos] = vmap[kv.syms[m]]
            out_exps[pos] = kv.exps[m]
            pos += 1
        end
    end
    @inbounds out_off[na + 1] = Int32(pos)
    return Poly(final_vars, final_flags, out_s, out_off, out_ids, out_exps)
end

function csr_finalize_sorted!(
        vars::Vector{RawExpression},
        flags::Vector{UInt8},
        keys::Vector{CsrMonomialKey},
        scalars::Vector{E},
    )::ExactScalar where {E <: ExactGaussian}
    active = Int[]
    sizehint!(active, length(scalars))
    total_nnz = 0
    @inbounds for i in eachindex(scalars)
        slot_iszero(scalars[i]) && continue
        push!(active, i)
        total_nnz += length(keys[i].syms)
    end
    isempty(active) && return CNUM_ZERO
    poly = csr_pack_active_poly(vars, flags, keys, scalars, active, total_nnz, ID_MAP)
    return from_csr_poly(trim_unused_vars(poly.vars, poly.var_flags, poly.scalars, poly.offsets, poly.var_ids, poly.exps))
end

function csr_finalize_entries!(
        vars::Vector{RawExpression},
        keys::Vector{CsrMonomialKey},
        scalars::Vector{E},
    )::ExactScalar where {E <: ExactGaussian}
    active = Int[]
    sizehint!(active, length(scalars))
    @inbounds for i in eachindex(scalars)
        slot_iszero(scalars[i]) && continue
        push!(active, i)
    end
    isempty(active) && return CNUM_ZERO
    if length(active) == 1
        idx = @inbounds active[1]
        kv = @inbounds keys[idx]
        k = length(kv.syms)
        k == 0 && return scalar_coeff(unpack_scalar(@inbounds scalars[idx]))
        out_vars = RawExpression[vars[kv.syms[j]] for j in 1:k]
        out_ids = UInt32[UInt32(j) for j in 1:k]
        return from_csr_poly(
            Poly(out_vars, build_var_flags(out_vars), E[@inbounds scalars[idx]], Int32[Int32(1), Int32(k + 1)], out_ids, copy(kv.exps)),
        )
    end
    nv = length(vars)
    used = falses(nv)
    total_nnz = 0
    @inbounds for idx in active
        kv = keys[idx]
        total_nnz += length(kv.syms)
        for vid in kv.syms
            used[vid] = true
        end
    end
    used_ids = UInt32[]
    sizehint!(used_ids, nv)
    @inbounds for v in 1:nv
        used[v] && push!(used_ids, UInt32(v))
    end
    already_canonical = length(used_ids) == nv
    if already_canonical
        @inbounds for i in 2:nv
            atom_less(vars[i - 1], vars[i]) || (already_canonical = false; break)
        end
    end
    if already_canonical
        final_vars = nv == 0 ? EMPTY_VARS : copy(vars)
        final_flags = isempty(final_vars) ? EMPTY_FLAGS : build_var_flags(final_vars)
        return from_csr_poly(csr_pack_active_poly(final_vars, final_flags, keys, scalars, active, total_nnz, ID_MAP))
    end
    small_sort!(used_ids, (a, b) -> atom_less(vars[a], vars[b]))
    final_vars = isempty(used_ids) ? EMPTY_VARS : Vector{RawExpression}(undef, length(used_ids))
    remap = zeros(UInt32, nv)
    @inbounds for new_id in eachindex(used_ids)
        old_id = used_ids[new_id]
        final_vars[new_id] = vars[old_id]
        remap[old_id] = UInt32(new_id)
    end
    final_flags = isempty(final_vars) ? EMPTY_FLAGS : build_var_flags(final_vars)
    return from_csr_poly(csr_pack_active_poly(final_vars, final_flags, keys, scalars, active, total_nnz, remap))
end

@inline csr_builder_finish!(b::CSRBuilder{E}) where {E <: ExactGaussian} =
    csr_finalize_entries!(b.vars, b.keys, b.scalars)

@inline function csr_tiered_polys(
        f::F, polys::Vector{Poly}, constant::CoeffScalar,
    )::ExactScalar where {F}
    if any(is_big, polys) || constant isa BigExactComplex
        return f(BigExactComplex, polys, as_tier(BigExactComplex, constant))
    end
    try
        return f(ExactComplex, polys, constant)
    catch err
        err isa OverflowError || rethrow()
        return f(BigExactComplex, polys, as_tier(BigExactComplex, constant))
    end
end

@inline function find_var_id(vars::Vector{RawExpression}, atom::RawExpression)::UInt32
    lo = 1
    hi = length(vars)
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        v = vars[mid]
        (v === atom || isequal(v, atom)) && return UInt32(mid)
        if atom_less(v, atom)
            lo = mid + 1
        else
            hi = mid - 1
        end
    end
    return UInt32(0)
end

@inline find_var_id(p::Poly, atom::RawExpression)::UInt32 = find_var_id(p.vars, atom)

csr_scalars_in_tier(::Type{E}, scalars::Vector{E}) where {E <: ExactGaussian} = scalars
csr_scalars_in_tier(::Type{E}, scalars::Vector{<:ExactGaussian}) where {E <: ExactGaussian} =
    E[as_tier(E, s) for s in scalars]

function downcast_poly(p::Poly)::Poly
    s = p.scalars
    s isa Vector{BigExactComplex} || return p
    n = length(s)
    @inbounds for x in s
        if !holds_float(x) && !fits_small(x)
            return p
        end
    end
    small = Vector{ExactComplex}(undef, n)
    @inbounds for i in 1:n
        small[i] = rebind_slot(ExactComplex, s[i])
    end
    return Poly(p.vars, p.var_flags, small, p.offsets, p.var_ids, p.exps)
end

function from_csr_poly(p::Poly)::ExactScalar
    n = length(p.scalars)
    n == 0 && return CNUM_ZERO
    if n == 1 && p.offsets[1] == p.offsets[2]
        return scalar_coeff(unpack_scalar(p.scalars[1]))
    end
    return poly_coeff(downcast_poly(p))
end

function trim_unused_vars(
        vars::Vector{RawExpression},
        var_flags::Vector{UInt8},
        scalars::Vector{E},
        offsets::Vector{Int32},
        var_ids::Vector{UInt32},
        exps::Vector{Rational{Int}},
    )::Poly where {E <: ExactGaussian}
    nv = length(vars)
    nv == 0 && return Poly(EMPTY_VARS, EMPTY_FLAGS, scalars, offsets, var_ids, exps)
    used = falses(nv)
    @inbounds for vid in var_ids
        used[vid] = true
    end
    all(used) && return Poly(vars, var_flags, scalars, offsets, var_ids, exps)
    new_vars = RawExpression[]
    new_flags = UInt8[]
    remap = zeros(UInt32, nv)
    @inbounds for i in 1:nv
        if used[i]
            push!(new_vars, vars[i])
            push!(new_flags, var_flags[i])
            remap[i] = UInt32(length(new_vars))
        end
    end
    new_ids = Vector{UInt32}(undef, length(var_ids))
    @inbounds for i in eachindex(var_ids)
        new_ids[i] = remap[var_ids[i]]
    end
    return Poly(new_vars, new_flags, scalars, offsets, new_ids, exps)
end

#########################
#  CSR Equality, Hashing, and Ordering
#########################

function scalars_isequal(a::Vector{A}, b::Vector{B})::Bool where {A <: ExactGaussian, B <: ExactGaussian}
    length(a) == length(b) || return false
    @inbounds for i in eachindex(a)
        isequal(unpack_scalar(a[i]), unpack_scalar(b[i])) || return false
    end
    return true
end

function Base.isequal(a::Poly, b::Poly)::Bool
    length(a.scalars) == length(b.scalars) || return false
    length(a.vars) == length(b.vars) || return false
    a.offsets == b.offsets || return false
    a.var_ids == b.var_ids || return false
    a.exps == b.exps || return false
    @inbounds for i in eachindex(a.vars)
        (a.vars[i] === b.vars[i] || isequal(a.vars[i], b.vars[i])) || return false
    end
    return scalars_isequal(a.scalars, b.scalars)
end
Base.:(==)(a::Poly, b::Poly) = isequal(a, b)

function hash_csr(
        vars::Vector{RawExpression},
        scalars::Vector{E},
        offsets::Vector{Int32},
        var_ids::Vector{UInt32},
        exps::Vector{Rational{Int}},
        h::UInt,
    )::UInt where {E <: ExactGaussian}
    @inbounds for i in eachindex(scalars)
        h = hash(unpack_scalar(scalars[i]), h)
        lo = Int(offsets[i])
        hi = Int(offsets[i + 1]) - 1
        for k in lo:hi
            h = hash(exps[k], hash(vars[var_ids[k]], h))
        end
    end
    return h
end

Base.hash(p::Poly, h::UInt) = hash(:Poly, hash_csr(p.vars, p.scalars, p.offsets, p.var_ids, p.exps, h))

struct IdentityMap end
@inline Base.getindex(::IdentityMap, i::UInt32) = i
const ID_MAP = IdentityMap()

@inline function csr_term_degree(exps::Vector{Rational{Int}}, lo::Int, hi::Int)::Rational{Int}
    d = 0 // 1
    @inbounds for k in lo:hi
        d += exps[k]
    end
    return d
end

function csr_term_less(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int, map_a::MA,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int, map_b::MB,
    )::Bool where {MA, MB}
    da = csr_term_degree(exps_a, loa, hia)
    db = csr_term_degree(exps_b, lob, hib)
    da != db && return da < db
    ia, ib = hia, hib
    @inbounds while ia >= loa || ib >= lob
        if ib < lob
            return exps_a[ia] > 0
        elseif ia < loa
            return exps_b[ib] < 0
        else
            va = map_a[ids_a[ia]]
            vb = map_b[ids_b[ib]]
            if va == vb
                exps_a[ia] != exps_b[ib] && return exps_a[ia] > exps_b[ib]
                ia -= 1
                ib -= 1
            elseif vb < va
                return exps_a[ia] > 0
            else
                return exps_b[ib] < 0
            end
        end
    end
    return false
end

function csr_same_factors(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int, map_a::MA,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int, map_b::MB,
    )::Bool where {MA, MB}
    (hia - loa) == (hib - lob) || return false
    @inbounds for off in 0:(hia - loa)
        map_a[ids_a[loa + off]] == map_b[ids_b[lob + off]] || return false
        exps_a[loa + off] == exps_b[lob + off] || return false
    end
    return true
end

function unify_vars(
        va::Vector{RawExpression}, fa::Vector{UInt8},
        vb::Vector{RawExpression}, fb::Vector{UInt8},
    )::Tuple{Vector{RawExpression}, Vector{UInt8}, Vector{UInt32}, Vector{UInt32}}
    na, nb = length(va), length(vb)
    vars = RawExpression[]
    flags = UInt8[]
    sizehint!(vars, na + nb)
    sizehint!(flags, na + nb)
    map_a = Vector{UInt32}(undef, na)
    map_b = Vector{UInt32}(undef, nb)
    ia, ib = 1, 1
    @inbounds while ia <= na || ib <= nb
        if ib > nb || (ia <= na && atom_less(va[ia], vb[ib]))
            push!(vars, va[ia])
            push!(flags, fa[ia])
            map_a[ia] = UInt32(length(vars))
            ia += 1
        elseif ia > na || atom_less(vb[ib], va[ia])
            push!(vars, vb[ib])
            push!(flags, fb[ib])
            map_b[ib] = UInt32(length(vars))
            ib += 1
        else
            push!(vars, va[ia])
            push!(flags, fa[ia])
            id = UInt32(length(vars))
            map_a[ia] = id
            map_b[ib] = id
            ia += 1
            ib += 1
        end
    end
    return (vars, flags, map_a, map_b)
end

function poly_isless(a::Poly, b::Poly)::Bool
    if vars_identical(a.vars, b.vars)
        return csr_poly_isless_mapped(a, a.scalars, b, b.scalars, ID_MAP, ID_MAP)
    end
    _, _, map_a, map_b = unify_vars(a.vars, a.var_flags, b.vars, b.var_flags)
    return csr_poly_isless_mapped(a, a.scalars, b, b.scalars, map_a, map_b)
end

function csr_poly_isless_mapped(
        a::Poly, sa::Vector{A}, b::Poly, sb::Vector{B}, map_a::MA, map_b::MB,
    )::Bool where {A <: ExactGaussian, B <: ExactGaussian, MA, MB}
    na, nb = length(sa), length(sb)
    n = min(na, nb)
    @inbounds for i in 1:n
        loa, hia = Int(a.offsets[i]), Int(a.offsets[i + 1]) - 1
        lob, hib = Int(b.offsets[i]), Int(b.offsets[i + 1]) - 1
        if !csr_same_factors(a.var_ids, a.exps, loa, hia, map_a, b.var_ids, b.exps, lob, hib, map_b)
            return csr_term_less(a.var_ids, a.exps, loa, hia, map_a, b.var_ids, b.exps, lob, hib, map_b)
        end
        ua, ub = unpack_scalar(sa[i]), unpack_scalar(sb[i])
        isequal(ua, ub) || return scalar_isless(ua, ub)
    end
    return na < nb
end

#########################
#  O(V) Variable-Table Queries & Fast CSR Predicates
#########################

csr_has_float(p::Poly)::Bool = any(holds_float, p.scalars)
csr_isfinite(p::Poly)::Bool = all(s -> isfinite(unpack_scalar(s)), p.scalars)
csr_has_flag(p::Poly, mask::UInt8)::Bool = any(f -> !iszero(f & mask), p.var_flags)

@inline csr_has_complex_atom(p::Poly)::Bool = csr_has_flag(p, VAR_COMPLEX)
@inline csr_has_trig_factor(p::Poly)::Bool = csr_has_flag(p, VAR_TRIG)
@inline csr_has_phase_or_radical(p::Poly)::Bool = csr_has_flag(p, VAR_PHASE | VAR_RADICAL)

function csr_scalars_are_real(scalars::Vector{E})::Bool where {E <: ExactGaussian}
    @inbounds for s in scalars
        ok = holds_float(s) ? iszero(imag(unpack_scalar(s)::ComplexF64)) : iszero(s.im)
        ok || return false
    end
    return true
end

function poly_is_real(p::Poly)::Bool
    all(f -> !iszero(f & VAR_REAL), p.var_flags) || return false
    csr_scalars_are_real(p.scalars) || return false
    return !csr_has_nonradical_fractional_exp(p)
end

function csr_has_nonradical_fractional_exp(p::Poly)::Bool
    @inbounds for k in eachindex(p.exps)
        isone(denominator(p.exps[k])) && continue
        iszero(p.var_flags[p.var_ids[k]] & VAR_RADICAL) && return true
    end
    return false
end

function csr_is_ufd_poly(p::Poly)::Bool
    isempty(p.scalars) && return false
    csr_has_phase_or_radical(p) && return false
    csr_has_float(p) && return false
    @inbounds for e in p.exps
        (isone(denominator(e)) && numerator(e) >= 0) || return false
    end
    return true
end

poly_depends_on(p::Poly, variable)::Bool = any(v -> raw_depends_on(v, variable), p.vars)

function csr_scalars_all_negative_real(scalars::Vector{E})::Bool where {E <: ExactGaussian}
    @inbounds for s in scalars
        if holds_float(s)
            z = unpack_scalar(s)::ComplexF64
            (iszero(imag(z)) && real(z) < 0) || return false
        else
            (iszero(s.im) && s.re < 0) || return false
        end
    end
    return true
end

csr_all_negative_real(p::Poly)::Bool = csr_scalars_all_negative_real(p.scalars)

#########################
#  Zero-Unpack CSR Arithmetic Kernels (Negate, Scale, Add, Mul)
#########################

@inline function map_csr_scalars(f::F, s::Vector{E})::Vector{E} where {F, E <: ExactGaussian}
    out = Vector{E}(undef, length(s))
    @inbounds for i in eachindex(s)
        out[i] = pack_scalar(E, normalize_scalar(f(unpack_scalar(s[i]))))
    end
    return out
end

function csr_poly_neg(p::Poly)::Poly
    return Poly(p.vars, p.var_flags, map_csr_scalars(-, p.scalars), p.offsets, p.var_ids, p.exps)
end

@inline function csr_tiered(f::F, p::Poly)::ExactScalar where {F}
    s = p.scalars
    if s isa Vector{ExactComplex}
        try
            return f(ExactComplex, p, s)
        catch err
            err isa OverflowError || rethrow()
            return f(BigExactComplex, p, s)
        end
    end
    return f(BigExactComplex, p, s)
end

@inline function csr_tiered(f::F, p::Poly, z::CoeffScalar)::ExactScalar where {F}
    s = p.scalars
    if s isa Vector{ExactComplex} && !(z isa BigExactComplex)
        try
            return f(ExactComplex, p, s, z)
        catch err
            err isa OverflowError || rethrow()
            return f(BigExactComplex, p, s, as_tier(BigExactComplex, z))
        end
    end
    return f(BigExactComplex, p, s, as_tier(BigExactComplex, z))
end

@inline function csr_tiered(f::F, a::Poly, b::Poly, args::Vararg{Any, N})::ExactScalar where {F, N}
    sa, sb = a.scalars, b.scalars
    if sa isa Vector{ExactComplex} && sb isa Vector{ExactComplex}
        try
            return f(ExactComplex, a, sa, b, sb, args...)
        catch err
            err isa OverflowError || rethrow()
            return f(BigExactComplex, a, sa, b, sb, args...)
        end
    end
    return f(BigExactComplex, a, sa, b, sb, args...)
end

function csr_scale_scalars(::Type{E}, src::Vector{S}, z::Union{ComplexF64, E})::Tuple{Bool, Vector{E}} where {E <: ExactGaussian, S <: ExactGaussian}
    n = length(src)
    out = Vector{E}(undef, n)
    any_zero = false
    @inbounds for i in 1:n
        v = normalize_scalar(scalar_mul(as_tier(E, unpack_scalar(src[i])), z))
        if iszero(v)
            any_zero = true
            out[i] = zero(E)
        else
            out[i] = pack_scalar(E, v)
        end
    end
    return (any_zero, out)
end

@inline function push_csr_term!(
        out_s::Vector{E}, out_off::Vector{Int32}, out_ids::Vector{UInt32},
        out_exps::Vector{Rational{Int}}, scalar::E,
        src_ids::Vector{UInt32}, src_exps::Vector{Rational{Int}},
        lo::Int, hi::Int, map::M,
    ) where {E <: ExactGaussian, M}
    push!(out_s, scalar)
    @inbounds for k in lo:hi
        push!(out_ids, map[src_ids[k]])
        push!(out_exps, src_exps[k])
    end
    push!(out_off, Int32(length(out_ids) + 1))
    return nothing
end

function csr_filter_terms(
        keep::F, p::Poly, scalars::Vector{E}, hint::Int = 0,
    )::ExactScalar where {F, E <: ExactGaussian}
    kept_scalars = E[]
    kept_offsets = Int32[Int32(1)]
    kept_ids = UInt32[]
    kept_exps = Rational{Int}[]
    if hint > 0
        sizehint!(kept_scalars, hint)
        sizehint!(kept_offsets, hint + 1)
    end
    @inbounds for i in eachindex(scalars)
        keep(i) || continue
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        push_csr_term!(
            kept_scalars, kept_offsets, kept_ids, kept_exps,
            scalars[i], p.var_ids, p.exps, lo, hi, ID_MAP,
        )
    end
    isempty(kept_scalars) && return CNUM_ZERO
    return from_csr_poly(trim_unused_vars(p.vars, p.var_flags, kept_scalars, kept_offsets, kept_ids, kept_exps))
end

csr_filter_nonzero(p::Poly, scalars::Vector{E}) where {E <: ExactGaussian} =
    csr_filter_terms(i -> !slot_iszero(@inbounds scalars[i]), p, scalars)

function csr_scale_in_tier(
        ::Type{E}, p::Poly, src::Vector{S}, z::Union{ComplexF64, E},
    )::ExactScalar where {E <: ExactGaussian, S <: ExactGaussian}
    iszero(z) && return CNUM_ZERO
    any_zero, scaled = csr_scale_scalars(E, src, z)
    any_zero && return csr_filter_nonzero(p, scaled)
    return from_csr_poly(Poly(p.vars, p.var_flags, scaled, p.offsets, p.var_ids, p.exps))
end

@noinline function csr_poly_scale(p::Poly, z::CoeffScalar)::ExactScalar
    iszero(z) && return CNUM_ZERO
    z isa ExactComplex && isone(z) && return poly_coeff(p)
    return csr_tiered(csr_scale_in_tier, p, z)
end

@inline function slot_add(::Type{E}, sa::ExactGaussian, sb::ExactGaussian)::Tuple{Bool, E} where {E <: ExactGaussian}
    ua = as_tier(E, unpack_scalar(sa))
    ub = as_tier(E, unpack_scalar(sb))
    v = normalize_scalar(scalar_add(ua, ub))
    iszero(v) && return (true, zero(E))
    return (false, pack_scalar(E, v))
end

function csr_merge_sorted_terms(
        ::Type{E},
        sa::Vector{A}, off_a::Vector{Int32}, ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, map_a::MA,
        sb::Vector{B}, off_b::Vector{Int32}, ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, map_b::MB,
    )::Tuple{Vector{E}, Vector{Int32}, Vector{UInt32}, Vector{Rational{Int}}, Bool} where {
        E <: ExactGaussian, A <: ExactGaussian, B <: ExactGaussian, MA, MB,
    }
    na, nb = length(sa), length(sb)
    out_s = E[]
    out_off = Int32[Int32(1)]
    out_ids = UInt32[]
    out_exps = Rational{Int}[]
    sizehint!(out_s, na + nb)
    sizehint!(out_off, na + nb + 1)
    sizehint!(out_ids, length(ids_a) + length(ids_b))
    sizehint!(out_exps, length(exps_a) + length(exps_b))
    ia, ib = 1, 1
    cancelled = false
    @inbounds while ia <= na || ib <= nb
        if ib > nb
            loa, hia = Int(off_a[ia]), Int(off_a[ia + 1]) - 1
            push_csr_term!(out_s, out_off, out_ids, out_exps, rebind_slot(E, sa[ia]), ids_a, exps_a, loa, hia, map_a)
            ia += 1
        elseif ia > na
            lob, hib = Int(off_b[ib]), Int(off_b[ib + 1]) - 1
            push_csr_term!(out_s, out_off, out_ids, out_exps, rebind_slot(E, sb[ib]), ids_b, exps_b, lob, hib, map_b)
            ib += 1
        else
            loa, hia = Int(off_a[ia]), Int(off_a[ia + 1]) - 1
            lob, hib = Int(off_b[ib]), Int(off_b[ib + 1]) - 1
            if csr_same_factors(ids_a, exps_a, loa, hia, map_a, ids_b, exps_b, lob, hib, map_b)
                is_z, summed = slot_add(E, sa[ia], sb[ib])
                if is_z
                    cancelled = true
                else
                    push_csr_term!(out_s, out_off, out_ids, out_exps, summed, ids_a, exps_a, loa, hia, map_a)
                end
                ia += 1
                ib += 1
            elseif csr_term_less(ids_a, exps_a, loa, hia, map_a, ids_b, exps_b, lob, hib, map_b)
                push_csr_term!(out_s, out_off, out_ids, out_exps, rebind_slot(E, sa[ia]), ids_a, exps_a, loa, hia, map_a)
                ia += 1
            else
                push_csr_term!(out_s, out_off, out_ids, out_exps, rebind_slot(E, sb[ib]), ids_b, exps_b, lob, hib, map_b)
                ib += 1
            end
        end
    end
    return (out_s, out_off, out_ids, out_exps, cancelled)
end

function csr_add_in_tier(
        ::Type{E},
        a::Poly,
        sa::Vector{A},
        b::Poly,
        sb::Vector{B},
        vars::Vector{RawExpression},
        flags::Vector{UInt8},
        map_a::MA,
        map_b::MB,
    )::ExactScalar where {E <: ExactGaussian, A <: ExactGaussian, B <: ExactGaussian, MA, MB}
    out_s, out_off, out_ids, out_exps, cancelled = csr_merge_sorted_terms(
        E, sa, a.offsets, a.var_ids, a.exps, map_a, sb, b.offsets, b.var_ids, b.exps, map_b,
    )
    isempty(out_s) && return CNUM_ZERO
    poly = cancelled ? trim_unused_vars(vars, flags, out_s, out_off, out_ids, out_exps) :
        Poly(vars, flags, out_s, out_off, out_ids, out_exps)
    return from_csr_poly(poly)
end

@inline function vars_identical(a::Vector{RawExpression}, b::Vector{RawExpression})::Bool
    a === b && return true
    length(a) == length(b) || return false
    @inbounds for i in eachindex(a)
        (a[i] === b[i] || isequal(a[i], b[i])) || return false
    end
    return true
end

@noinline function csr_poly_add(a::Poly, b::Poly)::ExactScalar
    if vars_identical(a.vars, b.vars)
        return csr_tiered(csr_add_in_tier, a, b, a.vars, a.var_flags, ID_MAP, ID_MAP)
    end
    vars, flags, map_a, map_b = unify_vars(a.vars, a.var_flags, b.vars, b.var_flags)
    return csr_tiered(csr_add_in_tier, a, b, vars, flags, map_a, map_b)
end

@inline function csr_const_less_than_term(p::Poly, i::Int)::Bool
    lo = Int(p.offsets[i])
    hi = Int(p.offsets[i + 1]) - 1
    d = csr_term_degree(p.exps, lo, hi)
    d != 0 && return 0 < d
    lo > hi && return false
    return @inbounds p.exps[hi] < 0
end

function csr_add_native_in_tier(
        ::Type{E}, p::Poly, src::Vector{S}, z::Union{ComplexF64, E},
    )::ExactScalar where {E <: ExactGaussian, S <: ExactGaussian}
    n = length(src)
    z_slot = pack_scalar(E, normalize_scalar(z))
    ins = n + 1
    @inbounds for i in 1:n
        if p.offsets[i] == p.offsets[i + 1]
            is_z, s = slot_add(E, src[i], z_slot)
            if is_z
                n == 1 && return CNUM_ZERO
                out_s = Vector{E}(undef, n - 1)
                out_off = Vector{Int32}(undef, n)
                for j in 1:(i - 1)
                    out_s[j] = rebind_slot(E, src[j])
                    out_off[j] = p.offsets[j]
                end
                for j in (i + 1):n
                    out_s[j - 1] = rebind_slot(E, src[j])
                    out_off[j - 1] = p.offsets[j]
                end
                out_off[n] = p.offsets[n + 1]
                return from_csr_poly(Poly(p.vars, p.var_flags, out_s, out_off, p.var_ids, p.exps))
            end
            out_s = Vector{E}(undef, n)
            for j in 1:n
                out_s[j] = j == i ? s : rebind_slot(E, src[j])
            end
            return from_csr_poly(Poly(p.vars, p.var_flags, out_s, p.offsets, p.var_ids, p.exps))
        elseif csr_const_less_than_term(p, i)
            ins = i
            break
        end
    end
    out_s = Vector{E}(undef, n + 1)
    out_off = Vector{Int32}(undef, n + 2)
    @inbounds for j in 1:(ins - 1)
        out_s[j] = rebind_slot(E, src[j])
        out_off[j] = p.offsets[j]
    end
    @inbounds out_s[ins] = z_slot
    @inbounds out_off[ins] = p.offsets[ins]
    @inbounds for j in ins:n
        out_s[j + 1] = rebind_slot(E, src[j])
        out_off[j + 1] = p.offsets[j]
    end
    @inbounds out_off[n + 2] = p.offsets[n + 1]
    return from_csr_poly(Poly(p.vars, p.var_flags, out_s, out_off, p.var_ids, p.exps))
end

@noinline function csr_add_native(p::Poly, z::NativeScalar)::ExactScalar
    iszero(z) && return poly_coeff(p)
    return csr_tiered(csr_add_native_in_tier, p, z)
end

function csr_inv_monomial_in_tier(
        ::Type{E}, p::Poly, src::Vector{S},
    )::ExactScalar where {E <: ExactGaussian, S <: ExactGaussian}
    inv_s = normalize_scalar(inv(as_tier(E, unpack_scalar(src[1]))))
    iszero(inv_s) && return CNUM_ZERO
    isempty(p.exps) && return scalar_coeff(inv_s)
    nexps = Rational{Int}[-e for e in p.exps]
    if csr_has_flag(p, VAR_RADICAL)
        lo = Int(@inbounds p.offsets[1])
        hi = Int(@inbounds p.offsets[2]) - 1
        len = hi - lo + 1
        syms = Vector{RawExpression}(undef, len)
        @inbounds for j in 1:len
            syms[j] = p.vars[p.var_ids[lo + j - 1]]
        end
        return from_csr_poly(csr_single_term(E, inv_s, syms, nexps))
    end
    return from_csr_poly(Poly(p.vars, p.var_flags, E[pack_scalar(E, inv_s)], p.offsets, p.var_ids, nexps))
end

function csr_inv_monomial(p::Poly)::ExactScalar
    return csr_tiered(csr_inv_monomial_in_tier, p)
end

function csr_conj_in_tier(
        ::Type{E}, p::Poly, scalars::Vector{S},
    )::ExactScalar where {E <: ExactGaussian, S <: ExactGaussian}
    n = length(scalars)
    b = CSRBuilder{E}(n)
    @inbounds for i in 1:n
        sc = conj(as_tier(E, unpack_scalar(scalars[i])))
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        len = hi - lo + 1
        if len == 0
            csr_builder_push_key!(b, pack_scalar(E, normalize_scalar(sc)), EMPTY_CSR_KEY)
        else
            nsyms = Vector{RawExpression}(undef, len)
            nexps = Vector{Rational{Int}}(undef, len)
            for j in 1:len
                k = lo + j - 1
                vid = p.var_ids[k]
                s = p.vars[vid]
                e = p.exps[k]
                if !iszero(p.var_flags[vid] & VAR_PHASE)
                    nsyms[j] = s
                    nexps[j] = -e
                else
                    nsyms[j] = conj_leaf(s)
                    nexps[j] = e
                end
            end
            csr_builder_push_raw!(b, sc, nsyms, nexps)
        end
    end
    return csr_builder_finish!(b)
end

function csr_conj_poly(p::Poly)::ExactScalar
    if all(f -> !iszero(f & VAR_REAL), p.var_flags)
        return poly_coeff(Poly(p.vars, p.var_flags, map_csr_scalars(conj, p.scalars), p.offsets, p.var_ids, p.exps))
    end
    return csr_tiered(csr_conj_in_tier, p)
end

@inline csr_key_less(a::CsrMonomialKey, b::CsrMonomialKey)::Bool =
    csr_term_less(a.syms, a.exps, 1, length(a.syms), ID_MAP, b.syms, b.exps, 1, length(b.syms), ID_MAP)

function concat_csr_factors(
        a::Poly, loa::Int, hia::Int, b::Poly, lob::Int, hib::Int,
    )::Tuple{Vector{RawExpression}, Vector{Rational{Int}}}
    nfac = (hia - loa + 1) + (hib - lob + 1)
    syms = Vector{RawExpression}(undef, nfac)
    exps = Vector{Rational{Int}}(undef, nfac)
    pos = 1
    @inbounds for k in loa:hia
        syms[pos] = a.vars[a.var_ids[k]]
        exps[pos] = a.exps[k]
        pos += 1
    end
    @inbounds for k in lob:hib
        syms[pos] = b.vars[b.var_ids[k]]
        exps[pos] = b.exps[k]
        pos += 1
    end
    return (syms, exps)
end

function csr_append_merged_factors!(
        ids::Vector{UInt32}, exps::Vector{Rational{Int}},
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int, map_a::MA,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int, map_b::MB,
    ) where {MA, MB}
    ia, ib = loa, lob
    @inbounds while ia <= hia && ib <= hib
        va = map_a[ids_a[ia]]
        vb = map_b[ids_b[ib]]
        if va < vb
            push!(ids, va)
            push!(exps, exps_a[ia])
            ia += 1
        elseif vb < va
            push!(ids, vb)
            push!(exps, exps_b[ib])
            ib += 1
        else
            e = exps_a[ia] + exps_b[ib]
            if !iszero(e)
                push!(ids, va)
                push!(exps, e)
            end
            ia += 1
            ib += 1
        end
    end
    @inbounds while ia <= hia
        push!(ids, map_a[ids_a[ia]])
        push!(exps, exps_a[ia])
        ia += 1
    end
    @inbounds while ib <= hib
        push!(ids, map_b[ids_b[ib]])
        push!(exps, exps_b[ib])
        ib += 1
    end
    return nothing
end

function csr_merge_mapped_factors(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int, map_a::MA,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int, map_b::MB,
    )::Tuple{Vector{UInt32}, Vector{Rational{Int}}} where {MA, MB}
    na = hia - loa + 1
    nb = hib - lob + 1
    (na == 0 && nb == 0) && return (EMPTY_VAR_IDS, EMPTY_EXPS)
    ids = UInt32[]
    exps = Rational{Int}[]
    sizehint!(ids, na + nb)
    sizehint!(exps, na + nb)
    csr_append_merged_factors!(ids, exps, ids_a, exps_a, loa, hia, map_a, ids_b, exps_b, lob, hib, map_b)
    return (ids, exps)
end

function csr_mul_monomial_in_tier(
        ::Type{E},
        mono::Poly,
        sm::M,
        poly::Poly,
        sp::Vector{P},
        vars::Vector{RawExpression},
        flags::Vector{UInt8},
        map_m::MM,
        map_p::MP,
    )::ExactScalar where {E <: ExactGaussian, M <: ExactGaussian, P <: ExactGaussian, MM, MP}
    lom, him = Int(@inbounds mono.offsets[1]), Int(@inbounds mono.offsets[2]) - 1
    um = as_tier(E, unpack_scalar(sm))
    np = length(sp)
    out_s = Vector{E}()
    out_off = Int32[Int32(1)]
    out_ids = UInt32[]
    out_exps = Rational{Int}[]
    sizehint!(out_s, np)
    sizehint!(out_off, np + 1)
    sizehint!(out_ids, length(poly.var_ids) + np * max(0, him - lom + 1))
    sizehint!(out_exps, length(poly.exps) + np * max(0, him - lom + 1))
    @inbounds for i in 1:np
        v = normalize_scalar(scalar_mul(um, as_tier(E, unpack_scalar(sp[i]))))
        iszero(v) && continue
        push!(out_s, pack_scalar(E, v))
        csr_append_merged_factors!(
            out_ids, out_exps,
            mono.var_ids, mono.exps, lom, him, map_m,
            poly.var_ids, poly.exps, Int(poly.offsets[i]), Int(poly.offsets[i + 1]) - 1, map_p,
        )
        push!(out_off, Int32(length(out_ids) + 1))
    end
    isempty(out_s) && return CNUM_ZERO
    return from_csr_poly(trim_unused_vars(vars, flags, out_s, out_off, out_ids, out_exps))
end

"""
    leading_degree(p::Poly) -> Int

Total degree of a polynomial with nonnegative integer exponents, read off its last term.
"""
leading_degree(p::Poly)::Int =
    numerator(csr_term_degree(p.exps, Int(p.offsets[end - 1]), Int(p.offsets[end]) - 1))

degree_bits(degree::Int)::Int = 8 * sizeof(Int) - leading_zeros(degree)

"""
    packed_width(a, b, nv) -> Int

Bits per exponent field when every monomial of `a * b` packs into one unsigned integer over
`nv` variables, or `0` when the product needs the general path.
"""
function packed_width(a::Poly, b::Poly, nv::Int)::Int
    (csr_is_ufd_poly(a) && csr_is_ufd_poly(b)) || return 0
    width = degree_bits(Base.Checked.checked_add(leading_degree(a), leading_degree(b)))
    return (nv + 1) * width <= 128 ? width : 0
end

"""
    packed_monomials(K, p, map, nv, width) -> Vector{K}

Integer key `∑ᵥ eᵥ (2^(nv * width) - 2^((v - 1) * width))` of every monomial of `p`. The key is
additive under monomial multiplication, and comparing keys gives the degrevlex term order.
"""
function packed_monomials(::Type{K}, p::Poly, map::M, nv::Int, width::Int)::Vector{K} where {K, M}
    unit = one(K) << (nv * width)
    keys = Vector{K}(undef, length(p.scalars))
    @inbounds for i in eachindex(keys)
        key = zero(K)
        for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
            v = Int(map[p.var_ids[k]])
            key += (numerator(p.exps[k]) % K) * (unit - (one(K) << ((v - 1) * width)))
        end
        keys[i] = key
    end
    return keys
end

function packed_poly(
        keys::Vector{K}, scalars::Vector{E}, order::AbstractVector{Int}, vars::Vector{RawExpression},
        flags::Vector{UInt8}, width::Int,
    )::Poly where {K, E <: ExactGaussian}
    nv = length(vars)
    total = nv * width
    low = (one(K) << total) - one(K)
    field = (one(K) << width) - one(K)
    out_s, out_off = E[], Int32[Int32(1)]
    out_ids, out_exps = UInt32[], Rational{Int}[]
    sizehint!(out_s, length(order))
    sizehint!(out_off, length(order) + 1)
    @inbounds for i in order
        iszero(scalars[i]) && continue
        push!(out_s, scalars[i])
        exponents = (zero(K) - keys[i]) & low
        for v in 1:nv
            e = (exponents >> ((v - 1) * width)) & field
            iszero(e) && continue
            push!(out_ids, UInt32(v))
            push!(out_exps, unsafe_rational(Int(e)))
        end
        push!(out_off, Int32(length(out_ids) + 1))
    end
    return Poly(vars, flags, out_s, out_off, out_ids, out_exps)
end

@inline unsafe_rational(n::Int)::Rational{Int} = Base.unsafe_rational(Int, n, 1)

function csr_mul_packed(
        ::Type{K}, ::Type{E}, a::Poly, b::Poly, vars::Vector{RawExpression},
        flags::Vector{UInt8}, map_a::MA, map_b::MB, width::Int,
    )::ExactScalar where {K, E <: ExactGaussian, MA, MB}
    nv = length(vars)
    keys_a, keys_b = packed_monomials(K, a, map_a, nv, width), packed_monomials(K, b, map_b, nv, width)
    sa, sb = csr_scalars_in_tier(E, a.scalars), csr_scalars_in_tier(E, b.scalars)
    if length(sa) * length(sb) <= 64
        keys, scalars = packed_products(LinearIndex(), keys_a, sa, keys_b, sb)
    else
        keys, scalars = packed_products(Dict{K, Int}(), keys_a, sa, keys_b, sb)
    end
    return from_csr_poly(packed_poly(keys, scalars, sortperm(keys), vars, flags, width))
end

struct LinearIndex end

"""
    key_position!(index, keys, key) -> Int

Position of `key` in `keys`, or `length(keys) + 1` when it is new.
"""
@inline key_position!(index::Dict{K, Int}, keys::Vector{K}, key::K) where {K} =
    get!(index, key, length(keys) + 1)
@inline function key_position!(::LinearIndex, keys::Vector{K}, key::K)::Int where {K}
    @inbounds for pos in eachindex(keys)
        keys[pos] == key && return pos
    end
    return length(keys) + 1
end

function packed_products(
        index::I, keys_a::Vector{K}, sa::Vector{GaussianRational{T}},
        keys_b::Vector{K}, sb::Vector{GaussianRational{T}},
    )::Tuple{Vector{K}, Vector{GaussianRational{T}}} where {I, K, T <: Union{Int, BigInt}}
    keys, scalars = K[], GaussianRational{T}[]
    @inbounds for i in eachindex(sa), j in eachindex(sb)
        key, v = keys_a[i] + keys_b[j], sa[i] * sb[j]
        pos = key_position!(index, keys, key)
        if pos <= length(keys)
            scalars[pos] += v
        else
            push!(keys, key)
            push!(scalars, v)
        end
    end
    return (keys, scalars)
end

function csr_mul_in_tier(
        ::Type{E},
        a::Poly,
        sa::Vector{A},
        b::Poly,
        sb::Vector{B},
        vars::Vector{RawExpression},
        flags::Vector{UInt8},
        map_a::MA,
        map_b::MB,
    )::ExactScalar where {E <: ExactGaussian, A <: ExactGaussian, B <: ExactGaussian, MA, MB}
    na, nb = length(sa), length(sb)
    if na == 1 && nb == 1
        v = normalize_scalar(scalar_mul(as_tier(E, unpack_scalar(sa[1])), as_tier(E, unpack_scalar(sb[1]))))
        iszero(v) && return CNUM_ZERO
        ids, exps = csr_merge_mapped_factors(
            a.var_ids, a.exps, Int(a.offsets[1]), Int(a.offsets[2]) - 1, map_a,
            b.var_ids, b.exps, Int(b.offsets[1]), Int(b.offsets[2]) - 1, map_b,
        )
        isempty(ids) && return scalar_coeff(v)
        poly = trim_unused_vars(vars, flags, E[pack_scalar(E, v)], Int32[Int32(1), Int32(length(ids) + 1)], ids, exps)
        return from_csr_poly(poly)
    elseif na == 1
        return csr_mul_monomial_in_tier(E, a, @inbounds(sa[1]), b, sb, vars, flags, map_a, map_b)
    elseif nb == 1
        return csr_mul_monomial_in_tier(E, b, @inbounds(sb[1]), a, sa, vars, flags, map_b, map_a)
    end
    width = packed_width(a, b, length(vars))
    if width > 0
        return (length(vars) + 1) * width <= 64 ?
            csr_mul_packed(UInt64, E, a, b, vars, flags, map_a, map_b, width) :
            csr_mul_packed(UInt128, E, a, b, vars, flags, map_a, map_b, width)
    end
    nprod = na * nb
    acc = Dict{CsrMonomialKey, Int}()
    sizehint!(acc, nprod)
    keys_vec = CsrMonomialKey[]
    vals_vec = E[]
    sizehint!(keys_vec, nprod)
    sizehint!(vals_vec, nprod)
    @inbounds for i in 1:na
        loa, hia = Int(a.offsets[i]), Int(a.offsets[i + 1]) - 1
        ua = as_tier(E, unpack_scalar(sa[i]))
        for j in 1:nb
            lob, hib = Int(b.offsets[j]), Int(b.offsets[j + 1]) - 1
            v = normalize_scalar(scalar_mul(ua, as_tier(E, unpack_scalar(sb[j]))))
            iszero(v) && continue
            ids, exps = csr_merge_mapped_factors(
                a.var_ids, a.exps, loa, hia, map_a,
                b.var_ids, b.exps, lob, hib, map_b,
            )
            push_csr_acc!(acc, keys_vec, vals_vec, CsrMonomialKey(ids, exps), pack_scalar(E, v))
        end
    end
    return csr_finalize_sorted!(vars, flags, keys_vec, vals_vec)
end

function csr_mul_general_in_tier(
        ::Type{E},
        a::Poly,
        sa::Vector{A},
        b::Poly,
        sb::Vector{B},
    )::ExactScalar where {E <: ExactGaussian, A <: ExactGaussian, B <: ExactGaussian}
    na, nb = length(sa), length(sb)
    if na == 1 && nb == 1
        v = normalize_scalar(scalar_mul(as_tier(E, unpack_scalar(sa[1])), as_tier(E, unpack_scalar(sb[1]))))
        iszero(v) && return CNUM_ZERO
        syms, exps = concat_csr_factors(a, Int(a.offsets[1]), Int(a.offsets[2]) - 1, b, Int(b.offsets[1]), Int(b.offsets[2]) - 1)
        return from_csr_poly(csr_single_term(E, v, syms, exps))
    end
    builder = CSRBuilder{E}(na * nb)
    @inbounds for i in 1:na
        loa, hia = Int(a.offsets[i]), Int(a.offsets[i + 1]) - 1
        ua = as_tier(E, unpack_scalar(sa[i]))
        for j in 1:nb
            v = normalize_scalar(scalar_mul(ua, as_tier(E, unpack_scalar(sb[j]))))
            iszero(v) && continue
            syms, exps = concat_csr_factors(a, loa, hia, b, Int(b.offsets[j]), Int(b.offsets[j + 1]) - 1)
            csr_builder_push_raw!(builder, v, syms, exps)
        end
    end
    return csr_builder_finish!(builder)
end

"""
    split_units(p::Poly) -> Vector{Pair{Poly, Poly}}

Write `p` as `∑ᵢ uᵢ qᵢ` with distinct monomials `uᵢ` in phases and radicals and polynomials
`qᵢ` in the remaining atoms.
"""
split_units(p::Poly)::Vector{Pair{Poly, Poly}} = split_units_typed(p, p.scalars)

function split_units_typed(
        p::Poly, scalars::Vector{E},
    )::Vector{Pair{Poly, Poly}} where {E <: ExactGaussian}
    is_unit(id::UInt32) = !iszero(p.var_flags[id] & (VAR_PHASE | VAR_RADICAL))
    units, members, index = CsrMonomialKey[], Vector{Int}[], Dict{CsrMonomialKey, Int}()
    for i in eachindex(scalars)
        ids, exps = UInt32[], Rational{Int}[]
        for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
            is_unit(p.var_ids[k]) || continue
            push!(ids, p.var_ids[k])
            push!(exps, p.exps[k])
        end
        key = CsrMonomialKey(ids, exps)
        pos = get!(index, key, length(units) + 1)
        pos > length(units) && (push!(units, key); push!(members, Int[]))
        push!(members[pos], i)
    end
    return map(units, members) do unit, terms
        out_s, out_off, out_ids, out_exps = E[], Int32[1], UInt32[], Rational{Int}[]
        for i in terms
            push!(out_s, scalars[i])
            for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
                is_unit(p.var_ids[k]) && continue
                push!(out_ids, p.var_ids[k])
                push!(out_exps, p.exps[k])
            end
            push!(out_off, Int32(length(out_ids) + 1))
        end
        one_off = Int32[1, length(unit.syms) + 1]
        monomial = trim_unused_vars(p.vars, p.var_flags, ExactComplex[EXACT_ONE], one_off, unit.syms, unit.exps)
        monomial => trim_unused_vars(p.vars, p.var_flags, out_s, out_off, out_ids, out_exps)
    end
end

"""
    csr_mul_by_units(units_a, units_b) -> ExactScalar

Product of two split polynomials. Every pair of phase and radical monomials is combined once,
and the remaining factors multiply as ordinary polynomials.
"""
function csr_mul_by_units(
        units_a::Vector{Pair{Poly, Poly}}, units_b::Vector{Pair{Poly, Poly}},
    )::ExactScalar
    parts = Poly[]
    for (ua, qa) in units_a, (ub, qb) in units_b
        unit, q = csr_tiered(csr_mul_general_in_tier, ua, ub), coeff_as_poly(csr_poly_mul(qa, qb))
        part = is_native(unit) ? csr_poly_scale(q, native_scalar(unit)) :
            csr_mul_ordinary(unit.tail::Poly, q)
        push!(parts, coeff_as_poly(part))
    end
    return csr_tiered_polys(csr_sum_polys_in_tier, parts, zero(ExactComplex))
end

@noinline function csr_poly_mul(a::Poly, b::Poly)::ExactScalar
    if csr_has_phase_or_radical(a) && csr_has_phase_or_radical(b)
        na, nb = length(a.scalars), length(b.scalars)
        if na * nb > 4
            units_a, units_b = split_units(a), split_units(b)
            2 * length(units_a) * length(units_b) <= na * nb && return csr_mul_by_units(units_a, units_b)
        end
        return csr_tiered(csr_mul_general_in_tier, a, b)
    end
    return csr_mul_ordinary(a, b)
end

"""
    csr_mul_ordinary(a::Poly, b::Poly) -> ExactScalar

Product of polynomials whose phases and radicals, if any, appear in one of the two only.
"""
function csr_mul_ordinary(a::Poly, b::Poly)::ExactScalar
    if vars_identical(a.vars, b.vars)
        return csr_tiered(csr_mul_in_tier, a, b, a.vars, a.var_flags, ID_MAP, ID_MAP)
    end
    vars, flags, map_a, map_b = unify_vars(a.vars, a.var_flags, b.vars, b.var_flags)
    return csr_tiered(csr_mul_in_tier, a, b, vars, flags, map_a, map_b)
end

#########################
#  CSR Exponent & Magnitude Queries
#########################

function csr_min_exponent(p::Poly, atom::RawExpression)::Rational{Int}
    vid = find_var_id(p, atom)
    iszero(vid) && return 0 // 1
    best = csr_term_exp(p, 1, vid)
    @inbounds for i in 2:length(p.scalars)
        e = csr_term_exp(p, i, vid)
        e < best && (best = e)
    end
    return best
end

function csr_magnitude_poly(p::Poly)::ExactScalar
    return csr_magnitude_in_tier(p, p.scalars)
end

function csr_magnitude_in_tier(p::Poly, scalars::Vector{E})::ExactScalar where {E <: ExactGaussian}
    n = length(scalars)
    out = Vector{ExactComplex}(undef, n)
    any_zero = false
    @inbounds for i in 1:n
        mag = scalar_magnitude_f64(unpack_scalar(scalars[i]))
        if iszero(mag)
            any_zero = true
            out[i] = zero(ExactComplex)
        else
            out[i] = pack_scalar(ExactComplex, ComplexF64(mag))
        end
    end
    any_zero && return csr_filter_nonzero(p, out)
    return from_csr_poly(Poly(p.vars, p.var_flags, out, p.offsets, p.var_ids, p.exps))
end
