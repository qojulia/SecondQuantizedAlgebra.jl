# Zero-global-state per-Poly Compressed Sparse Row (CSR) storage and hot kernels.
#
# Every `Poly` owns a compact sorted table `vars` of the unique atoms appearing in its
# terms, a parallel `var_flags` bitmask for O(V) structural queries, a contiguous scalar
# array (`Vector{ExactComplex}` or `Vector{BigExactComplex}`), CSR `offsets`, and parallel
# `var_ids::Vector{UInt32}` / `exps::Vector{Rational{Int}}` slices. Because `vars` contains
# only active atoms sorted strictly ascending by `atom_less`, equal polynomials have
# identical `vars`, `offsets`, `var_ids`, and `exps`.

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
const EMPTY_VAR_IDS = UInt32[]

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

function Poly(terms::Vector{Monomial{E}}) where {E <: ExactScalar}
    n = length(terms)
    if n == 0
        return Poly(EMPTY_VARS, EMPTY_FLAGS, E[], EMPTY_OFFSETS, EMPTY_VAR_IDS, EMPTY_EXPS)
    end
    if n == 1
        m = terms[1]
        k = length(m.syms)
        scalars = E[m.slot]
        if k == 0
            return Poly(EMPTY_VARS, EMPTY_FLAGS, scalars, Int32[1, 1], EMPTY_VAR_IDS, EMPTY_EXPS)
        end
        vars = copy(m.syms)
        var_flags = build_var_flags(vars)
        var_ids = UInt32[UInt32(i) for i in 1:k]
        exps = copy(m.exps)
        return Poly(vars, var_flags, scalars, Int32[1, Int32(k + 1)], var_ids, exps)
    end
    # Collect unique atoms across all terms and sort strictly ascending by `atom_less`.
    total_nnz = 0
    raw_vars = RawExpression[]
    @inbounds for i in 1:n
        m = terms[i]
        total_nnz += length(m.syms)
        for s in m.syms
            push!(raw_vars, s)
        end
    end
    if isempty(raw_vars)
        scalars = Vector{E}(undef, n)
        offsets = Vector{Int32}(undef, n + 1)
        @inbounds for i in 1:n
            scalars[i] = terms[i].slot
            offsets[i] = Int32(1)
        end
        offsets[n + 1] = Int32(1)
        return Poly(EMPTY_VARS, EMPTY_FLAGS, scalars, offsets, EMPTY_VAR_IDS, EMPTY_EXPS)
    end
    if length(raw_vars) <= 32
        insertion_sort!(raw_vars, atom_less)
    else
        sort!(raw_vars; alg = MergeSort, lt = atom_less)
    end
    w = 1
    @inbounds for i in 2:length(raw_vars)
        if !(raw_vars[i] === raw_vars[w] || isequal(raw_vars[i], raw_vars[w]))
            w += 1
            raw_vars[w] = raw_vars[i]
        end
    end
    resize!(raw_vars, w)
    var_flags = build_var_flags(raw_vars)
    scalars = Vector{E}(undef, n)
    offsets = Vector{Int32}(undef, n + 1)
    var_ids = Vector{UInt32}(undef, total_nnz)
    exps = Vector{Rational{Int}}(undef, total_nnz)
    pos = 1
    @inbounds for i in 1:n
        m = terms[i]
        scalars[i] = m.slot
        offsets[i] = Int32(pos)
        for j in eachindex(m.syms)
            var_ids[pos] = find_var_id(raw_vars, m.syms[j])
            exps[pos] = m.exps[j]
            pos += 1
        end
    end
    @inbounds offsets[n + 1] = Int32(pos)
    return Poly(raw_vars, var_flags, scalars, offsets, var_ids, exps)
end

function unpack_csr_term(
        vars::Vector{RawExpression},
        scalars::Vector{E},
        offsets::Vector{Int32},
        var_ids::Vector{UInt32},
        exps::Vector{Rational{Int}},
        i::Int,
    )::Monomial{E} where {E <: ExactScalar}
    lo = Int(offsets[i])
    hi = Int(offsets[i + 1]) - 1
    len = hi - lo + 1
    if len == 0
        return constant_term(E, unpack_scalar(scalars[i]))
    end
    syms = Vector{RawExpression}(undef, len)
    texps = Vector{Rational{Int}}(undef, len)
    @inbounds for k in 1:len
        idx = lo + k - 1
        syms[k] = vars[var_ids[idx]]
        texps[k] = exps[idx]
    end
    return Monomial{E}(unpack_scalar(scalars[i]), syms, texps)
end

function poly_term(p::Poly, i::Int)
    s = p.scalars
    if s isa Vector{ExactComplex}
        return unpack_csr_term(p.vars, s, p.offsets, p.var_ids, p.exps, i)
    end
    return unpack_csr_term(p.vars, s, p.offsets, p.var_ids, p.exps, i)
end

function unpack_all_terms(
        ::Type{E},
        vars::Vector{RawExpression},
        scalars::Vector{S},
        offsets::Vector{Int32},
        var_ids::Vector{UInt32},
        exps::Vector{Rational{Int}},
    )::Vector{Monomial{E}} where {E <: ExactScalar, S <: ExactScalar}
    n = length(scalars)
    out = Vector{Monomial{E}}(undef, n)
    @inbounds for i in 1:n
        lo = Int(offsets[i])
        hi = Int(offsets[i + 1]) - 1
        len = hi - lo + 1
        sc = as_tier(E, unpack_scalar(scalars[i]))
        if len == 0
            out[i] = constant_term(E, sc)
        else
            syms = Vector{RawExpression}(undef, len)
            texps = Vector{Rational{Int}}(undef, len)
            for k in 1:len
                idx = lo + k - 1
                syms[k] = vars[var_ids[idx]]
                texps[k] = exps[idx]
            end
            out[i] = Monomial{E}(sc, syms, texps)
        end
    end
    return out
end

function poly_to_terms(::Type{E}, p::Poly)::Vector{Monomial{E}} where {E <: ExactScalar}
    s = p.scalars
    if s isa Vector{ExactComplex}
        return unpack_all_terms(E, p.vars, s, p.offsets, p.var_ids, p.exps)
    end
    return unpack_all_terms(E, p.vars, s, p.offsets, p.var_ids, p.exps)
end

function poly_to_terms(p::Poly)
    s = p.scalars
    if s isa Vector{ExactComplex}
        return unpack_all_terms(ExactComplex, p.vars, s, p.offsets, p.var_ids, p.exps)
    end
    return unpack_all_terms(BigExactComplex, p.vars, s, p.offsets, p.var_ids, p.exps)
end

function from_csr_poly(p::Poly)::Coeff
    n = length(p.scalars)
    n == 0 && return CNUM_ZERO
    if n == 1 && p.offsets[1] == p.offsets[2]
        return scalar_coeff(unpack_scalar(p.scalars[1]))
    end
    s = p.scalars
    if s isa Vector{BigExactComplex}
        all_small = true
        @inbounds for x in s
            if !holds_float(x) && !fits_small(x)
                all_small = false
                break
            end
        end
        if all_small
            small = Vector{ExactComplex}(undef, n)
            @inbounds for i in 1:n
                small[i] = pack_scalar(ExactComplex, as_tier(ExactComplex, unpack_scalar(s[i])))
            end
            return poly_coeff(Poly(p.vars, p.var_flags, small, p.offsets, p.var_ids, p.exps))
        end
    end
    return poly_coeff(p)
end

function trim_unused_vars(
        vars::Vector{RawExpression},
        var_flags::Vector{UInt8},
        scalars::Vector{E},
        offsets::Vector{Int32},
        var_ids::Vector{UInt32},
        exps::Vector{Rational{Int}},
    )::Poly where {E <: ExactScalar}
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

function scalars_isequal(a::Vector{A}, b::Vector{B})::Bool where {A <: ExactScalar, B <: ExactScalar}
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
    )::UInt where {E <: ExactScalar}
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

@inline function csr_term_degree(exps::Vector{Rational{Int}}, lo::Int, hi::Int)::Rational{Int}
    d = 0 // 1
    @inbounds for k in lo:hi
        d += exps[k]
    end
    return d
end

function csr_term_less_mapped(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int, map_a::Vector{UInt32},
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int, map_b::Vector{UInt32},
    )::Bool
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

function csr_same_factors_mapped(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int, map_a::Vector{UInt32},
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int, map_b::Vector{UInt32},
    )::Bool
    (hia - loa) == (hib - lob) || return false
    @inbounds for off in 0:(hia - loa)
        map_a[ids_a[loa + off]] == map_b[ids_b[lob + off]] || return false
        exps_a[loa + off] == exps_b[lob + off] || return false
    end
    return true
end

function csr_term_less_same_vars(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int,
    )::Bool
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
            va = ids_a[ia]
            vb = ids_b[ib]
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

function csr_poly_isless(a::Poly, b::Poly)::Bool
    return csr_poly_isless_typed(a, a.scalars, b, b.scalars)
end

function csr_poly_isless_typed(
        a::Poly, sa::Vector{A}, b::Poly, sb::Vector{B},
    )::Bool where {A <: ExactScalar, B <: ExactScalar}
    _, _, map_a, map_b = unify_vars(a.vars, a.var_flags, b.vars, b.var_flags)
    na, nb = length(sa), length(sb)
    n = min(na, nb)
    @inbounds for i in 1:n
        loa, hia = Int(a.offsets[i]), Int(a.offsets[i + 1]) - 1
        lob, hib = Int(b.offsets[i]), Int(b.offsets[i + 1]) - 1
        if !csr_same_factors_mapped(a.var_ids, a.exps, loa, hia, map_a, b.var_ids, b.exps, lob, hib, map_b)
            return csr_term_less_mapped(a.var_ids, a.exps, loa, hia, map_a, b.var_ids, b.exps, lob, hib, map_b)
        end
        ua, ub = unpack_scalar(sa[i]), unpack_scalar(sb[i])
        isequal(ua, ub) || return scalar_isless(ua, ub)
    end
    return na < nb
end

poly_isless(a::Poly, b::Poly)::Bool = csr_poly_isless(a, b)

#########################
#  O(V) Variable-Table Queries & Fast CSR Predicates
#########################

function csr_has_float(p::Poly)::Bool
    @inbounds for s in p.scalars
        holds_float(s) && return true
    end
    return false
end

function csr_isfinite(p::Poly)::Bool
    @inbounds for s in p.scalars
        isfinite(unpack_scalar(s)) || return false
    end
    return true
end

function csr_has_flag(p::Poly, mask::UInt8)::Bool
    @inbounds for f in p.var_flags
        !iszero(f & mask) && return true
    end
    return false
end

@inline csr_has_complex_atom(p::Poly)::Bool = csr_has_flag(p, VAR_COMPLEX)
@inline csr_has_trig_factor(p::Poly)::Bool = csr_has_flag(p, VAR_TRIG)
@inline csr_has_phase_or_radical(p::Poly)::Bool = csr_has_flag(p, VAR_PHASE | VAR_RADICAL)

function csr_poly_is_real(p::Poly)::Bool
    @inbounds for f in p.var_flags
        iszero(f & VAR_REAL) && return false
    end
    @inbounds for s in p.scalars
        iszero(imag(unpack_scalar(s))) || return false
    end
    @inbounds for k in eachindex(p.exps)
        e = p.exps[k]
        if !isone(denominator(e)) && iszero(p.var_flags[p.var_ids[k]] & VAR_RADICAL)
            return false
        end
    end
    return true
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

function csr_poly_depends_on(p::Poly, variable)::Bool
    @inbounds for v in p.vars
        raw_depends_on(v, variable) && return true
    end
    return false
end

function csr_all_negative_real(p::Poly)::Bool
    @inbounds for s in p.scalars
        z = unpack_scalar(s)
        (iszero(imag(z)) && real(z) < 0) || return false
    end
    return true
end

#########################
#  Zero-Unpack CSR Arithmetic Kernels (Negate, Scale, Add, Mul)
#########################

function negate_scalars(s::Vector{E})::Vector{E} where {E <: ExactScalar}
    out = Vector{E}(undef, length(s))
    @inbounds for i in eachindex(s)
        out[i] = pack_scalar(E, normalize_scalar(-unpack_scalar(s[i])))
    end
    return out
end

function csr_poly_neg(p::Poly)::Poly
    return Poly(p.vars, p.var_flags, negate_scalars(p.scalars), p.offsets, p.var_ids, p.exps)
end

function csr_scale_scalars(::Type{E}, src::Vector{S}, z::Union{ComplexF64, E})::Tuple{Bool, Vector{E}} where {E <: ExactScalar, S <: ExactScalar}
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

function csr_filter_nonzero(
        p::Poly, scalars::Vector{E},
    )::Coeff where {E <: ExactScalar}
    kept_scalars = E[]
    kept_offsets = Int32[Int32(1)]
    kept_ids = UInt32[]
    kept_exps = Rational{Int}[]
    @inbounds for i in eachindex(scalars)
        s = scalars[i]
        (iszero(s.re) && iszero(s.im) && !holds_float(s)) && continue
        (holds_float(s) && iszero(unpack_scalar(s))) && continue
        push!(kept_scalars, s)
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        for k in lo:hi
            push!(kept_ids, p.var_ids[k])
            push!(kept_exps, p.exps[k])
        end
        push!(kept_offsets, Int32(length(kept_ids) + 1))
    end
    isempty(kept_scalars) && return CNUM_ZERO
    return from_csr_poly(trim_unused_vars(p.vars, p.var_flags, kept_scalars, kept_offsets, kept_ids, kept_exps))
end

function csr_scale_in_tier(::Type{E}, p::Poly, z::Union{ComplexF64, E})::Coeff where {E <: ExactScalar}
    iszero(z) && return CNUM_ZERO
    any_zero, scaled = csr_scale_scalars(E, p.scalars, z)
    any_zero && return csr_filter_nonzero(p, scaled)
    return from_csr_poly(Poly(p.vars, p.var_flags, scaled, p.offsets, p.var_ids, p.exps))
end

@noinline function csr_poly_scale(p::Poly, z::CoeffScalar)::Coeff
    iszero(z) && return CNUM_ZERO
    if p.scalars isa Vector{BigExactComplex} || z isa BigExactComplex
        return csr_scale_in_tier(BigExactComplex, p, as_tier(BigExactComplex, z))
    end
    try
        return csr_scale_in_tier(ExactComplex, p, as_tier(ExactComplex, z))
    catch err
        err isa OverflowError || rethrow()
        return csr_scale_in_tier(BigExactComplex, p, as_tier(BigExactComplex, z))
    end
end

@inline function slot_add(::Type{E}, sa::ExactScalar, sb::ExactScalar)::Tuple{Bool, E} where {E <: ExactScalar}
    ua = as_tier(E, unpack_scalar(sa))
    ub = as_tier(E, unpack_scalar(sb))
    v = normalize_scalar(scalar_add(ua, ub))
    iszero(v) && return (true, zero(E))
    return (false, pack_scalar(E, v))
end

function csr_add_in_tier(
        ::Type{E},
        a::Poly,
        sa::Vector{A},
        b::Poly,
        sb::Vector{B},
        vars::Vector{RawExpression},
        flags::Vector{UInt8},
        map_a::Vector{UInt32},
        map_b::Vector{UInt32},
    )::Coeff where {E <: ExactScalar, A <: ExactScalar, B <: ExactScalar}
    na, nb = length(sa), length(sb)
    out_s = E[]
    out_off = Int32[Int32(1)]
    out_ids = UInt32[]
    out_exps = Rational{Int}[]
    sizehint!(out_s, na + nb)
    sizehint!(out_off, na + nb + 1)
    sizehint!(out_ids, length(a.var_ids) + length(b.var_ids))
    sizehint!(out_exps, length(a.exps) + length(b.exps))
    ia, ib = 1, 1
    cancelled = false
    @inbounds while ia <= na || ib <= nb
        if ib > nb
            loa, hia = Int(a.offsets[ia]), Int(a.offsets[ia + 1]) - 1
            push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sa[ia]))))
            for k in loa:hia
                push!(out_ids, map_a[a.var_ids[k]])
                push!(out_exps, a.exps[k])
            end
            push!(out_off, Int32(length(out_ids) + 1))
            ia += 1
        elseif ia > na
            lob, hib = Int(b.offsets[ib]), Int(b.offsets[ib + 1]) - 1
            push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sb[ib]))))
            for k in lob:hib
                push!(out_ids, map_b[b.var_ids[k]])
                push!(out_exps, b.exps[k])
            end
            push!(out_off, Int32(length(out_ids) + 1))
            ib += 1
        else
            loa, hia = Int(a.offsets[ia]), Int(a.offsets[ia + 1]) - 1
            lob, hib = Int(b.offsets[ib]), Int(b.offsets[ib + 1]) - 1
            if csr_same_factors_mapped(a.var_ids, a.exps, loa, hia, map_a, b.var_ids, b.exps, lob, hib, map_b)
                is_z, summed = slot_add(E, sa[ia], sb[ib])
                if is_z
                    cancelled = true
                else
                    push!(out_s, summed)
                    for k in loa:hia
                        push!(out_ids, map_a[a.var_ids[k]])
                        push!(out_exps, a.exps[k])
                    end
                    push!(out_off, Int32(length(out_ids) + 1))
                end
                ia += 1
                ib += 1
            elseif csr_term_less_mapped(a.var_ids, a.exps, loa, hia, map_a, b.var_ids, b.exps, lob, hib, map_b)
                push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sa[ia]))))
                for k in loa:hia
                    push!(out_ids, map_a[a.var_ids[k]])
                    push!(out_exps, a.exps[k])
                end
                push!(out_off, Int32(length(out_ids) + 1))
                ia += 1
            else
                push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sb[ib]))))
                for k in lob:hib
                    push!(out_ids, map_b[b.var_ids[k]])
                    push!(out_exps, b.exps[k])
                end
                push!(out_off, Int32(length(out_ids) + 1))
                ib += 1
            end
        end
    end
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

function csr_same_term_direct(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int,
    )::Bool
    (hia - loa) == (hib - lob) || return false
    @inbounds for k in 0:(hia - loa)
        ids_a[loa + k] == ids_b[lob + k] || return false
        exps_a[loa + k] == exps_b[lob + k] || return false
    end
    return true
end

function csr_term_less_direct(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int,
    )::Bool
    da = 0 // 1
    @inbounds for k in loa:hia
        da += exps_a[k]
    end
    db = 0 // 1
    @inbounds for k in lob:hib
        db += exps_b[k]
    end
    da != db && return da < db
    ia, ib = hia, hib
    @inbounds while ia >= loa || ib >= lob
        if ib < lob
            return exps_a[ia] > 0
        elseif ia < loa
            return exps_b[ib] < 0
        else
            va = ids_a[ia]
            vb = ids_b[ib]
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

function csr_add_same_vars_in_tier(
        ::Type{E}, a::Poly, sa::Vector{A}, b::Poly, sb::Vector{B},
    )::Coeff where {E <: ExactScalar, A <: ExactScalar, B <: ExactScalar}
    na, nb = length(sa), length(sb)
    out_s = E[]
    out_off = Int32[Int32(1)]
    out_ids = UInt32[]
    out_exps = Rational{Int}[]
    sizehint!(out_s, na + nb)
    sizehint!(out_off, na + nb + 1)
    sizehint!(out_ids, length(a.var_ids) + length(b.var_ids))
    sizehint!(out_exps, length(a.exps) + length(b.exps))
    ia, ib = 1, 1
    cancelled = false
    @inbounds while ia <= na || ib <= nb
        if ib > nb
            loa, hia = Int(a.offsets[ia]), Int(a.offsets[ia + 1]) - 1
            push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sa[ia]))))
            for k in loa:hia
                push!(out_ids, a.var_ids[k])
                push!(out_exps, a.exps[k])
            end
            push!(out_off, Int32(length(out_ids) + 1))
            ia += 1
        elseif ia > na
            lob, hib = Int(b.offsets[ib]), Int(b.offsets[ib + 1]) - 1
            push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sb[ib]))))
            for k in lob:hib
                push!(out_ids, b.var_ids[k])
                push!(out_exps, b.exps[k])
            end
            push!(out_off, Int32(length(out_ids) + 1))
            ib += 1
        else
            loa, hia = Int(a.offsets[ia]), Int(a.offsets[ia + 1]) - 1
            lob, hib = Int(b.offsets[ib]), Int(b.offsets[ib + 1]) - 1
            if csr_same_term_direct(a.var_ids, a.exps, loa, hia, b.var_ids, b.exps, lob, hib)
                is_z, s = slot_add(E, sa[ia], sb[ib])
                if is_z
                    cancelled = true
                else
                    push!(out_s, s)
                    for k in loa:hia
                        push!(out_ids, a.var_ids[k])
                        push!(out_exps, a.exps[k])
                    end
                    push!(out_off, Int32(length(out_ids) + 1))
                end
                ia += 1
                ib += 1
            elseif csr_term_less_direct(a.var_ids, a.exps, loa, hia, b.var_ids, b.exps, lob, hib)
                push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sa[ia]))))
                for k in loa:hia
                    push!(out_ids, a.var_ids[k])
                    push!(out_exps, a.exps[k])
                end
                push!(out_off, Int32(length(out_ids) + 1))
                ia += 1
            else
                push!(out_s, pack_scalar(E, as_tier(E, unpack_scalar(sb[ib]))))
                for k in lob:hib
                    push!(out_ids, b.var_ids[k])
                    push!(out_exps, b.exps[k])
                end
                push!(out_off, Int32(length(out_ids) + 1))
                ib += 1
            end
        end
    end
    isempty(out_s) && return CNUM_ZERO
    poly = cancelled ? trim_unused_vars(a.vars, a.var_flags, out_s, out_off, out_ids, out_exps) :
        Poly(a.vars, a.var_flags, out_s, out_off, out_ids, out_exps)
    return from_csr_poly(poly)
end

@noinline function csr_poly_add(a::Poly, b::Poly)::Coeff
    sa, sb = a.scalars, b.scalars
    if vars_identical(a.vars, b.vars)
        if sa isa Vector{BigExactComplex} || sb isa Vector{BigExactComplex}
            return csr_add_same_vars_in_tier(BigExactComplex, a, sa, b, sb)
        end
        try
            return csr_add_same_vars_in_tier(ExactComplex, a, sa, b, sb)
        catch err
            err isa OverflowError || rethrow()
            return csr_add_same_vars_in_tier(BigExactComplex, a, sa, b, sb)
        end
    end
    vars, flags, map_a, map_b = unify_vars(a.vars, a.var_flags, b.vars, b.var_flags)
    if sa isa Vector{BigExactComplex} || sb isa Vector{BigExactComplex}
        return csr_add_in_tier(BigExactComplex, a, sa, b, sb, vars, flags, map_a, map_b)
    end
    try
        return csr_add_in_tier(ExactComplex, a, sa, b, sb, vars, flags, map_a, map_b)
    catch err
        err isa OverflowError || rethrow()
        return csr_add_in_tier(BigExactComplex, a, sa, b, sb, vars, flags, map_a, map_b)
    end
end

@inline function csr_const_less_than_term(p::Poly, i::Int)::Bool
    lo = Int(p.offsets[i])
    hi = Int(p.offsets[i + 1]) - 1
    d = 0 // 1
    @inbounds for k in lo:hi
        d += p.exps[k]
    end
    d != 0 && return 0 < d
    lo > hi && return false
    return @inbounds p.exps[hi] < 0
end

function csr_add_native_in_tier(
        ::Type{E}, p::Poly, src::Vector{S}, z::Union{ComplexF64, E},
    )::Coeff where {E <: ExactScalar, S <: ExactScalar}
    n = length(src)
    z_slot = pack_scalar(E, normalize_scalar(z))
    @inbounds for i in 1:n
        if p.offsets[i] == p.offsets[i + 1]
            is_z, s = slot_add(E, src[i], z_slot)
            if is_z
                n == 1 && return CNUM_ZERO
                out_s = Vector{E}(undef, n - 1)
                out_off = Vector{Int32}(undef, n)
                for j in 1:(i - 1)
                    out_s[j] = pack_scalar(E, as_tier(E, unpack_scalar(src[j])))
                    out_off[j] = p.offsets[j]
                end
                for j in (i + 1):n
                    out_s[j - 1] = pack_scalar(E, as_tier(E, unpack_scalar(src[j])))
                    out_off[j - 1] = p.offsets[j]
                end
                out_off[n] = p.offsets[n + 1]
                return from_csr_poly(Poly(p.vars, p.var_flags, out_s, out_off, p.var_ids, p.exps))
            end
            out_s = Vector{E}(undef, n)
            for j in 1:n
                out_s[j] = j == i ? s : pack_scalar(E, as_tier(E, unpack_scalar(src[j])))
            end
            return from_csr_poly(Poly(p.vars, p.var_flags, out_s, p.offsets, p.var_ids, p.exps))
        elseif csr_const_less_than_term(p, i)
            out_s = Vector{E}(undef, n + 1)
            out_off = Vector{Int32}(undef, n + 2)
            for j in 1:(i - 1)
                out_s[j] = pack_scalar(E, as_tier(E, unpack_scalar(src[j])))
                out_off[j] = p.offsets[j]
            end
            out_s[i] = z_slot
            out_off[i] = p.offsets[i]
            for j in i:n
                out_s[j + 1] = pack_scalar(E, as_tier(E, unpack_scalar(src[j])))
                out_off[j + 1] = p.offsets[j]
            end
            out_off[n + 2] = p.offsets[n + 1]
            return from_csr_poly(Poly(p.vars, p.var_flags, out_s, out_off, p.var_ids, p.exps))
        end
    end
    out_s = Vector{E}(undef, n + 1)
    out_off = Vector{Int32}(undef, n + 2)
    @inbounds for j in 1:n
        out_s[j] = pack_scalar(E, as_tier(E, unpack_scalar(src[j])))
        out_off[j] = p.offsets[j]
    end
    @inbounds out_s[n + 1] = z_slot
    @inbounds out_off[n + 1] = p.offsets[n + 1]
    @inbounds out_off[n + 2] = p.offsets[n + 1]
    return from_csr_poly(Poly(p.vars, p.var_flags, out_s, out_off, p.var_ids, p.exps))
end

@noinline function csr_add_native(p::Poly, z::NativeScalar)::Coeff
    iszero(z) && return poly_coeff(p)
    src = p.scalars
    if src isa Vector{BigExactComplex}
        return csr_add_native_in_tier(BigExactComplex, p, src, as_tier(BigExactComplex, z))
    end
    try
        return csr_add_native_in_tier(ExactComplex, p, src, z)
    catch err
        err isa OverflowError || rethrow()
        return csr_add_native_in_tier(BigExactComplex, p, src, as_tier(BigExactComplex, z))
    end
end

function csr_inv_monomial(p::Poly)::Coeff
    csr_has_flag(p, VAR_RADICAL) && return tiered(inverse_terms, p)
    s = unpack_scalar(p.scalars[1])
    inv_s::CoeffScalar = if s isa ComplexF64
        normalize_scalar(inv(s))
    elseif s isa BigExactComplex
        inv(s)
    else
        try
            inv(s)
        catch err
            err isa OverflowError || rethrow()
            inv(BigExactComplex(s))
        end
    end
    iszero(inv_s) && return CNUM_ZERO
    isempty(p.exps) && return scalar_coeff(inv_s)
    nexps = Rational{Int}[-e for e in p.exps]
    if inv_s isa BigExactComplex && !fits_small(inv_s)
        return poly_coeff(Poly(p.vars, p.var_flags, BigExactComplex[inv_s], p.offsets, p.var_ids, nexps))
    end
    slot = pack_scalar(ExactComplex, inv_s isa BigExactComplex ? as_tier(ExactComplex, inv_s) : inv_s)
    return poly_coeff(Poly(p.vars, p.var_flags, ExactComplex[slot], p.offsets, p.var_ids, nexps))
end

function csr_conj_scalars(src::Vector{E})::Vector{E} where {E <: ExactScalar}
    out = Vector{E}(undef, length(src))
    @inbounds for i in eachindex(src)
        out[i] = pack_scalar(E, normalize_scalar(conj(unpack_scalar(src[i]))))
    end
    return out
end

function csr_conj_poly(p::Poly)::Coeff
    all_real_vars = true
    @inbounds for f in p.var_flags
        if iszero(f & VAR_REAL)
            all_real_vars = false
            break
        end
    end
    if all_real_vars
        return poly_coeff(Poly(p.vars, p.var_flags, csr_conj_scalars(p.scalars), p.offsets, p.var_ids, p.exps))
    end
    return tiered(conj_terms, p)
end

struct CsrMonomialKey
    ids::Vector{UInt32}
    exps::Vector{Rational{Int}}
end
Base.isequal(a::CsrMonomialKey, b::CsrMonomialKey) = a.ids == b.ids && a.exps == b.exps
Base.:(==)(a::CsrMonomialKey, b::CsrMonomialKey) = isequal(a, b)
function Base.hash(k::CsrMonomialKey, h::UInt)
    h = hash(length(k.ids), h)
    @inbounds for i in eachindex(k.ids)
        h = hash(k.exps[i], hash(k.ids[i], h))
    end
    return h
end

function csr_key_less(a::CsrMonomialKey, b::CsrMonomialKey)::Bool
    return csr_term_less_same_vars(a.ids, a.exps, 1, length(a.ids), b.ids, b.exps, 1, length(b.ids))
end

function csr_merge_mapped_factors(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int, map_a::Vector{UInt32},
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int, map_b::Vector{UInt32},
    )::Tuple{Vector{UInt32}, Vector{Rational{Int}}}
    na = hia - loa + 1
    nb = hib - lob + 1
    ids = UInt32[]
    exps = Rational{Int}[]
    sizehint!(ids, na + nb)
    sizehint!(exps, na + nb)
    ia, ib = loa, lob
    @inbounds while ia <= hia || ib <= hib
        if ib > hib
            push!(ids, map_a[ids_a[ia]])
            push!(exps, exps_a[ia])
            ia += 1
        elseif ia > hia
            push!(ids, map_b[ids_b[ib]])
            push!(exps, exps_b[ib])
            ib += 1
        else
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
    end
    return (ids, exps)
end

function csr_mul_in_tier(
        ::Type{E},
        a::Poly,
        sa::Vector{A},
        b::Poly,
        sb::Vector{B},
        vars::Vector{RawExpression},
        flags::Vector{UInt8},
        map_a::Vector{UInt32},
        map_b::Vector{UInt32},
    )::Coeff where {E <: ExactScalar, A <: ExactScalar, B <: ExactScalar}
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
            ub = as_tier(E, unpack_scalar(sb[j]))
            v = normalize_scalar(scalar_mul(ua, ub))
            iszero(v) && continue
            ids, exps = csr_merge_mapped_factors(
                a.var_ids, a.exps, loa, hia, map_a,
                b.var_ids, b.exps, lob, hib, map_b,
            )
            key = CsrMonomialKey(ids, exps)
            pos = get(acc, key, 0)
            if iszero(pos)
                push!(keys_vec, key)
                push!(vals_vec, pack_scalar(E, v))
                acc[key] = length(keys_vec)
            else
                is_z, summed = slot_add(E, vals_vec[pos], pack_scalar(E, v))
                vals_vec[pos] = is_z ? zero(E) : summed
            end
        end
    end
    # Filter nonzero entries and sort indices by degrevlex on UInt32 keys.
    active = Int[]
    sizehint!(active, length(vals_vec))
    @inbounds for i in eachindex(vals_vec)
        s = vals_vec[i]
        (iszero(s.re) && iszero(s.im) && !holds_float(s)) && continue
        (holds_float(s) && iszero(unpack_scalar(s))) && continue
        push!(active, i)
    end
    isempty(active) && return CNUM_ZERO
    lt_idx = (i, j) -> csr_key_less(keys_vec[i], keys_vec[j])
    if length(active) <= 32
        insertion_sort!(active, lt_idx)
    else
        sort!(active; alg = MergeSort, lt = lt_idx)
    end
    out_s = Vector{E}(undef, length(active))
    out_off = Vector{Int32}(undef, length(active) + 1)
    total_nnz = 0
    @inbounds for idx in active
        total_nnz += length(keys_vec[idx].ids)
    end
    out_ids = Vector{UInt32}(undef, total_nnz)
    out_exps = Vector{Rational{Int}}(undef, total_nnz)
    pos = 1
    @inbounds for (k, idx) in enumerate(active)
        out_s[k] = vals_vec[idx]
        out_off[k] = Int32(pos)
        kv = keys_vec[idx]
        for m in eachindex(kv.ids)
            out_ids[pos] = kv.ids[m]
            out_exps[pos] = kv.exps[m]
            pos += 1
        end
    end
    @inbounds out_off[length(active) + 1] = Int32(pos)
    poly = trim_unused_vars(vars, flags, out_s, out_off, out_ids, out_exps)
    return from_csr_poly(poly)
end

@noinline function csr_poly_mul(a::Poly, b::Poly)::Coeff
    if csr_has_phase_or_radical(a) || csr_has_phase_or_radical(b)
        return tiered(poly_mul, a, b)
    end
    vars, flags, map_a, map_b = unify_vars(a.vars, a.var_flags, b.vars, b.var_flags)
    sa, sb = a.scalars, b.scalars
    if sa isa Vector{BigExactComplex} || sb isa Vector{BigExactComplex}
        return csr_mul_in_tier(BigExactComplex, a, sa, b, sb, vars, flags, map_a, map_b)
    end
    try
        return csr_mul_in_tier(ExactComplex, a, sa, b, sb, vars, flags, map_a, map_b)
    catch err
        err isa OverflowError || rethrow()
        return csr_mul_in_tier(BigExactComplex, a, sa, b, sb, vars, flags, map_a, map_b)
    end
end

#########################
#  CSR Perturbation & Evaluation Kernels (Evaluate Each Var Once!)
#########################

function csr_eval_poly(
        ::Type{T}, p::Poly, env::Union{Nothing, AbstractDict},
    )::T where {T <: Number}
    return csr_eval_poly_typed(T, p, p.scalars, env)
end

function csr_eval_poly_typed(
        ::Type{T}, p::Poly, scalars::Vector{E}, env::Union{Nothing, AbstractDict},
    )::T where {T <: Number, E <: ExactScalar}
    nv = length(p.vars)
    var_vals = Vector{T}(undef, nv)
    @inbounds for v in 1:nv
        iszero(p.var_flags[v] & VAR_RADICAL) || continue
        var_vals[v] = eval_raw(T, p.vars[v], env)
    end
    acc = zero(T)
    offsets = p.offsets
    var_ids = p.var_ids
    exps = p.exps
    @inbounds for i in eachindex(scalars)
        term = scalar_to_target(T, unpack_scalar(scalars[i]))
        lo = Int(offsets[i])
        hi = Int(offsets[i + 1]) - 1
        for k in lo:hi
            vid = var_ids[k]
            e = exps[k]
            if !iszero(p.var_flags[vid] & VAR_RADICAL)
                term *= eval_radical_power(T, p.vars[vid].val::RadicalPrime, e)
            else
                term *= eval_power_in_target(T, var_vals[vid], e)
            end
        end
        acc += term
    end
    return acc
end

function csr_extremal_exponent(p::Poly, atom::RawExpression, take_max::Bool)::Rational{Int}
    vid = find_var_id(p, atom)
    iszero(vid) && return 0 // 1
    n = length(p.scalars)
    best = 0 // 1
    first_term = true
    @inbounds for i in 1:n
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        e = 0 // 1
        for k in lo:hi
            if p.var_ids[k] == vid
                e = p.exps[k]
                break
            end
        end
        if first_term
            best = e
            first_term = false
        elseif take_max ? (e > best) : (e < best)
            best = e
        end
    end
    return best
end

function csr_truncate_poly(
        p::Poly,
        atom::RawExpression,
        min_exp::Union{Nothing, Rational{Int}},
        max_exp::Union{Nothing, Rational{Int}},
    )::Coeff
    vid = find_var_id(p, atom)
    if iszero(vid)
        min_exp !== nothing && (0 // 1) < min_exp && return CNUM_ZERO
        max_exp !== nothing && (0 // 1) > max_exp && return CNUM_ZERO
        return poly_coeff(p)
    end
    return csr_truncate_in_tier(p, p.scalars, vid, min_exp, max_exp)
end

function csr_truncate_in_tier(
        p::Poly,
        scalars::Vector{E},
        vid::UInt32,
        min_exp::Union{Nothing, Rational{Int}},
        max_exp::Union{Nothing, Rational{Int}},
    )::Coeff where {E <: ExactScalar}
    kept_s = E[]
    kept_off = Int32[Int32(1)]
    kept_ids = UInt32[]
    kept_exps = Rational{Int}[]
    @inbounds for i in eachindex(scalars)
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        e = 0 // 1
        for k in lo:hi
            if p.var_ids[k] == vid
                e = p.exps[k]
                break
            end
        end
        min_exp !== nothing && e < min_exp && continue
        max_exp !== nothing && e > max_exp && continue
        push!(kept_s, scalars[i])
        for k in lo:hi
            push!(kept_ids, p.var_ids[k])
            push!(kept_exps, p.exps[k])
        end
        push!(kept_off, Int32(length(kept_ids) + 1))
    end
    isempty(kept_s) && return CNUM_ZERO
    return from_csr_poly(trim_unused_vars(p.vars, p.var_flags, kept_s, kept_off, kept_ids, kept_exps))
end

function csr_magnitude_poly(p::Poly)::Coeff
    return csr_magnitude_in_tier(p, p.scalars)
end

function csr_magnitude_in_tier(p::Poly, scalars::Vector{E})::Coeff where {E <: ExactScalar}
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
