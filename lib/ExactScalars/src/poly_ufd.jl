# Exact ℤ[i][x₁, …, xₘ] UFD polynomial arithmetic: Gaussian-integer Euclidean GCD,
# canonical primitive parts, sparse degrevlex multivariate exact division, and
# univariate ℚ(i)[x] GCD. All kernels operate strictly below `ExactScalar` arithmetic.

@inline nearest_div(u::BigInt, n::BigInt)::BigInt = fld(2 * u + n, 2 * n)

function gaussian_divrem(a::Complex{BigInt}, b::Complex{BigInt})::Tuple{Complex{BigInt}, Complex{BigInt}}
    br, bi = real(b), imag(b)
    n = br * br + bi * bi
    iszero(n) && throw(DivideError())
    p = a * conj(b)
    q = Complex{BigInt}(nearest_div(real(p), n), nearest_div(imag(p), n))
    return (q, a - q * b)
end

@inline function gaussian_canonical_unit(z::Complex{BigInt})::Complex{BigInt}
    r, i = real(z), imag(z)
    (iszero(r) && iszero(i)) && return Complex{BigInt}(1, 0)
    r > 0 && i >= 0 && return Complex{BigInt}(1, 0)
    r <= 0 && i > 0 && return Complex{BigInt}(0, -1)
    r < 0 && i <= 0 && return Complex{BigInt}(-1, 0)
    return Complex{BigInt}(0, 1)
end

function gaussian_gcd(a::Complex{BigInt}, b::Complex{BigInt})::Complex{BigInt}
    while !iszero(b)
        _, r = gaussian_divrem(a, b)
        a, b = b, r
    end
    return gaussian_canonical_unit(a) * a
end

function poly_primitive_content_typed(
        p::Poly, scalars::Vector{E},
    )::Tuple{BigExactComplex, Poly} where {E <: ExactGaussian}
    n = length(scalars)
    den_lcm = one(BigInt)
    @inbounds for i in 1:n
        d = scalars[i].den
        isone(d) || (den_lcm = lcm(den_lcm, BigInt(d)))
    end
    gints = Vector{Complex{BigInt}}(undef, n)
    g = Complex{BigInt}(0, 0)
    g_is_one = false
    @inbounds for i in 1:n
        s = scalars[i]
        scale = isone(den_lcm) ? one(BigInt) : div(den_lcm, BigInt(s.den))
        ci = Complex{BigInt}(BigInt(s.re) * scale, BigInt(s.im) * scale)
        gints[i] = ci
        if !g_is_one
            g = i == 1 ? gaussian_canonical_unit(ci) * ci : gaussian_gcd(g, ci)
            g_is_one = isone(real(g)) && iszero(imag(g))
        end
    end
    if !g_is_one
        @inbounds for i in 1:n
            gints[i], _ = gaussian_divrem(gints[i], g)
        end
    end
    # Leading term in degrevlex is term n.
    u = gaussian_canonical_unit(gints[n])
    if E === ExactComplex && isone(den_lcm) && g_is_one && isone(real(u)) && iszero(imag(u))
        return (one(BigExactComplex), p)
    end
    big_scalars = Vector{BigExactComplex}(undef, n)
    @inbounds for i in 1:n
        pi = u * gints[i]
        big_scalars[i] = unsafe_gaussian(real(pi), imag(pi), one(BigInt))
    end
    cg = conj(u) * g
    content = normalized(real(cg), imag(cg), den_lcm)
    return (content, downcast_poly(Poly(p.vars, p.var_flags, big_scalars, p.offsets, p.var_ids, p.exps)))
end

"""
    integer_primitive_content(p, scalars) -> (handled, content, primitive)

`Int` version of [`poly_primitive_content`](@ref) for real integer coefficients. `handled` is
`false` for any other input.
"""
function integer_primitive_content(
        p::Poly, scalars::Vector{ExactComplex},
    )::Tuple{Bool, BigExactComplex, Poly}
    all(s -> isone(s.den) && iszero(s.im), scalars) || return (false, one(BigExactComplex), p)
    g = 0
    for s in scalars
        g = gcd(g, s.re)
        isone(g) && break
    end
    scalars[end].re < 0 && (g = -g)
    isone(g) && return (true, one(BigExactComplex), p)
    primitive = ExactComplex[unsafe_gaussian(div(s.re, g), 0, 1) for s in scalars]
    return (
        true, BigExactComplex(g, 0),
        Poly(p.vars, p.var_flags, primitive, p.offsets, p.var_ids, p.exps),
    )
end

"""
    poly_primitive_content(p) -> (content, primitive)

Split `p` into its content and its primitive part with canonical leading unit.
"""
function poly_primitive_content(p::Poly)::Tuple{BigExactComplex, Poly}
    scalars = p.scalars
    if scalars isa Vector{ExactComplex} && !isempty(scalars)
        handled, content, primitive = integer_primitive_content(p, scalars)
        handled && return (content, primitive)
    end
    return poly_primitive_content_typed(p, scalars)
end

"""
    poly_tiered(f, a::Poly, b::Poly, args...)

`f(a, sa, b, sb, args...)`, with `sa` and `sb` the coefficients in one tier, run in the `Int` tier when both polynomials fit, redone in `BigInt` on overflow.
"""
@inline function poly_tiered(f::F, a::Poly, b::Poly, args::Vararg{Any, N}) where {F, N}
    sa, sb = a.scalars, b.scalars
    if sa isa Vector{ExactComplex} && sb isa Vector{ExactComplex}
        try
            return f(a, sa, b, sb, args...)
        catch err
            err isa OverflowError || rethrow()
        end
    end
    return f(
        a, csr_scalars_in_tier(BigExactComplex, sa), b, csr_scalars_in_tier(BigExactComplex, sb), args...,
    )
end

function csr_divide_factors(
        ids_a::Vector{UInt32}, exps_a::Vector{Rational{Int}}, loa::Int, hia::Int,
        ids_b::Vector{UInt32}, exps_b::Vector{Rational{Int}}, lob::Int, hib::Int,
    )::Tuple{Bool, Vector{UInt32}, Vector{Rational{Int}}}
    na, nb = hia - loa + 1, hib - lob + 1
    na < nb && return (false, EMPTY_VAR_IDS, EMPTY_EXPS)
    ids, exps = UInt32[], Rational{Int}[]
    sizehint!(ids, na)
    sizehint!(exps, na)
    ia, ib = loa, lob
    @inbounds while ia <= hia && ib <= hib
        va, vb = ids_a[ia], ids_b[ib]
        if va == vb
            diff = exps_a[ia] - exps_b[ib]
            diff < 0 && return (false, EMPTY_VAR_IDS, EMPTY_EXPS)
            if !iszero(diff)
                push!(ids, va)
                push!(exps, diff)
            end
            ia += 1
            ib += 1
        elseif va < vb
            push!(ids, va)
            push!(exps, exps_a[ia])
            ia += 1
        else
            return (false, EMPTY_VAR_IDS, EMPTY_EXPS)
        end
    end
    ib <= hib && return (false, EMPTY_VAR_IDS, EMPTY_EXPS)
    if ia <= hia
        append!(ids, @view ids_a[ia:hia])
        append!(exps, @view exps_a[ia:hia])
    end
    return (true, ids, exps)
end

const MAX_DIVEXACT_STEPS = 4096

"""
    reindexed(b::Poly, a::Poly) -> Poly

`b` with its variable ids rewritten to the variable table of `a`, or `EMPTY_POLY` when `b` has
a variable that `a` lacks.
"""
function reindexed(b::Poly, a::Poly)::Poly
    vars_identical(a.vars, b.vars) && return b
    map_b = Vector{UInt32}(undef, length(b.vars))
    ia, na_vars = 1, length(a.vars)
    @inbounds for ib in eachindex(b.vars)
        vb = b.vars[ib]
        while ia <= na_vars && atom_less(a.vars[ia], vb)
            ia += 1
        end
        (ia <= na_vars && (a.vars[ia] === vb || isequal(a.vars[ia], vb))) || return EMPTY_POLY
        map_b[ib] = UInt32(ia)
        ia += 1
    end
    ids = UInt32[@inbounds map_b[id] for id in b.var_ids]
    return Poly(a.vars, a.var_flags, b.scalars, b.offsets, ids, b.exps)
end

"""
    poly_divexact(a::Poly, b::Poly) -> Poly

Exact quotient `a / b`, or `EMPTY_POLY` when `b` does not divide `a`.
"""
function poly_divexact(a::Poly, b::Poly)::Poly
    (csr_is_ufd_poly(a) && csr_is_ufd_poly(b)) || return EMPTY_POLY
    isequal(a, b) && return POLY_ONE
    leading_degree(b) <= leading_degree(a) || return EMPTY_POLY
    divisor = reindexed(b, a)
    poly_is_empty(divisor) && return EMPTY_POLY
    nv = length(a.vars)
    width = 1 + degree_bits(leading_degree(a))
    if length(b.scalars) > 1 && (nv + 1) * width <= 128
        return (nv + 1) * width <= 64 ? poly_tiered(packed_divexact, a, divisor, UInt64, width) :
            poly_tiered(packed_divexact, a, divisor, UInt128, width)
    end
    return poly_tiered(poly_divexact_in_tier, a, divisor)
end

function guard_bits(::Type{K}, nv::Int, width::Int)::K where {K}
    bits = zero(K)
    for v in 1:nv
        bits |= one(K) << (v * width - 1)
    end
    return bits
end

"""
    packed_divexact(a, sa, b, sb, K, width) -> Poly

Exact division on packed monomial keys. The top bit of every `width`-bit field is a guard bit,
so one subtraction tests whether a monomial divides another.
"""
function packed_divexact(
        a::Poly, sa::Vector{GaussianRational{T}}, b::Poly, sb::Vector{GaussianRational{T}},
        ::Type{K}, width::Int,
    )::Poly where {T <: Union{Int, BigInt}, K}
    E = GaussianRational{T}
    nv = length(a.vars)
    rem_keys, keys_b = packed_monomials(K, a, ID_MAP, nv, width), packed_monomials(K, b, ID_MAP, nv, width)
    rem = copy(sa)
    guard = guard_bits(K, nv, width)
    low = (one(K) << (nv * width)) - one(K)
    exponents(key::K) = (zero(K) - key) & low
    divides(small::K, large::K) = large >= small &&
        ((exponents(large) | guard) - exponents(small)) & guard == guard
    lead_key, inv_lead = keys_b[end], inv(sb[end])
    divides(keys_b[1], rem_keys[1]) || return EMPTY_POLY
    quo_keys, quo = K[], E[]
    tail_keys, tail = K[], E[]
    while !isempty(rem)
        top = rem_keys[end]
        divides(lead_key, top) || return EMPTY_POLY
        qk, q = top - lead_key, rem[end] * inv_lead
        push!(quo_keys, qk)
        push!(quo, q)
        pop!(rem_keys)
        pop!(rem)
        start = searchsortedfirst(rem_keys, qk + keys_b[1])
        subtract_multiple!(tail_keys, tail, rem_keys, rem, start, keys_b, sb, qk, -q)
        resize!(rem_keys, start - 1)
        resize!(rem, start - 1)
        append!(rem_keys, tail_keys)
        append!(rem, tail)
    end
    p = packed_poly(quo_keys, quo, length(quo):-1:1, a.vars, a.var_flags, width)
    return downcast_poly(trim_unused_vars(p.vars, p.var_flags, p.scalars::Vector{E}, p.offsets, p.var_ids, p.exps))
end

"""
    subtract_multiple!(out_keys, out, keys, scalars, start, keys_b, sb, shift, factor)

Merge `keys[start:end]` with every term but the last of `b` times `factor` and monomial
`shift` into the reused buffers `out_keys` and `out`.
"""
function subtract_multiple!(
        out_keys::Vector{K}, out::Vector{GaussianRational{T}},
        keys::Vector{K}, scalars::Vector{GaussianRational{T}}, start::Int,
        keys_b::Vector{K}, sb::Vector{GaussianRational{T}}, shift::K, factor::GaussianRational{T},
    )::Nothing where {K, T <: Union{Int, BigInt}}
    empty!(out_keys)
    empty!(out)
    ia, ib, na, nb = start, 1, length(keys), length(sb) - 1
    @inbounds while ia <= na || ib <= nb
        if ib > nb || (ia <= na && keys[ia] < keys_b[ib] + shift)
            push!(out_keys, keys[ia])
            push!(out, scalars[ia])
            ia += 1
            continue
        end
        key, v = keys_b[ib] + shift, factor * sb[ib]
        ib += 1
        if ia <= na && keys[ia] == key
            v += scalars[ia]
            ia += 1
            iszero(v) && continue
        end
        push!(out_keys, key)
        push!(out, v)
    end
    return nothing
end

function poly_divexact_in_tier(
        a::Poly, a_s::Vector{GaussianRational{T}}, b::Poly, b_s::Vector{GaussianRational{T}},
    )::Poly where {T <: Union{Int, BigInt}}
    E = GaussianRational{T}
    na, nb = length(a_s), length(b_s)
    if nb == 1
        inv_bs = inv(b_s[1])
        lob, hib = Int(b.offsets[1]), Int(b.offsets[2]) - 1
        out_s, out_off = E[], Int32[Int32(1)]
        out_ids, out_exps = UInt32[], Rational{Int}[]
        sizehint!(out_s, na)
        sizehint!(out_off, na + 1)
        @inbounds for i in 1:na
            loa, hia = Int(a.offsets[i]), Int(a.offsets[i + 1]) - 1
            ok, qids, qexps = csr_divide_factors(a.var_ids, a.exps, loa, hia, b.var_ids, b.exps, lob, hib)
            ok || return EMPTY_POLY
            push_csr_term!(
                out_s, out_off, out_ids, out_exps, a_s[i] * inv_bs,
                qids, qexps, 1, length(qids), ID_MAP,
            )
        end
        return downcast_poly(trim_unused_vars(a.vars, a.var_flags, out_s, out_off, out_ids, out_exps))
    end
    lob_lt, hib_lt = Int(b.offsets[nb]), Int(b.offsets[nb + 1]) - 1
    deg_b = csr_term_degree(b.exps, lob_lt, hib_lt)
    csr_term_degree(a.exps, Int(a.offsets[na]), Int(a.offsets[na + 1]) - 1) < deg_b && return EMPTY_POLY
    inv_lt_b = inv(b_s[nb])
    r_s, r_off, r_ids, r_exps = a_s, a.offsets, a.var_ids, a.exps
    q_s, q_keys = E[], CsrMonomialKey[]
    steps = 0
    while !isempty(r_s)
        steps += 1
        steps > MAX_DIVEXACT_STEPS && return EMPTY_POLY
        nr = length(r_s)
        lor, hir = Int(@inbounds r_off[nr]), Int(@inbounds r_off[nr + 1]) - 1
        csr_term_degree(r_exps, lor, hir) < deg_b && return EMPTY_POLY
        ok, q_ids, q_exps = csr_divide_factors(r_ids, r_exps, lor, hir, b.var_ids, b.exps, lob_lt, hib_lt)
        ok || return EMPTY_POLY
        q_sc = (@inbounds r_s[nr]) * inv_lt_b
        push!(q_s, q_sc)
        push!(q_keys, isempty(q_ids) ? EMPTY_CSR_KEY : CsrMonomialKey(q_ids, q_exps))
        neg_q_sc = -q_sc
        # degrevlex is multiplicative, so multiplying sorted `b` by `-q_term` preserves order.
        sub_s = Vector{E}(undef, nb)
        sub_off = Vector{Int32}(undef, nb + 1)
        sub_ids, sub_exps = UInt32[], Rational{Int}[]
        sizehint!(sub_ids, length(b.var_ids) + nb * length(q_ids))
        sizehint!(sub_exps, length(b.exps) + nb * length(q_exps))
        @inbounds for j in 1:nb
            sub_s[j] = neg_q_sc * b_s[j]
            sub_off[j] = Int32(length(sub_ids) + 1)
            csr_append_merged_factors!(
                sub_ids, sub_exps, q_ids, q_exps, 1, length(q_ids), ID_MAP,
                b.var_ids, b.exps, Int(b.offsets[j]), Int(b.offsets[j + 1]) - 1, ID_MAP,
            )
        end
        @inbounds sub_off[nb + 1] = Int32(length(sub_ids) + 1)
        r_s, r_off, r_ids, r_exps, _ = csr_merge_sorted_terms(
            E, r_s, r_off, r_ids, r_exps, ID_MAP,
            sub_s, sub_off, sub_ids, sub_exps, ID_MAP,
        )
    end
    # Quotient terms were emitted in strictly descending degrevlex order; reverse into canonical order.
    return downcast_poly(csr_pack_ordered_poly(a.vars, a.var_flags, q_keys, q_s, true))
end

is_univariate(p::Poly)::Bool = length(p.vars) == 1 && csr_is_ufd_poly(p)

function poly_to_dense_uni(p::Poly, scalars::Vector{E})::Vector{E} where {E <: ExactGaussian}
    n = length(scalars)
    n == 0 && return E[]
    max_d = 0
    @inbounds for i in 1:n
        lo = Int(p.offsets[i])
        lo < Int(p.offsets[i + 1]) && (max_d = max(max_d, Int(numerator(p.exps[lo]))))
    end
    coeffs = fill(zero(E), max_d + 1)
    @inbounds for i in 1:n
        lo = Int(p.offsets[i])
        d = lo == Int(p.offsets[i + 1]) ? 0 : Int(numerator(p.exps[lo]))
        coeffs[d + 1] += scalars[i]
    end
    return uni_trim!(coeffs)
end

function uni_trim!(c::Vector{T})::Vector{T} where {T <: Union{ExactGaussian, ExactScalar}}
    n = length(c)
    @inbounds while n > 0 && iszero(c[n])
        n -= 1
    end
    resize!(c, n)
    return c
end

function uni_monic!(c::Vector{T})::Vector{T} where {T <: Union{ExactGaussian, ExactScalar}}
    uni_trim!(c)
    isempty(c) && return c
    inv_lead = inv(c[end])
    @inbounds for i in eachindex(c)
        c[i] = c[i] * inv_lead
    end
    return c
end

function dense_uni_to_poly(c::Vector{E}, var::RawExpression)::Poly where {E <: ExactGaussian}
    scalars, offsets = E[], Int32[Int32(1)]
    var_ids, exps = UInt32[], Rational{Int}[]
    @inbounds for i in eachindex(c)
        s = c[i]
        iszero(s) && continue
        push!(scalars, s)
        if i > 1
            push!(var_ids, UInt32(1))
            push!(exps, (i - 1) // 1)
        end
        push!(offsets, Int32(length(exps) + 1))
    end
    isempty(scalars) && return EMPTY_POLY
    isempty(var_ids) && return downcast_poly(constant_poly(scalars[1]))
    return downcast_poly(
        Poly(RawExpression[var], UInt8[atom_flags(var)], scalars, offsets, var_ids, exps),
    )
end

function uni_divmod(
        a::Vector{T}, b::Vector{T},
    )::Tuple{Vector{T}, Vector{T}} where {T <: Union{ExactGaussian, ExactScalar}}
    isempty(b) && throw(DivideError())
    rem = uni_trim!(copy(a))
    db = length(b) - 1
    length(rem) - 1 < db && return (T[], rem)
    inv_lb = inv(b[end])
    q = fill(zero(T), length(rem) - db)
    while length(rem) > db
        shift = length(rem) - db - 1
        coeff = pop!(rem) * inv_lb
        q[shift + 1] = coeff
        @inbounds for j in 1:db
            rem[shift + j] = rem[shift + j] - coeff * b[j]
        end
        uni_trim!(rem)
    end
    return (uni_trim!(q), rem)
end

function uni_gcd(
        a::Vector{T}, b::Vector{T},
    )::Vector{T} where {T <: Union{ExactGaussian, ExactScalar}}
    u, v = uni_trim!(copy(a)), uni_trim!(copy(b))
    while !isempty(v)
        _, r = uni_divmod(u, v)
        u, v = v, r
    end
    return uni_monic!(u)
end

poly_gcd_univariate_in_tier(
    a::Poly, sa::Vector{E}, b::Poly, sb::Vector{E}, var::RawExpression,
) where {E <: ExactGaussian} =
    dense_uni_to_poly(uni_gcd(poly_to_dense_uni(a, sa), poly_to_dense_uni(b, sb)), var)

function poly_gcd_univariate(a::Poly, b::Poly, var::RawExpression)::Poly
    gp = poly_tiered(poly_gcd_univariate_in_tier, a, b, var)
    return poly_is_empty(gp) ? gp : poly_primitive_content(gp)[2]
end
