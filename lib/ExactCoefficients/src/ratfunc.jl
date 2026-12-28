# First-class partially-factored rational functions `RatFunc(num, den)` over ℤ[i][x₁, …, xₘ]
# with factorwise O(k) LCM addition, exact polynomial cancellation, and univariate/parametric
# partial fraction decomposition.

const DenFactors = Vector{Pair{Poly, Int}}
const EMPTY_POLY = Poly(Monomial{ExactComplex}[])
const POLY_ONE = Poly(Monomial{ExactComplex}[constant_term(ExactComplex, EXACT_ONE)])

function coeff_as_poly(c::Coeff)::Poly
    t = c.tail
    t isa Poly && return t
    if t isa Native
        s = native_scalar(c)
        iszero(s) && return EMPTY_POLY
        return Poly(Monomial{ExactComplex}[constant_term(ExactComplex, s)])
    end
    throw(ArgumentError("expected Native or Poly Coeff, got `$c`"))
end

function poly_mul_exact(a::Poly, b::Poly)::Poly
    res = csr_poly_mul(a, b)
    return coeff_as_poly(res)
end

function poly_pow_exact(p::Poly, n::Int)::Poly
    n == 1 && return p
    n == 0 && return POLY_ONE
    result = POLY_ONE
    base = p
    k = n
    while k > 0
        isodd(k) && (result = poly_mul_exact(result, base))
        k >>= 1
        k > 0 && (base = poly_mul_exact(base, base))
    end
    return result
end

function den_product_poly(den::DenFactors)::Poly
    acc = POLY_ONE
    for (f, e) in den
        acc = poly_mul_exact(acc, poly_pow_exact(f, e))
    end
    return acc
end

function sort_merge_den!(den::DenFactors)::DenFactors
    filter!(p -> p.second > 0, den)
    isempty(den) && return den
    sort!(den; lt = (a, b) -> poly_isless(a.first, b.first))
    w = 1
    @inbounds for i in 2:length(den)
        if isequal(den[w].first, den[i].first)
            den[w] = den[w].first => (den[w].second + den[i].second)
        else
            w += 1
            den[w] = den[i]
        end
    end
    resize!(den, w)
    return den
end

function refine_den_coprime!(den::DenFactors)::Tuple{BigExactComplex, DenFactors}
    sort_merge_den!(den)
    scale = one(BigExactComplex)
    changed = true
    passes = 0
    while changed && passes < 8
        changed = false
        passes += 1
        n = length(den)
        for i in 1:n
            fi, ei = den[i]
            ei <= 0 && continue
            for j in (i + 1):n
                fj, ej = den[j]
                ej <= 0 && continue
                # Check direct multivariate divisibility in both directions.
                qji = poly_divexact(fj, fi)
                if qji !== nothing
                    c_q, prim_q = poly_primitive_content(qji)
                    scale = scale * (c_q^ej)
                    den[i] = fi => (ei + ej)
                    if is_constant_poly(prim_q)
                        den[j] = fj => 0
                    else
                        den[j] = prim_q => ej
                    end
                    changed = true
                    break
                end
                qij = poly_divexact(fi, fj)
                if qij !== nothing
                    c_q, prim_q = poly_primitive_content(qij)
                    scale = scale * (c_q^ei)
                    den[j] = fj => (ej + ei)
                    if is_constant_poly(prim_q)
                        den[i] = fi => 0
                    else
                        den[i] = prim_q => ei
                    end
                    changed = true
                    break
                end
                # Check univariate common factor when both share a single variable.
                oki, vi = single_ufd_var(fi)
                okj, vj = single_ufd_var(fj)
                if oki && okj && vi !== nothing && vi === vj
                    g = poly_gcd_univariate(fi, fj, vi)
                    if !is_constant_poly(g)
                        qi = poly_divexact(fi, g)
                        qj = poly_divexact(fj, g)
                        if qi !== nothing && qj !== nothing
                            ci, pi = poly_primitive_content(qi)
                            cj, pj = poly_primitive_content(qj)
                            scale = scale * (ci^ei) * (cj^ej)
                            den[i] = is_constant_poly(pi) ? (fi => 0) : (pi => ei)
                            den[j] = is_constant_poly(pj) ? (fj => 0) : (pj => ej)
                            push!(den, g => (ei + ej))
                            changed = true
                            break
                        end
                    end
                end
            end
            changed && break
        end
        changed && sort_merge_den!(den)
    end
    return (scale, den)
end

function split_nonufd_monomial(
        m::Monomial{BigExactComplex},
    )::Tuple{MonomialKey, Monomial{BigExactComplex}}
    non_syms = RawExpression[]
    non_exps = Rational{Int}[]
    ufd_syms = RawExpression[]
    ufd_exps = Rational{Int}[]
    @inbounds for i in eachindex(m.syms)
        s = m.syms[i]
        e = m.exps[i]
        if is_radical_atom(s) || is_phase(s) || !isone(denominator(e)) || numerator(e) < 0
            push!(non_syms, s)
            push!(non_exps, e)
        else
            push!(ufd_syms, s)
            push!(ufd_exps, e)
        end
    end
    return (MonomialKey(non_syms, non_exps), Monomial{BigExactComplex}(monomial_scalar(m), ufd_syms, ufd_exps))
end

function poly_divexact_by_ufd(num::Poly, f::Poly)::Union{Nothing, Poly}
    is_ufd_poly(f) || return nothing
    is_ufd_poly(num) && return poly_divexact(num, f)
    csr_has_float(num) && return nothing
    # Group numerator terms by their non-UFD cofactor signature (phases, radicals, negative powers).
    groups = Dict{MonomialKey, Vector{Monomial{BigExactComplex}}}()
    keys_order = MonomialKey[]
    for m in poly_to_terms(BigExactComplex, num)
        k, ufd_m = split_nonufd_monomial(m)
        bucket = get(groups, k, nothing)
        if bucket === nothing
            groups[k] = Monomial{BigExactComplex}[ufd_m]
            push!(keys_order, k)
        else
            push!(bucket, ufd_m)
        end
    end
    f_big = poly_to_terms(BigExactComplex, f)
    out = Monomial{BigExactComplex}[]
    for k in keys_order
        bucket = canonical_terms!(groups[k])
        q = poly_divexact_terms(bucket, f_big)
        q === nothing && return nothing
        if isempty(k.syms)
            append!(out, q)
        else
            cofactor = Monomial{BigExactComplex}(one(BigExactComplex), k.syms, k.exps)
            for qm in q
                push!(out, term_mul(qm, cofactor))
            end
        end
    end
    return downcast_poly(canonical_terms!(out))
end

function cancel_ratfunc(num::Poly, den::DenFactors)::Tuple{Poly, DenFactors}
    poly_is_empty(num) && return (num, DenFactors())
    scale, den = refine_den_coprime!(den)
    if !isone(scale)
        inv_scale = inv(scale)
        num = coeff_as_poly(csr_poly_scale(num, inv_scale))
        poly_is_empty(num) && return (num, DenFactors())
    end
    changed = true
    passes = 0
    while changed && passes < 8
        changed = false
        passes += 1
        i = 1
        while i <= length(den)
            f, e = den[i]
            while e > 0
                q = poly_divexact_by_ufd(num, f)
                q === nothing && break
                num = q
                e -= 1
                poly_is_empty(num) && return (num, DenFactors())
            end
            if e != den[i].second
                den[i] = f => e
                changed = true
            end
            if e > 0 && is_ufd_poly(num)
                okn, vn = single_ufd_var(num)
                okf, vf = single_ufd_var(f)
                if okn && okf && vn !== nothing && vn === vf
                    g = poly_gcd_univariate(num, f, vn)
                    if !is_constant_poly(g)
                        qn = poly_divexact(num, g)
                        qf = poly_divexact(f, g)
                        if qn !== nothing && qf !== nothing
                            cf, pf = poly_primitive_content(qf)
                            num = qn
                            if !isone(cf)
                                num = coeff_as_poly(csr_poly_scale(num, inv(cf)^e))
                                poly_is_empty(num) && return (num, DenFactors())
                            end
                            den[i] = is_constant_poly(pf) ? (f => 0) : (pf => e)
                            if e > 1
                                push!(den, g => (e - 1))
                            end
                            changed = true
                            break
                        end
                    end
                end
            end
            i += 1
        end
        changed && sort_merge_den!(den)
    end
    sort_merge_den!(den)
    return (num, den)
end

function ratfunc_build(num::Poly, den::DenFactors)::Coeff
    poly_is_empty(num) && return CNUM_ZERO
    isempty(den) && return from_csr_poly(num)
    cnum_p, cden = cancel_ratfunc(num, den)
    poly_is_empty(cnum_p) && return CNUM_ZERO
    isempty(cden) && return from_csr_poly(cnum_p)
    return ratfunc_coeff(RatFunc(cnum_p, cden))
end

function extract_ufd_denominator(p::Poly)::Tuple{Bool, Coeff, Poly}
    csr_has_float(p) && return (false, CNUM_ONE, p)
    nv = length(p.vars)
    n = length(p.scalars)
    min_exp = fill(0 // 1, nv)
    counts = zeros(Int, nv)
    @inbounds for i in 1:n
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        for k in lo:hi
            vid = Int(p.var_ids[k])
            e = p.exps[k]
            counts[vid] += 1
            if counts[vid] == 1 || e < min_exp[vid]
                min_exp[vid] = e
            end
        end
    end
    shift_syms = RawExpression[]
    shift_exps = Rational{Int}[]
    @inbounds for vid in 1:nv
        e = min_exp[vid]
        if counts[vid] == n
            iszero(e) && continue
            push!(shift_syms, p.vars[vid])
            push!(shift_exps, e)
        elseif e < 0 && isone(denominator(e)) && iszero(p.var_flags[vid] & (VAR_PHASE | VAR_RADICAL))
            push!(shift_syms, p.vars[vid])
            push!(shift_exps, e)
        end
    end
    rem_poly = if isempty(shift_syms)
        p
    else
        inv_common = tiered(monomial_terms, EXACT_ONE, copy(shift_syms), -shift_exps)
        coeff_as_poly(csr_poly_mul(p, inv_common.tail::Poly))
    end
    is_ufd_poly(rem_poly) || return (false, CNUM_ONE, p)
    poly_nterms(rem_poly) >= 2 || return (false, CNUM_ONE, p)
    content, prim = poly_primitive_content(rem_poly)
    inv_content = inv(content)
    inv_prefactor = if isempty(shift_syms)
        scalar_coeff(inv_content)
    else
        tiered(monomial_terms, inv_content, shift_syms, -shift_exps)
    end
    return (true, inv_prefactor, prim)
end

function ratfunc_neg(r::RatFunc)::Coeff
    return ratfunc_coeff(RatFunc(csr_poly_neg(r.num), r.den))
end

function ratfunc_scale_native(r::RatFunc, c::Coeff)::Coeff
    iszero(c) && return CNUM_ZERO
    scaled = poly_scale_native(r.num, c)
    iszero(scaled) && return CNUM_ZERO
    return ratfunc_coeff(RatFunc(coeff_as_poly(scaled), r.den))
end

function ratfunc_mul_poly(r::RatFunc, p::Poly)::Coeff
    num_c = csr_poly_mul(r.num, p)
    iszero(num_c) && return CNUM_ZERO
    return ratfunc_build(coeff_as_poly(num_c), copy(r.den))
end

function ratfunc_mul(a::RatFunc, b::RatFunc)::Coeff
    num_c = csr_poly_mul(a.num, b.num)
    iszero(num_c) && return CNUM_ZERO
    num = coeff_as_poly(num_c)
    den = DenFactors(undef, length(a.den) + length(b.den))
    @inbounds for i in eachindex(a.den)
        den[i] = a.den[i]
    end
    na = length(a.den)
    @inbounds for j in eachindex(b.den)
        den[na + j] = b.den[j]
    end
    return ratfunc_build(num, den)
end

function ratfunc_add_poly(r::RatFunc, p::Poly)::Coeff
    dp = den_product_poly(r.den)
    prod_p = poly_mul_exact(p, dp)
    poly_is_empty(prod_p) && return ratfunc_coeff(r)
    num_c = csr_poly_add(r.num, prod_p)
    iszero(num_c) && return CNUM_ZERO
    return ratfunc_build(coeff_as_poly(num_c), copy(r.den))
end

function ratfunc_add_native(r::RatFunc, c::Coeff)::Coeff
    iszero(c) && return ratfunc_coeff(r)
    dp = den_product_poly(r.den)
    prod_p = poly_scale_native(dp, c)
    iszero(prod_p) && return ratfunc_coeff(r)
    num_c = csr_poly_add(r.num, coeff_as_poly(prod_p))
    iszero(num_c) && return CNUM_ZERO
    return ratfunc_build(coeff_as_poly(num_c), copy(r.den))
end

function ratfunc_add(a::RatFunc, b::RatFunc)::Coeff
    # Factorwise O(k) merge to compute LCM denominator and minimal cofactors.
    da, db = a.den, b.den
    na, nb = length(da), length(db)
    ia, ib = 1, 1
    lcm_den = DenFactors()
    sizehint!(lcm_den, na + nb)
    mul_a = DenFactors()
    mul_b = DenFactors()
    @inbounds while ia <= na || ib <= nb
        if ib > nb || (ia <= na && poly_isless(da[ia].first, db[ib].first))
            push!(lcm_den, da[ia])
            push!(mul_b, da[ia])
            ia += 1
        elseif ia > na || poly_isless(db[ib].first, da[ia].first)
            push!(lcm_den, db[ib])
            push!(mul_a, db[ib])
            ib += 1
        else
            f = da[ia].first
            ea, eb = da[ia].second, db[ib].second
            if ea >= eb
                push!(lcm_den, f => ea)
                ea > eb && push!(mul_b, f => (ea - eb))
            else
                push!(lcm_den, f => eb)
                push!(mul_a, f => (eb - ea))
            end
            ia += 1
            ib += 1
        end
    end
    term_a = isempty(mul_a) ? a.num : poly_mul_exact(a.num, den_product_poly(mul_a))
    term_b = isempty(mul_b) ? b.num : poly_mul_exact(b.num, den_product_poly(mul_b))
    if poly_is_empty(term_a) && poly_is_empty(term_b)
        return CNUM_ZERO
    elseif poly_is_empty(term_a)
        return ratfunc_build(term_b, lcm_den)
    elseif poly_is_empty(term_b)
        return ratfunc_build(term_a, lcm_den)
    end
    num_c = csr_poly_add(term_a, term_b)
    iszero(num_c) && return CNUM_ZERO
    return ratfunc_build(coeff_as_poly(num_c), lcm_den)
end

function ratfunc_inv(r::RatFunc)::Coeff
    dp = den_product_poly(r.den)
    if is_constant_poly(r.num)
        inv_s = inv_poly_constant(r.num)
        return poly_or_native_mul(inv_s, poly_coeff(dp))
    elseif poly_nterms(r.num) == 1
        inv_m = csr_inv_monomial(r.num)
        return poly_or_native_mul(inv_m, poly_coeff(dp))
    end
    ok, inv_pref, prim = extract_ufd_denominator(r.num)
    if ok
        num = coeff_as_poly(poly_or_native_mul(inv_pref, poly_coeff(dp)))
        return ratfunc_build(num, DenFactors([prim => 1]))
    end
    rat = try_rationalize_radical(r.num)
    rat !== nothing && return poly_or_native_mul(rat, poly_coeff(dp))
    return raw_leaf(normalize_phase(poly_to_raw(dp) / poly_to_raw(r.num)), ratfunc_is_real(r))
end

function inv_poly_constant(p::Poly)::Coeff
    s = poly_constant_scalar(p)
    s isa ComplexF64 && return native(inv(s))
    return scalar_coeff(inv(as_tier(BigExactComplex, s)))
end

function ratfunc_div_poly(a::Coeff, b::Poly)::Union{Nothing, Coeff}
    ok, inv_pref, prim = extract_ufd_denominator(b)
    ok || return nothing
    ta = coeff_tail(a)
    if ta isa Native
        iszero(native_scalar(a)) && return CNUM_ZERO
        num = coeff_as_poly(poly_or_native_mul(a, inv_pref))
        return ratfunc_build(num, DenFactors([prim => 1]))
    elseif ta isa Poly
        num = coeff_as_poly(poly_or_native_mul(a, inv_pref))
        return ratfunc_build(num, DenFactors([prim => 1]))
    elseif ta isa RatFunc
        num = coeff_as_poly(poly_or_native_mul(poly_coeff(ta.num), inv_pref))
        den = copy(ta.den)
        push!(den, prim => 1)
        return ratfunc_build(num, den)
    end
    return nothing
end

function ratfunc_div(a::Coeff, b::RatFunc)::Coeff
    iszero(a) && return CNUM_ZERO
    ta = coeff_tail(a)
    if is_constant_poly(b.num)
        inv_s = inv_poly_constant(b.num)
        inv_b = poly_or_native_mul(inv_s, poly_coeff(den_product_poly(b.den)))
        ta isa RatFunc && return ratfunc_mul_poly(ta, coeff_as_poly(inv_b))
        ta isa RawSymbolicCoeff && return a * inv_b
        return poly_or_native_mul(a, inv_b)
    elseif poly_nterms(b.num) == 1
        inv_m = csr_inv_monomial(b.num)
        inv_b = poly_or_native_mul(inv_m, poly_coeff(den_product_poly(b.den)))
        ta isa RatFunc && return ratfunc_mul_poly(ta, coeff_as_poly(inv_b))
        ta isa RawSymbolicCoeff && return a * inv_b
        return poly_or_native_mul(a, inv_b)
    end
    ok, inv_pref, prim = extract_ufd_denominator(b.num)
    if ok
        dp = den_product_poly(b.den)
        if ta isa RatFunc
            num = coeff_as_poly(poly_or_native_mul(poly_coeff(poly_mul_exact(ta.num, dp)), inv_pref))
            den = copy(ta.den)
            push!(den, prim => 1)
            return ratfunc_build(num, den)
        elseif ta isa Poly || ta isa Native
            num = coeff_as_poly(poly_or_native_mul(poly_or_native_mul(a, inv_pref), poly_coeff(dp)))
            return ratfunc_build(num, DenFactors([prim => 1]))
        end
    end
    return raw_leaf(normalize_phase(raw_binary(/, a, ratfunc_coeff(b))), cnum_is_real(a) && ratfunc_is_real(b))
end

function ratfunc_pow(r::RatFunc, n::Int)::Coeff
    n == 0 && return CNUM_ONE
    n == 1 && return ratfunc_coeff(r)
    if n < 0
        inv_r = ratfunc_inv(r)
        return pow_cnum_integer(inv_r, -n)
    end
    num = poly_pow_exact(r.num, n)
    poly_is_empty(num) && return CNUM_ZERO
    den = DenFactors(undef, length(r.den))
    @inbounds for i in eachindex(r.den)
        e_new, ov = Base.mul_with_overflow(r.den[i].second, n)
        ov && throw(OverflowError("rational function denominator multiplicity overflow"))
        den[i] = r.den[i].first => e_new
    end
    return ratfunc_coeff(RatFunc(num, den))
end

function ratfunc_conj(r::RatFunc)::Coeff
    conj_num = conj_poly(r.num)
    is_raw_coeff(conj_num) &&
        return raw_leaf(normalize_phase(raw_conj(ratfunc_to_raw(r))), ratfunc_is_real(r))
    scale = one(BigExactComplex)
    den = DenFactors(undef, length(r.den))
    @inbounds for i in eachindex(r.den)
        f, e = r.den[i]
        cf = conj_poly(f)
        cf.tail isa Poly ||
            return raw_leaf(normalize_phase(raw_conj(ratfunc_to_raw(r))), ratfunc_is_real(r))
        c_f, prim_f = poly_primitive_content(cf.tail::Poly)
        scale = scale * (c_f^e)
        den[i] = prim_f => e
    end
    num_c = isone(scale) ? conj_num : poly_or_native_mul(conj_num, scalar_coeff(inv(scale)))
    return ratfunc_build(coeff_as_poly(num_c), den)
end

function den_is_self_conjugate(den::DenFactors)::Bool
    scale = one(BigExactComplex)
    for (f, e) in den
        poly_is_real(f) && continue
        cf = conj_poly(f)
        cf.tail isa Poly || return false
        c_f, prim_f = poly_primitive_content(cf.tail::Poly)
        found = false
        for (g, eg) in den
            if eg == e && isequal(g, prim_f)
                found = true
                break
            end
        end
        found || return false
        scale = scale * (c_f^e)
    end
    return iszero(scale.im) && scale.re > 0
end

function ratfunc_is_real(r::RatFunc)::Bool
    poly_is_real(r.num) || return false
    all(p -> poly_is_real(p.first), r.den) && return true
    return den_is_self_conjugate(r.den)
end

function ratfunc_has_complex_atom(r::RatFunc)::Bool
    return has_complex_atom(r.num) || any(p -> has_complex_atom(p.first), r.den)
end

function den_to_raw(den::DenFactors)::RawExpression
    acc::Union{Nothing, RawExpression} = nothing
    for (f, e) in den
        fr = poly_to_raw(f)
        factor = e == 1 ? fr : fr^e
        acc = acc === nothing ? factor : acc * factor
    end
    return acc === nothing ? RAW_ONE : acc
end

ratfunc_to_raw(r::RatFunc)::RawExpression = poly_to_raw(r.num) / den_to_raw(r.den)

function den_to_num(den::DenFactors)
    acc = Complex(NUM_ONE, NUM_ZERO)
    for (f, e) in den
        fn = poly_to_num(f)
        acc = acc * (e == 1 ? fn : fn^e)
    end
    return acc
end

function den_to_real_num(den::DenFactors)::Num
    acc = NUM_ONE
    for (f, e) in den
        fn = poly_part(f, false)
        acc = acc * (e == 1 ? fn : fn^e)
    end
    return acc
end

function ratfunc_to_num(r::RatFunc)
    if all(p -> poly_is_real(p.first), r.den)
        d = den_to_real_num(r.den)
        n = poly_to_num(r.num)
        re = iszero_num(real(n)) ? NUM_ZERO : real(n) / d
        im_ = iszero_num(imag(n)) ? NUM_ZERO : imag(n) / d
        return Complex(re, im_)
    end
    return poly_to_num(r.num) / den_to_num(r.den)
end

function ratfunc_part(r::RatFunc, imaginary::Bool)::Num
    if all(p -> poly_is_real(p.first), r.den)
        part = poly_part(r.num, imaginary)
        return iszero_num(part) ? NUM_ZERO : part / den_to_real_num(r.den)
    end
    c = ratfunc_to_num(r)
    return imaginary ? imag(c) : real(c)
end

const HASH_MOD_P = Int64(2147483647) # 2^31 - 1, prime ≡ 3 (mod 4) so 𝔽_P[i] is a field.

@inline fp_mod(x::Int64)::Int64 = mod(x, HASH_MOD_P)
@inline fp_mod(x::BigInt)::Int64 = Int64(mod(x, HASH_MOD_P))
@inline fp_add(a::Int64, b::Int64)::Int64 = (s = a + b; s >= HASH_MOD_P ? s - HASH_MOD_P : s)
@inline fp_sub(a::Int64, b::Int64)::Int64 = (s = a - b; s < 0 ? s + HASH_MOD_P : s)
@inline fp_mul(a::Int64, b::Int64)::Int64 = mod(a * b, HASH_MOD_P)

@inline function fp2_mul(a::Tuple{Int64, Int64}, b::Tuple{Int64, Int64})::Tuple{Int64, Int64}
    re = fp_sub(fp_mul(a[1], b[1]), fp_mul(a[2], b[2]))
    im_ = fp_add(fp_mul(a[1], b[2]), fp_mul(a[2], b[1]))
    return (re, im_)
end

@inline function fp2_add(a::Tuple{Int64, Int64}, b::Tuple{Int64, Int64})::Tuple{Int64, Int64}
    return (fp_add(a[1], b[1]), fp_add(a[2], b[2]))
end

function fp2_pow(base::Tuple{Int64, Int64}, e::Int)::Tuple{Int64, Int64}
    e == 0 && return (Int64(1), Int64(0))
    e == 1 && return base
    res = (Int64(1), Int64(0))
    b = base
    k = e
    while k > 0
        isodd(k) && (res = fp2_mul(res, b))
        k >>= 1
        k > 0 && (b = fp2_mul(b, b))
    end
    return res
end

function fp2_inv(a::Tuple{Int64, Int64})::Tuple{Bool, Tuple{Int64, Int64}}
    norm = fp_add(fp_mul(a[1], a[1]), fp_mul(a[2], a[2]))
    iszero(norm) && return (false, (Int64(0), Int64(0)))
    inv_n = invmod(norm, HASH_MOD_P)
    return (true, (fp_mul(a[1], inv_n), fp_mul(fp_sub(Int64(0), a[2]), inv_n)))
end

function fp2_scalar(z::GaussianRational)::Tuple{Bool, Tuple{Int64, Int64}}
    d = fp_mod(z.den)
    iszero(d) && return (false, (Int64(0), Int64(0)))
    inv_d = invmod(d, HASH_MOD_P)
    return (true, (fp_mul(fp_mod(z.re), inv_d), fp_mul(fp_mod(z.im), inv_d)))
end

function fp_float_mod(x::Float64)::Tuple{Bool, Int64}
    isfinite(x) || return (false, Int64(0))
    iszero(x) && return (true, Int64(0))
    q = Rational{BigInt}(x)
    d = fp_mod(denominator(q))
    iszero(d) && return (false, Int64(0))
    return (true, fp_mul(fp_mod(numerator(q)), invmod(d, HASH_MOD_P)))
end

function fp2_scalar(z::ComplexF64)::Tuple{Bool, Tuple{Int64, Int64}}
    ok_re, re = fp_float_mod(real(z))
    ok_re || return (false, (Int64(0), Int64(0)))
    ok_im, im_ = fp_float_mod(imag(z))
    ok_im || return (false, (Int64(0), Int64(0)))
    return (true, (re, im_))
end

function fp_atom_point(s::RawExpression, shift::Int64)::Int64
    base = Int64(mod(hash(s, UInt(0x9e3779b97f4a7c15)), UInt(HASH_MOD_P - 1))) + Int64(1)
    v = fp_add(base, shift)
    return iszero(v) ? Int64(1) : v
end

function fp2_eval_poly(p::Poly, shift::Int64)::Tuple{Bool, Tuple{Int64, Int64}}
    return fp2_eval_poly_typed(p, p.scalars, shift)
end

function fp2_eval_poly_typed(
        p::Poly, scalars::Vector{E}, shift::Int64,
    )::Tuple{Bool, Tuple{Int64, Int64}} where {E <: ExactScalar}
    acc = (Int64(0), Int64(0))
    nv = length(p.vars)
    pts = Vector{Int64}(undef, nv)
    @inbounds for v in 1:nv
        pts[v] = fp_atom_point(p.vars[v], shift)
    end
    @inbounds for i in eachindex(scalars)
        ok, term = fp2_scalar(unpack_scalar(scalars[i]))
        ok || return (false, (Int64(0), Int64(0)))
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        for k in lo:hi
            vid = p.var_ids[k]
            e = p.exps[k]
            q = fld(numerator(e), denominator(e))
            rem_num = mod(numerator(e), denominator(e))
            if !iszero(q)
                v = pts[vid]
                pw = q > 0 ? powermod(v, q, HASH_MOD_P) : invmod(powermod(v, -q, HASH_MOD_P), HASH_MOD_P)
                term = (fp_mul(term[1], pw), fp_mul(term[2], pw))
            end
            if !iszero(rem_num)
                frac_v = Int64(mod(hash((p.vars[vid], rem_num // denominator(e)), UInt(0x517cc1b727220a95)), UInt(HASH_MOD_P - 1))) + Int64(1)
                term = (fp_mul(term[1], frac_v), fp_mul(term[2], frac_v))
            end
        end
        acc = fp2_add(acc, term)
    end
    return (true, acc)
end

function Base.isequal(a::RatFunc, b::RatFunc)::Bool
    if length(a.den) == length(b.den)
        same_den = true
        @inbounds for i in eachindex(a.den)
            if a.den[i].second != b.den[i].second || !isequal(a.den[i].first, b.den[i].first)
                same_den = false
                break
            end
        end
        same_den && return isequal(a.num, b.num)
    end
    lhs = poly_mul_exact(a.num, den_product_poly(b.den))
    rhs = poly_mul_exact(b.num, den_product_poly(a.den))
    return isequal(lhs, rhs)
end
Base.:(==)(a::RatFunc, b::RatFunc) = isequal(a, b)

function Base.hash(r::RatFunc, h::UInt)
    for shift in Int64(0):Int64(7)
        ok_n, nv = fp2_eval_poly(r.num, shift)
        ok_n || continue
        dv = (Int64(1), Int64(0))
        ok_d = true
        for (f, e) in r.den
            ok_f, fv = fp2_eval_poly(f, shift)
            if !ok_f || (iszero(fv[1]) && iszero(fv[2]))
                ok_d = false
                break
            end
            dv = fp2_mul(dv, fp2_pow(fv, e))
        end
        ok_d || continue
        ok_inv, inv_dv = fp2_inv(dv)
        ok_inv || continue
        q = fp2_mul(nv, inv_dv)
        return hash(q, hash(:RatFunc, h))
    end
    return hash(:RatFuncDegenerate, h)
end

function canonical_expanded_ratfunc(r::RatFunc)::Tuple{Poly, Poly}
    dp = den_product_poly(r.den)
    c, prim_d = poly_primitive_content(dp)
    num = isone(c) ? r.num : coeff_as_poly(csr_poly_scale(r.num, inv(c)))
    return (num, prim_d)
end

function ratfunc_isless(a::RatFunc, b::RatFunc)::Bool
    isequal(a, b) && return false
    if length(a.den) == length(b.den)
        same_den = true
        @inbounds for i in eachindex(a.den)
            if a.den[i].second != b.den[i].second || !isequal(a.den[i].first, b.den[i].first)
                same_den = false
                break
            end
        end
        same_den && return poly_isless(a.num, b.num)
    end
    na, da = canonical_expanded_ratfunc(a)
    nb, db = canonical_expanded_ratfunc(b)
    isequal(da, db) || return poly_isless(da, db)
    return poly_isless(na, nb)
end

function Base.numerator(c::Coeff)::Coeff
    t = coeff_tail(c)
    t isa RatFunc && return from_csr_poly(t.num)
    return c
end

function Base.denominator(c::Coeff)::Coeff
    t = coeff_tail(c)
    t isa RatFunc && return poly_coeff(den_product_poly(t.den))
    return CNUM_ONE
end

"""
    denominator_factors(c::Coeff) -> Vector{Pair{Coeff, Int}}

Return the canonical primitive denominator factors `(factor => multiplicity)` of a rational
function [`Coeff`](@ref), or an empty vector for polynomial and raw coefficients.

# Examples

```jldoctest
julia> using ExactCoefficients: denominator_factors

julia> @variables Δ g;

julia> c = Coeff(1) / (Coeff(Δ) - Coeff(g))^2;

julia> length(denominator_factors(c))
1
```

See also [`partial_fractions`](@ref).
"""
function denominator_factors(c::Coeff)::Vector{Pair{Coeff, Int}}
    t = coeff_tail(c)
    t isa RatFunc || return Pair{Coeff, Int}[]
    return Pair{Coeff, Int}[poly_coeff(f) => e for (f, e) in t.den]
end

#########################
#  Univariate / Parametric Partial Fraction Decomposition
#########################

function poly_to_coeff_uni(p::Poly, var::RawExpression)::Tuple{Bool, Vector{Coeff}}
    terms = poly_to_terms(p)
    max_d = 0
    for m in terms
        idx = find_factor(m, var)
        iszero(idx) && continue
        e = m.exps[idx]
        (isone(denominator(e)) && numerator(e) >= 0) || return (false, Coeff[])
        d = Int(numerator(e))
        d > max_d && (max_d = d)
    end
    buckets = [CoeffAccumulator() for _ in 0:max_d]
    for m in terms
        idx = find_factor(m, var)
        if iszero(idx)
            accumulate!(buckets[1], monomial_coeff(m))
        else
            d = Int(numerator(m.exps[idx]))
            stripped = replace_exps(m, idx, 0 // 1, 0, 0 // 1)
            accumulate!(buckets[d + 1], monomial_coeff(stripped))
        end
    end
    coeffs = Coeff[build(b) for b in buckets]
    return (true, trim_coeff_uni!(coeffs))
end

function trim_coeff_uni!(c::Vector{Coeff})::Vector{Coeff}
    n = length(c)
    while n > 0 && iszero(c[n])
        n -= 1
    end
    resize!(c, n)
    return c
end

function coeff_uni_to_coeff(c::Vector{Coeff}, var_c::Coeff)::Coeff
    isempty(c) && return CNUM_ZERO
    acc = CNUM_ZERO
    vpow = CNUM_ONE
    for ci in c
        iszero(ci) || (acc = acc + ci * vpow)
        vpow = vpow * var_c
    end
    return acc
end

function coeff_uni_mul(a::Vector{Coeff}, b::Vector{Coeff})::Vector{Coeff}
    (isempty(a) || isempty(b)) && return Coeff[]
    out = fill(CNUM_ZERO, length(a) + length(b) - 1)
    for i in eachindex(a)
        iszero(a[i]) && continue
        for j in eachindex(b)
            iszero(b[j]) && continue
            out[i + j - 1] = out[i + j - 1] + a[i] * b[j]
        end
    end
    return trim_coeff_uni!(out)
end

function coeff_uni_sub(a::Vector{Coeff}, b::Vector{Coeff})::Vector{Coeff}
    n = max(length(a), length(b))
    out = Vector{Coeff}(undef, n)
    for i in 1:n
        ai = i <= length(a) ? a[i] : CNUM_ZERO
        bi = i <= length(b) ? b[i] : CNUM_ZERO
        out[i] = ai - bi
    end
    return trim_coeff_uni!(out)
end

function coeff_uni_pow(a::Vector{Coeff}, n::Int)::Vector{Coeff}
    n == 0 && return Coeff[CNUM_ONE]
    n == 1 && return copy(a)
    res = Coeff[CNUM_ONE]
    base = a
    k = n
    while k > 0
        isodd(k) && (res = coeff_uni_mul(res, base))
        k >>= 1
        k > 0 && (base = coeff_uni_mul(base, base))
    end
    return res
end

function coeff_uni_divmod(a::Vector{Coeff}, b::Vector{Coeff})::Tuple{Vector{Coeff}, Vector{Coeff}}
    isempty(b) && throw(DivideError())
    rem = trim_coeff_uni!(copy(a))
    db = length(b) - 1
    length(rem) - 1 < db && return (Coeff[], rem)
    inv_lb = inv(b[end])
    q = fill(CNUM_ZERO, length(rem) - db)
    while length(rem) > db
        shift = length(rem) - db - 1
        c = rem[end] * inv_lb
        q[shift + 1] = c
        for j in 1:(db + 1)
            rem[shift + j] = rem[shift + j] - c * b[j]
        end
        trim_coeff_uni!(rem)
    end
    return (trim_coeff_uni!(q), rem)
end

function coeff_uni_derivative(a::Vector{Coeff})::Vector{Coeff}
    length(a) <= 1 && return Coeff[]
    out = Vector{Coeff}(undef, length(a) - 1)
    for i in 2:length(a)
        out[i - 1] = a[i] * to_cnum(i - 1)
    end
    return trim_coeff_uni!(out)
end

function coeff_uni_monic(a::Vector{Coeff})::Vector{Coeff}
    u = trim_coeff_uni!(copy(a))
    isempty(u) && return u
    inv_lead = inv(u[end])
    for i in eachindex(u)
        u[i] = u[i] * inv_lead
    end
    return u
end

function coeff_uni_xgcd(
        a::Vector{Coeff}, b::Vector{Coeff},
    )::Tuple{Vector{Coeff}, Vector{Coeff}, Vector{Coeff}}
    r0, r1 = trim_coeff_uni!(copy(a)), trim_coeff_uni!(copy(b))
    s0, s1 = Coeff[CNUM_ONE], Coeff[]
    t0, t1 = Coeff[], Coeff[CNUM_ONE]
    while !isempty(r1)
        q, r2 = coeff_uni_divmod(r0, r1)
        s2 = coeff_uni_sub(s0, coeff_uni_mul(q, s1))
        t2 = coeff_uni_sub(t0, coeff_uni_mul(q, t1))
        r0, r1 = r1, r2
        s0, s1 = s1, s2
        t0, t1 = t1, t2
    end
    isempty(r0) && return (r0, s0, t0)
    inv_lead = inv(r0[end])
    for v in (r0, s0, t0)
        for i in eachindex(v)
            v[i] = v[i] * inv_lead
        end
    end
    return (r0, s0, t0)
end

function try_exact_gaussian_sqrt(c::Coeff)::Union{Nothing, Coeff}
    iszero(c) && return CNUM_ZERO
    is_native(c) || return nothing
    z = native_scalar(c)
    z isa ExactComplex || return nothing
    if iszero(z.im)
        q = Rational{BigInt}(z.re, z.den)
        if q > 0
            ok, r = exact_rational_root(q, 1 // 2)
            return ok ? scalar_coeff(BigExactComplex(r, 0 // 1)) : nothing
        else
            ok, r = exact_rational_root(-q, 1 // 2)
            return ok ? scalar_coeff(BigExactComplex(0 // 1, r)) : nothing
        end
    end
    a = Rational{BigInt}(z.re, z.den)
    b = Rational{BigInt}(z.im, z.den)
    ok_n, d = exact_rational_root(a * a + b * b, 1 // 2)
    ok_n || return nothing
    ok_re, rr = exact_rational_root((d + a) // 2, 1 // 2)
    ok_im, ri = exact_rational_root((d - a) // 2, 1 // 2)
    (ok_re && ok_im) || return nothing
    return scalar_coeff(BigExactComplex(rr, b > 0 ? ri : -ri))
end

function split_quadratic_factor(f::Vector{Coeff})::Vector{Pair{Vector{Coeff}, Int}}
    length(f) == 3 || return Pair{Vector{Coeff}, Int}[f => 1]
    # f is monic: c + b*x + x^2; split when discriminant b^2 - 4c is an exact square in ℚ(i).
    c0, b = f[1], f[2]
    disc = b * b - to_cnum(4) * c0
    root_disc = try_exact_gaussian_sqrt(disc)
    root_disc === nothing && return Pair{Vector{Coeff}, Int}[f => 1]
    r1 = (-b + root_disc) * CNUM_HALF
    r2 = (-b - root_disc) * CNUM_HALF
    isequal(r1, r2) && return Pair{Vector{Coeff}, Int}[Coeff[-r1, CNUM_ONE] => 2]
    return Pair{Vector{Coeff}, Int}[Coeff[-r1, CNUM_ONE] => 1, Coeff[-r2, CNUM_ONE] => 1]
end

function coeff_uni_squarefree(f::Vector{Coeff})::Vector{Pair{Vector{Coeff}, Int}}
    fm = coeff_uni_monic(f)
    length(fm) <= 1 && return Pair{Vector{Coeff}, Int}[]
    df = coeff_uni_derivative(fm)
    g, _, _ = coeff_uni_xgcd(fm, df)
    if length(g) <= 1
        return split_quadratic_factor(fm)
    end
    w, _ = coeff_uni_divmod(fm, g)
    out = Pair{Vector{Coeff}, Int}[]
    i = 1
    while length(w) > 1
        y, _, _ = coeff_uni_xgcd(w, g)
        z, _ = coeff_uni_divmod(w, y)
        if length(z) > 1
            for (sf, sm) in split_quadratic_factor(coeff_uni_monic(z))
                push!(out, sf => (sm * i))
            end
        end
        w = y
        g, _ = coeff_uni_divmod(g, y)
        i += 1
    end
    return out
end

"""
    partial_fractions(c::Coeff, var) -> Vector{Coeff}

Decompose a rational function `c` into partial fractions in `var`.

Returns the polynomial part plus proper partial fractions over squarefree coprime powers of
denominator factors in `var`, preserving arbitrary symbolic coefficients in other
parameters. The returned terms satisfy `sum(partial_fractions(c, var)) == c`.

# Examples

```jldoctest
julia> @variables ω Δ;

julia> c = Coeff(1) / Coeff(ω - Δ) / Coeff(ω + Δ);

julia> parts = partial_fractions(c, ω);

julia> length(parts) == 2 && sum(parts) == c
true
```

See also [`denominator_factors`](@ref), [`series`](@ref).
"""
function partial_fractions(c::Coeff, var)::Vector{Coeff}
    iszero(c) && return Coeff[]
    atom = unwrap_var_atom(var)
    var_c = atom_coeff(atom)
    t = coeff_tail(c)
    t isa Native && return Coeff[c]
    if t isa Poly
        # Handle Laurent polynomials in `var` (negative integer powers of `var`).
        ok, _ = poly_to_coeff_uni(t, atom)
        ok && return Coeff[c]
        min_e = csr_extremal_exponent(t, atom, false)
        (isone(denominator(min_e)) && numerator(min_e) < 0) ||
            throw(ArgumentError("partial_fractions requires integer powers of `$var`, got `$c`"))
        k = -Int(numerator(min_e))
        shifted = c * pow_cnum_integer(var_c, k)
        return partial_fractions_parts(
            coeff_as_poly(shifted),
            Pair{Vector{Coeff}, Int}[Coeff[CNUM_ZERO, CNUM_ONE] => k],
            CNUM_ONE,
            atom,
            var_c,
        )
    elseif t isa RatFunc
        # Separate denominator factors into those independent of `var` and those containing `var`.
        const_den = DenFactors()
        var_factors = Pair{Vector{Coeff}, Int}[]
        lead_scale = CNUM_ONE
        for (f, e) in t.den
            if !iszero(find_var_id(f, atom))
                ok, fu = poly_to_coeff_uni(f, atom)
                ok || throw(ArgumentError("denominator factor is not polynomial in `$var`"))
                lead_scale = lead_scale * (fu[end]^e)
                for (sq, mult) in coeff_uni_squarefree(fu)
                    push!(var_factors, sq => (mult * e))
                end
            else
                push!(const_den, f => e)
            end
        end
        # Also pull any negative integer power of `var` from `r.num` into `var_factors`.
        num_poly = t.num
        ok_num, _ = poly_to_coeff_uni(num_poly, atom)
        if !ok_num
            min_e = csr_extremal_exponent(num_poly, atom, false)
            (isone(denominator(min_e)) && numerator(min_e) < 0) ||
                throw(ArgumentError("numerator is not Laurent polynomial in `$var`"))
            k = -Int(numerator(min_e))
            num_poly = coeff_as_poly(poly_coeff(num_poly) * pow_cnum_integer(var_c, k))
            push!(var_factors, Coeff[CNUM_ZERO, CNUM_ONE] => k)
        end
        const_scale = isempty(const_den) ? inv(lead_scale) :
            inv(lead_scale) * ratfunc_build(
                Poly(Monomial{ExactComplex}[constant_term(ExactComplex, EXACT_ONE)]),
                const_den,
            )
        isempty(var_factors) && return Coeff[c]
        return partial_fractions_parts(num_poly, var_factors, const_scale, atom, var_c)
    end
    throw(ArgumentError("partial_fractions requires a polynomial or rational function Coeff, got `$c`"))
end

function merge_coprime_uni_factors(
        factors::Vector{Pair{Vector{Coeff}, Int}},
    )::Vector{Pair{Vector{Coeff}, Int}}
    # Refine `factors` so all base polynomials are pairwise coprime monic polynomials.
    work = Pair{Vector{Coeff}, Int}[coeff_uni_monic(f) => e for (f, e) in factors if length(f) > 1 && e > 0]
    changed = true
    while changed
        changed = false
        n = length(work)
        for i in 1:n
            fi, ei = work[i]
            (ei <= 0 || length(fi) <= 1) && continue
            for j in (i + 1):n
                fj, ej = work[j]
                (ej <= 0 || length(fj) <= 1) && continue
                g, _, _ = coeff_uni_xgcd(fi, fj)
                if length(g) > 1
                    qi, _ = coeff_uni_divmod(fi, g)
                    qj, _ = coeff_uni_divmod(fj, g)
                    work[i] = coeff_uni_monic(qi) => ei
                    work[j] = coeff_uni_monic(qj) => ej
                    push!(work, coeff_uni_monic(g) => (ei + ej))
                    changed = true
                    break
                end
            end
            changed && break
        end
        filter!(p -> p.second > 0 && length(p.first) > 1, work)
    end
    return work
end

function record_poly_neg_exps!(neg_exps::Dict{RawExpression, Int}, p::Poly)
    @inbounds for k in eachindex(p.exps)
        e = p.exps[k]
        if isone(denominator(e)) && numerator(e) < 0
            v = p.vars[p.var_ids[k]]
            need = -Int(numerator(e))
            prev = get(neg_exps, v, 0)
            need > prev && (neg_exps[v] = need)
        end
    end
    return neg_exps
end

function clear_uni_denominators(qi::Vector{Coeff})::Tuple{Coeff, Vector{Coeff}}
    neg_exps = Dict{RawExpression, Int}()
    den_lcm = DenFactors()
    for ci in qi
        t = coeff_tail(ci)
        if t isa Poly
            record_poly_neg_exps!(neg_exps, t)
        elseif t isa RatFunc
            record_poly_neg_exps!(neg_exps, t.num)
            for (f, e) in t.den
                found = false
                for idx in eachindex(den_lcm)
                    if isequal(den_lcm[idx].first, f)
                        e > den_lcm[idx].second && (den_lcm[idx] = f => e)
                        found = true
                        break
                    end
                end
                found || push!(den_lcm, f => e)
            end
        end
    end
    (isempty(neg_exps) && isempty(den_lcm)) && return (CNUM_ONE, qi)
    scale = isempty(den_lcm) ? CNUM_ONE : poly_coeff(den_product_poly(den_lcm))
    for (v, k) in neg_exps
        scale = scale * pow_cnum_integer(atom_coeff(v), k)
    end
    scaled_qi = Coeff[ci * scale for ci in qi]
    return (scale, scaled_qi)
end

function partial_fractions_parts(
        num_poly::Poly,
        raw_factors::Vector{Pair{Vector{Coeff}, Int}},
        const_scale::Coeff,
        atom::RawExpression,
        var_c::Coeff,
    )::Vector{Coeff}
    ok, num_uni = poly_to_coeff_uni(num_poly, atom)
    ok || throw(ArgumentError("numerator is not polynomial in `$atom`"))
    factors = merge_coprime_uni_factors(raw_factors)
    isempty(factors) && return Coeff[poly_coeff(num_poly) * const_scale]
    # Total denominator D = ∏ Q_i^{m_i}.
    powers = Vector{Vector{Coeff}}(undef, length(factors))
    total_den = Coeff[CNUM_ONE]
    for i in eachindex(factors)
        powers[i] = coeff_uni_pow(factors[i].first, factors[i].second)
        total_den = coeff_uni_mul(total_den, powers[i])
    end
    poly_part, rem = coeff_uni_divmod(num_uni, total_den)
    out = Coeff[]
    if !isempty(poly_part)
        p_c = coeff_uni_to_coeff(poly_part, var_c) * const_scale
        iszero(p_c) || push!(out, p_c)
    end
    isempty(rem) && return out
    # Decompose rem / ∏ A_i using Bezout cofactors.
    nf = length(factors)
    for i in 1:nf
        qi, mi = factors[i]
        ai = powers[i]
        rem_i = if nf == 1
            rem
        else
            cofactor = Coeff[CNUM_ONE]
            for j in 1:nf
                j == i && continue
                cofactor = coeff_uni_mul(cofactor, powers[j])
            end
            _, _, t_bez = coeff_uni_xgcd(ai, cofactor)
            _, r_mod = coeff_uni_divmod(coeff_uni_mul(rem, t_bez), ai)
            r_mod
        end
        # Expand rem_i in base qi: rem_i = ∑_{k=0}^{mi-1} c_k * qi^k -> c_k / qi^(mi - k).
        # Clear parameter denominators from qi so the denominator stays a UFD polynomial.
        qi_scale, qi_cleared = clear_uni_denominators(qi)
        qi_c = coeff_uni_to_coeff(qi_cleared, var_c)
        cur = rem_i
        for k in 0:(mi - 1)
            isempty(cur) && break
            cur, ck = coeff_uni_divmod(cur, qi)
            isempty(ck) && continue
            p_exp = mi - k
            num_c = coeff_uni_to_coeff(ck, var_c) * const_scale
            isone(qi_scale) || (num_c = num_c * pow_cnum_integer(qi_scale, p_exp))
            iszero(num_c) && continue
            den_c = pow_cnum_integer(qi_c, p_exp)
            push!(out, num_c / den_c)
        end
    end
    return out
end
