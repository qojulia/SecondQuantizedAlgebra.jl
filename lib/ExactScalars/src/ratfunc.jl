# First-class partially-factored rational functions `RatFunc(num, den)` over ℤ[i][x₁, …, xₘ]
# with factorwise O(k) LCM addition, exact polynomial cancellation, and univariate/parametric
# partial fraction decomposition.

const DenFactors = Vector{Pair{Poly, Int}}
const EMPTY_DEN = DenFactors()

function coeff_as_poly(c::ExactScalar)::Poly
    t = c.tail
    t isa Poly && return t
    if t isa Native
        s = native_scalar(c)
        return iszero(s) ? EMPTY_POLY : constant_poly(pack_scalar(ExactComplex, s))
    end
    throw(ArgumentError("expected Native or Poly ExactScalar, got `$c`"))
end

poly_mul_exact(a::Poly, b::Poly)::Poly = coeff_as_poly(csr_poly_mul(a, b))
poly_pow_exact(p::Poly, n::Int)::Poly = binary_pow(poly_mul_exact, POLY_ONE, p, n)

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

function shared_univariate_gcd(a::Poly, b::Poly)::Union{Nothing, Tuple{Poly, Poly, Poly}}
    oka, va = single_ufd_var(a)
    (oka && va !== nothing) || return nothing
    okb, vb = single_ufd_var(b)
    (okb && vb !== nothing && (va === vb || isequal(va, vb))) || return nothing
    g = poly_gcd_univariate(a, b, va)
    is_constant_poly(g) && return nothing
    qa = poly_divexact(a, g)
    qa === nothing && return nothing
    qb = poly_divexact(b, g)
    qb === nothing && return nothing
    return (g, qa, qb)
end

function replace_den_factor!(den::DenFactors, idx::Int, q::Poly, e::Int)::BigExactComplex
    c_q, prim_q = poly_primitive_content(q)
    den[idx] = is_constant_poly(prim_q) ? (den[idx].first => 0) : (prim_q => e)
    return c_q^e
end

function refine_den_step!(den::DenFactors)::Tuple{Bool, BigExactComplex}
    n = length(den)
    for i in 1:n
        fi, ei = den[i]
        ei <= 0 && continue
        for j in (i + 1):n
            fj, ej = den[j]
            ej <= 0 && continue
            for (div_idx, quo_idx) in ((i, j), (j, i))
                f_div, e_div = den[div_idx]
                f_quo, e_quo = den[quo_idx]
                q = poly_divexact(f_quo, f_div)
                if q !== nothing
                    s = replace_den_factor!(den, quo_idx, q, e_quo)
                    den[div_idx] = f_div => (e_div + e_quo)
                    return (true, s)
                end
            end
            ug = shared_univariate_gcd(fi, fj)
            if ug !== nothing
                g, qi, qj = ug
                s = replace_den_factor!(den, i, qi, ei) * replace_den_factor!(den, j, qj, ej)
                push!(den, g => (ei + ej))
                return (true, s)
            end
        end
    end
    return (false, one(BigExactComplex))
end

function refine_den_coprime!(den::DenFactors)::Tuple{BigExactComplex, DenFactors}
    sort_merge_den!(den)
    scale = one(BigExactComplex)
    while true
        changed, step_scale = refine_den_step!(den)
        changed || break
        scale *= step_scale
        sort_merge_den!(den)
    end
    return (scale, den)
end

@inline is_ufd_factor(flags::UInt8, e::Rational{Int})::Bool =
    iszero(flags & (VAR_RADICAL | VAR_PHASE)) && isone(denominator(e)) && numerator(e) >= 0

function poly_divexact_by_ufd_typed(
        num::Poly, scalars::Vector{E}, f::Poly,
    )::Union{Nothing, Poly} where {E <: ExactGaussian}
    # Group numerator terms by their non-UFD cofactor signature (phases, radicals, negative/fractional powers).
    groups = Dict{CsrMonomialKey, Vector{Int}}()
    n = length(scalars)
    @inbounds for i in 1:n
        non_ids, non_exps = UInt32[], Rational{Int}[]
        for k in Int(num.offsets[i]):(Int(num.offsets[i + 1]) - 1)
            vid, e = num.var_ids[k], num.exps[k]
            if !is_ufd_factor(num.var_flags[vid], e)
                push!(non_ids, vid)
                push!(non_exps, e)
            end
        end
        key = isempty(non_ids) ? EMPTY_CSR_KEY : CsrMonomialKey(non_ids, non_exps)
        push!(get!(Vector{Int}, groups, key), i)
    end
    builder = CSRBuilder{BigExactComplex}(n)
    for (key, idxs) in groups
        nb = length(idxs)
        b_scalars = Vector{E}(undef, nb)
        b_offsets = Vector{Int32}(undef, nb + 1)
        b_ids, b_exps = UInt32[], Rational{Int}[]
        @inbounds for (pos, ti) in enumerate(idxs)
            b_scalars[pos] = scalars[ti]
            b_offsets[pos] = Int32(length(b_ids) + 1)
            for k in Int(num.offsets[ti]):(Int(num.offsets[ti + 1]) - 1)
                vid, e = num.var_ids[k], num.exps[k]
                if is_ufd_factor(num.var_flags[vid], e)
                    push!(b_ids, vid)
                    push!(b_exps, e)
                end
            end
        end
        @inbounds b_offsets[nb + 1] = Int32(length(b_ids) + 1)
        q = poly_divexact(
            trim_unused_vars(num.vars, num.var_flags, b_scalars, b_offsets, b_ids, b_exps), f,
        )
        q === nothing && return nothing
        if isempty(key.syms)
            csr_builder_add_poly!(builder, q)
        else
            cof = csr_single_term_coeff(
                EXACT_ONE, RawExpression[num.vars[v] for v in key.syms], copy(key.exps),
            )
            prod_c = poly_or_native_mul(from_csr_poly(q), cof)
            pt = prod_c.tail
            if pt isa Poly
                csr_builder_add_poly!(builder, pt)
            elseif pt isa Native
                sc = native_scalar(prod_c)
                iszero(sc) || csr_builder_push_key!(
                    builder, pack_scalar(BigExactComplex, as_tier(BigExactComplex, sc)), EMPTY_CSR_KEY,
                )
            end
        end
    end
    return coeff_as_poly(csr_builder_finish!(builder))
end

function poly_divexact_by_ufd(num::Poly, f::Poly)::Union{Nothing, Poly}
    csr_is_ufd_poly(f) || return nothing
    csr_is_ufd_poly(num) && return poly_divexact(num, f)
    csr_has_float(num) && return nothing
    return poly_divexact_by_ufd_typed(num, num.scalars, f)
end

function cancel_ratfunc(num::Poly, den::DenFactors)::Tuple{Poly, DenFactors}
    poly_is_empty(num) && return (num, DenFactors())
    scale, den = refine_den_coprime!(den)
    isone(scale) || (num = coeff_as_poly(csr_poly_scale(num, inv(scale))))
    return cancel_coprime_den(num, den)
end

"""
    cancel_coprime_den(num, den)

Cancel common factors of `num` and `den`, whose factors must already be pairwise coprime.
"""
function cancel_coprime_den(num::Poly, den::DenFactors)::Tuple{Poly, DenFactors}
    poly_is_empty(num) && return (num, DenFactors())
    changed = true
    passes = 0
    while changed && passes < 8
        changed = false
        passes += 1
        for i in eachindex(den)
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
            if e > 0
                ug = shared_univariate_gcd(num, f)
                if ug !== nothing
                    g, qn, qf = ug
                    cf_pow = replace_den_factor!(den, i, qf, e)
                    num = isone(cf_pow) ? qn : coeff_as_poly(csr_poly_scale(qn, inv(cf_pow)))
                    poly_is_empty(num) && return (num, DenFactors())
                    if e > 1
                        push!(den, g => (e - 1))
                        scale, den = refine_den_coprime!(den)
                        isone(scale) || (num = coeff_as_poly(csr_poly_scale(num, inv(scale))))
                    end
                    changed = true
                    break
                end
            end
        end
        changed && sort_merge_den!(den)
    end
    return (num, den)
end

function ratfunc_build(num::Poly, den::DenFactors)::ExactScalar
    poly_is_empty(num) && return CNUM_ZERO
    isempty(den) && return from_csr_poly(num)
    cnum_p, cden = cancel_ratfunc(num, den)
    poly_is_empty(cnum_p) && return CNUM_ZERO
    return isempty(cden) ? from_csr_poly(cnum_p) : ratfunc_coeff(RatFunc(cnum_p, cden))
end

"""
    is_linear_factor(f::Poly) -> Bool

Whether `f` has total degree one, which makes it irreducible.
"""
is_linear_factor(f::Poly)::Bool = csr_is_ufd_poly(f) &&
    csr_term_degree(f.exps, Int(f.offsets[end - 1]), Int(f.offsets[end]) - 1) == 1

function are_coprime(a::DenFactors, b::DenFactors)::Bool
    for (f, _) in a, (g, _) in b
        is_linear_factor(f) && is_linear_factor(g) && continue
        (
            poly_divexact(f, g) === nothing && poly_divexact(g, f) === nothing &&
                shared_univariate_gcd(f, g) === nothing
        ) || return false
    end
    return true
end

"""
    ratfunc_build_settled(num, settled, open)

Build `num / (settled * open)` when all factors are pairwise coprime and no `settled` factor
divides `num`, so only `open` is tested for cancellation.
"""
function ratfunc_build_settled(num::Poly, settled::DenFactors, open::DenFactors)::ExactScalar
    num, open = cancel_coprime_den(num, open)
    den = sort_merge_den!(append!(settled, open))
    return isempty(den) ? from_csr_poly(num) : ratfunc_coeff(RatFunc(num, den))
end

function extract_ufd_denominator(p::Poly)::Tuple{Bool, ExactScalar, Poly}
    csr_has_float(p) && return (false, CNUM_ONE, p)
    nv, n = length(p.vars), length(p.scalars)
    min_exp = fill(0 // 1, nv)
    counts = zeros(Int, nv)
    @inbounds for i in 1:n
        for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
            vid, e = Int(p.var_ids[k]), p.exps[k]
            counts[vid] += 1
            (counts[vid] == 1 || e < min_exp[vid]) && (min_exp[vid] = e)
        end
    end
    shift_syms, shift_exps = RawExpression[], Rational{Int}[]
    @inbounds for vid in 1:nv
        e = min_exp[vid]
        if (counts[vid] == n && !iszero(e)) ||
                (e < 0 && isone(denominator(e)) && iszero(p.var_flags[vid] & (VAR_PHASE | VAR_RADICAL)))
            push!(shift_syms, p.vars[vid])
            push!(shift_exps, e)
        end
    end
    rem_poly = isempty(shift_syms) ? p :
        coeff_as_poly(csr_poly_mul(p, csr_single_term_coeff(EXACT_ONE, copy(shift_syms), -shift_exps).tail::Poly))
    (csr_is_ufd_poly(rem_poly) && poly_nterms(rem_poly) >= 2) || return (false, CNUM_ONE, p)
    content, prim = poly_primitive_content(rem_poly)
    inv_c = inv(content)
    inv_prefactor = isempty(shift_syms) ? scalar_coeff(inv_c) :
        csr_single_term_coeff(inv_c, shift_syms, -shift_exps)
    return (true, inv_prefactor, prim)
end

ratfunc_neg(r::RatFunc)::ExactScalar = ratfunc_coeff(RatFunc(csr_poly_neg(r.num), r.den))

function ratfunc_scale_native(r::RatFunc, c::ExactScalar)::ExactScalar
    iszero(c) && return CNUM_ZERO
    scaled = poly_scale_native(r.num, c)
    return iszero(scaled) ? CNUM_ZERO : ratfunc_coeff(RatFunc(coeff_as_poly(scaled), r.den))
end

function ratfunc_mul_poly(r::RatFunc, p::Poly)::ExactScalar
    num_c = csr_poly_mul(r.num, p)
    return iszero(num_c) ? CNUM_ZERO : ratfunc_build(coeff_as_poly(num_c), copy(r.den))
end

function ratfunc_mul(a::RatFunc, b::RatFunc)::ExactScalar
    num_c = csr_poly_mul(a.num, b.num)
    return iszero(num_c) ? CNUM_ZERO : ratfunc_build(coeff_as_poly(num_c), vcat(a.den, b.den))
end

function ratfunc_add_poly(r::RatFunc, x::ExactScalar)::ExactScalar
    iszero(x) && return ratfunc_coeff(r)
    prod_p = poly_or_native_mul(x, poly_coeff(den_product_poly(r.den)))
    iszero(prod_p) && return ratfunc_coeff(r)
    num_c = csr_poly_add(r.num, coeff_as_poly(prod_p))
    return iszero(num_c) ? CNUM_ZERO : ratfunc_build(coeff_as_poly(num_c), copy(r.den))
end

"""
    ratfunc_add(a::RatFunc, b::RatFunc) -> ExactScalar

Add two reduced fractions over the LCM of their denominators. Each operand's factors are
already pairwise coprime, so only cross pairs are checked, and an irreducible factor can
cancel only if both operands carry it to the same power.
"""
function ratfunc_add(a::RatFunc, b::RatFunc)::ExactScalar
    da, db = a.den, b.den
    na, nb = length(da), length(db)
    ia, ib = 1, 1
    only_a, only_b = DenFactors(), DenFactors()
    settled, open = DenFactors(), DenFactors()
    mul_a, mul_b = DenFactors(), DenFactors()
    polynomial = csr_is_ufd_poly(a.num) && csr_is_ufd_poly(b.num)
    file!(p) = push!(polynomial && is_linear_factor(p.first) ? settled : open, p)
    @inbounds while ia <= na || ib <= nb
        if ib > nb || (ia <= na && poly_isless(da[ia].first, db[ib].first))
            push!(only_a, da[ia])
            push!(mul_b, da[ia])
            file!(da[ia])
            ia += 1
        elseif ia > na || poly_isless(db[ib].first, da[ia].first)
            push!(only_b, db[ib])
            push!(mul_a, db[ib])
            file!(db[ib])
            ib += 1
        else
            f, ea, eb = da[ia].first, da[ia].second, db[ib].second
            ea == eb ? push!(open, f => ea) : file!(f => max(ea, eb))
            ea > eb && push!(mul_b, f => (ea - eb))
            eb > ea && push!(mul_a, f => (eb - ea))
            ia += 1
            ib += 1
        end
    end
    term_a = isempty(mul_a) ? a.num : poly_mul_exact(a.num, den_product_poly(mul_a))
    term_b = isempty(mul_b) ? b.num : poly_mul_exact(b.num, den_product_poly(mul_b))
    num_c = csr_poly_add(term_a, term_b)
    iszero(num_c) && return CNUM_ZERO
    num = coeff_as_poly(num_c)
    are_coprime(only_a, only_b) && return ratfunc_build_settled(num, settled, open)
    return ratfunc_build(num, append!(settled, open))
end

function ratfunc_inv(r::RatFunc)::ExactScalar
    dp = poly_coeff(den_product_poly(r.den))
    poly_nterms(r.num) == 1 && return poly_or_native_mul(csr_inv_monomial(r.num), dp)
    ok, inv_pref, prim = extract_ufd_denominator(r.num)
    ok && return ratfunc_build(coeff_as_poly(poly_or_native_mul(inv_pref, dp)), DenFactors([prim => 1]))
    rat = try_rationalize_radical(r.num)
    rat !== nothing && return poly_or_native_mul(rat, dp)
    return raw_leaf(normalize_phase(poly_to_raw(dp.tail::Poly) / poly_to_raw(r.num)), ratfunc_is_real(r))
end

function ratfunc_div_poly(a::ExactScalar, b::Poly)::Union{Nothing, ExactScalar}
    iszero(a) && return CNUM_ZERO
    ok, inv_pref, prim = extract_ufd_denominator(b)
    ok || return nothing
    ta = coeff_tail(a)
    (ta isa Native || ta isa Poly || ta isa RatFunc) || return nothing
    num_in = ta isa RatFunc ? poly_coeff(ta.num) : a
    den = ta isa RatFunc ? push!(copy(ta.den), prim => 1) : DenFactors([prim => 1])
    return ratfunc_build(coeff_as_poly(poly_or_native_mul(num_in, inv_pref)), den)
end

function ratfunc_div(a::ExactScalar, b::RatFunc)::ExactScalar
    iszero(a) && return CNUM_ZERO
    inv_b = ratfunc_inv(b)
    if is_raw_coeff(inv_b) || (is_raw_coeff(a) && is_ratfunc(inv_b))
        return raw_leaf(normalize_phase(raw_binary(/, a, ratfunc_coeff(b))), cnum_is_real(a) && ratfunc_is_real(b))
    end
    return a * inv_b
end

function ratfunc_pow(r::RatFunc, n::Int)::ExactScalar
    n == 0 && return CNUM_ONE
    n == 1 && return ratfunc_coeff(r)
    n < 0 && return pow_cnum_integer(ratfunc_inv(r), -n)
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

function conj_den_factor(f::Poly)::Union{Nothing, Tuple{BigExactComplex, Poly}}
    cf = conj_poly(f)
    cf.tail isa Poly || return nothing
    return poly_primitive_content(cf.tail::Poly)
end

function ratfunc_conj(r::RatFunc)::ExactScalar
    conj_num = conj_poly(r.num)
    fallback() = raw_leaf(normalize_phase(raw_conj(ratfunc_to_raw(r))), ratfunc_is_real(r))
    is_raw_coeff(conj_num) && return fallback()
    scale = one(BigExactComplex)
    den = DenFactors(undef, length(r.den))
    @inbounds for i in eachindex(r.den)
        f, e = r.den[i]
        res = conj_den_factor(f)
        res === nothing && return fallback()
        c_f, prim_f = res
        scale *= c_f^e
        den[i] = prim_f => e
    end
    num_c = isone(scale) ? conj_num : poly_or_native_mul(conj_num, scalar_coeff(inv(scale)))
    return ratfunc_build(coeff_as_poly(num_c), den)
end

function den_conjugate_scale(den::DenFactors)::Tuple{Bool, BigExactComplex}
    scale = one(BigExactComplex)
    for (f, e) in den
        poly_is_real(f) && continue
        res = conj_den_factor(f)
        res === nothing && return (false, zero(BigExactComplex))
        c_f, prim_f = res
        any(p -> p.second == e && isequal(p.first, prim_f), den) || return (false, zero(BigExactComplex))
        scale *= c_f^e
    end
    return (true, scale)
end

function ratfunc_is_real(r::RatFunc)::Bool
    if all(p -> poly_is_real(p.first), r.den)
        return poly_is_real(r.num) || isequal(conj_poly(r.num), from_csr_poly(r.num))
    end
    ok, scale = den_conjugate_scale(r.den)
    ok || return false
    (iszero(scale.im) && scale.re > 0 && poly_is_real(r.num)) && return true
    return isequal(conj_poly(r.num), csr_poly_scale(r.num, scale))
end

ratfunc_has_complex_atom(r::RatFunc)::Bool =
    csr_has_complex_atom(r.num) || any(p -> csr_has_complex_atom(p.first), r.den)

@inline function map_ratfunc(f::F, r::RatFunc, guard_den::Bool = false)::ExactScalar where {F}
    num = f(r.num)::ExactScalar
    guard_den && iszero(num) && return CNUM_ZERO
    den = CNUM_ONE
    for (fac, e) in r.den
        df = f(fac)::ExactScalar
        guard_den && iszero(df) && (df = poly_coeff(fac))
        den = den * pow_cnum_integer(df, e)
    end
    return num / den
end

@inline function den_fold(f_map::F, one_val::T, den::DenFactors)::T where {F, T}
    isempty(den) && return one_val
    acc::T = one_val
    @inbounds for i in eachindex(den)
        fi, ei = den[i]
        vi = f_map(fi)
        p = ei == 1 ? vi : vi^ei
        acc = i == 1 ? p : acc * p
    end
    return acc
end

ratfunc_to_raw(r::RatFunc)::RawExpression =
    poly_to_raw(r.num) / den_fold(poly_to_raw, RAW_ONE, r.den)

function ratfunc_to_num(r::RatFunc)
    if all(p -> poly_is_real(p.first), r.den)
        d = den_fold(f -> poly_part(f, false), NUM_ONE, r.den)
        n = poly_to_num(r.num)
        return Complex(
            iszero_num(real(n)) ? NUM_ZERO : real(n) / d,
            iszero_num(imag(n)) ? NUM_ZERO : imag(n) / d,
        )
    end
    return poly_to_num(r.num) / den_fold(poly_to_num, Complex(NUM_ONE, NUM_ZERO), r.den)
end

function ratfunc_part(r::RatFunc, imaginary::Bool)::Num
    if all(p -> poly_is_real(p.first), r.den)
        part = poly_part(r.num, imaginary)
        return iszero_num(part) ? NUM_ZERO : part / den_fold(f -> poly_part(f, false), NUM_ONE, r.den)
    end
    c = ratfunc_to_num(r)
    return imaginary ? imag(c) : real(c)
end

const HASH_MOD_P = Int64(2147483647) # 2^31 - 1, prime ≡ 3 (mod 4) so 𝔽_P[i] is a field.
const FP2_ZERO = (Int64(0), Int64(0))
const FP2_ONE = (Int64(1), Int64(0))

@inline fp_mod(x::Int64)::Int64 = mod(x, HASH_MOD_P)
@inline fp_mod(x::BigInt)::Int64 = Int64(mod(x, HASH_MOD_P))
@inline fp_add(a::Int64, b::Int64)::Int64 = (s = a + b; s >= HASH_MOD_P ? s - HASH_MOD_P : s)
@inline fp_sub(a::Int64, b::Int64)::Int64 = (s = a - b; s < 0 ? s + HASH_MOD_P : s)
@inline fp_mul(a::Int64, b::Int64)::Int64 = mod(a * b, HASH_MOD_P)
@inline fp2_add(a::Tuple{Int64, Int64}, b::Tuple{Int64, Int64}) =
    (fp_add(a[1], b[1]), fp_add(a[2], b[2]))
@inline fp2_mul(a::Tuple{Int64, Int64}, b::Tuple{Int64, Int64}) =
    (fp_sub(fp_mul(a[1], b[1]), fp_mul(a[2], b[2])), fp_add(fp_mul(a[1], b[2]), fp_mul(a[2], b[1])))
fp2_pow(base::Tuple{Int64, Int64}, e::Int) = binary_pow(fp2_mul, FP2_ONE, base, e)

function fp2_inv(a::Tuple{Int64, Int64})::Tuple{Bool, Tuple{Int64, Int64}}
    norm = fp_add(fp_mul(a[1], a[1]), fp_mul(a[2], a[2]))
    iszero(norm) && return (false, FP2_ZERO)
    inv_n = invmod(norm, HASH_MOD_P)
    return (true, (fp_mul(a[1], inv_n), fp_mul(fp_sub(Int64(0), a[2]), inv_n)))
end

function fp2_scalar(z::GaussianRational)::Tuple{Bool, Tuple{Int64, Int64}}
    d = fp_mod(z.den)
    iszero(d) && return (false, FP2_ZERO)
    inv_d = invmod(d, HASH_MOD_P)
    return (true, (fp_mul(fp_mod(z.re), inv_d), fp_mul(fp_mod(z.im), inv_d)))
end

function fp_float_mod(x::Float64)::Tuple{Bool, Int64}
    isfinite(x) || return (false, Int64(0))
    iszero(x) && return (true, Int64(0))
    q = Rational{BigInt}(x)
    d = fp_mod(denominator(q))
    return iszero(d) ? (false, Int64(0)) : (true, fp_mul(fp_mod(numerator(q)), invmod(d, HASH_MOD_P)))
end

function fp2_scalar(z::ComplexF64)::Tuple{Bool, Tuple{Int64, Int64}}
    ok_re, re = fp_float_mod(real(z))
    ok_im, im_ = ok_re ? fp_float_mod(imag(z)) : (false, Int64(0))
    return ok_im ? (true, (re, im_)) : (false, FP2_ZERO)
end

function fp2_eval_poly_typed(
        p::Poly, scalars::Vector{E}, shift::Int64,
    )::Tuple{Bool, Tuple{Int64, Int64}} where {E <: ExactGaussian}
    acc = FP2_ZERO
    pts = Int64[
        let v = fp_add(Int64(mod(hash(s, UInt(0x9e3779b97f4a7c15)), UInt(HASH_MOD_P - 1))) + Int64(1), shift)
            iszero(v) ? Int64(1) : v
        end
            for s in p.vars
    ]
    @inbounds for i in eachindex(scalars)
        ok, term = fp2_scalar(unpack_scalar(scalars[i]))
        ok || return (false, FP2_ZERO)
        for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
            vid, e = p.var_ids[k], p.exps[k]
            q, rem_num = fldmod(numerator(e), denominator(e))
            if !iszero(q)
                v = pts[vid]
                pw = q > 0 ? powermod(v, q, HASH_MOD_P) : invmod(powermod(v, -q, HASH_MOD_P), HASH_MOD_P)
                term = (fp_mul(term[1], pw), fp_mul(term[2], pw))
            end
            if !iszero(rem_num)
                fv = Int64(mod(hash((p.vars[vid], rem_num // denominator(e)), UInt(0x517cc1b727220a95)), UInt(HASH_MOD_P - 1))) + Int64(1)
                term = (fp_mul(term[1], fv), fp_mul(term[2], fv))
            end
        end
        acc = fp2_add(acc, term)
    end
    return (true, acc)
end

fp2_eval_poly(p::Poly, shift::Int64) = fp2_eval_poly_typed(p, p.scalars, shift)

function den_isequal(da::DenFactors, db::DenFactors)::Bool
    length(da) == length(db) || return false
    @inbounds for i in eachindex(da)
        (da[i].second == db[i].second && isequal(da[i].first, db[i].first)) || return false
    end
    return true
end

function Base.isequal(a::RatFunc, b::RatFunc)::Bool
    den_isequal(a.den, b.den) && return isequal(a.num, b.num)
    return isequal(
        poly_mul_exact(a.num, den_product_poly(b.den)),
        poly_mul_exact(b.num, den_product_poly(a.den)),
    )
end
Base.:(==)(a::RatFunc, b::RatFunc) = isequal(a, b)

function Base.hash(r::RatFunc, h::UInt)
    for shift in Int64(0):Int64(7)
        ok_n, nv = fp2_eval_poly(r.num, shift)
        ok_n || continue
        dv, ok_d = FP2_ONE, true
        for (f, e) in r.den
            ok_f, fv = fp2_eval_poly(f, shift)
            if !ok_f || fv == FP2_ZERO
                ok_d = false
                break
            end
            dv = fp2_mul(dv, fp2_pow(fv, e))
        end
        ok_d || continue
        ok_inv, inv_dv = fp2_inv(dv)
        ok_inv && return hash(fp2_mul(nv, inv_dv), hash(:RatFunc, h))
    end
    return hash(:RatFuncDegenerate, h)
end

function canonical_expanded_ratfunc(r::RatFunc)::Tuple{Poly, Poly}
    c, prim_d = poly_primitive_content(den_product_poly(r.den))
    return (isone(c) ? r.num : coeff_as_poly(csr_poly_scale(r.num, inv(c))), prim_d)
end

function ratfunc_isless(a::RatFunc, b::RatFunc)::Bool
    den_isequal(a.den, b.den) && return poly_isless(a.num, b.num)
    na, da = canonical_expanded_ratfunc(a)
    nb, db = canonical_expanded_ratfunc(b)
    isequal(da, db) && return poly_isless(na, nb)
    isequal(poly_mul_exact(na, db), poly_mul_exact(nb, da)) && return false
    return poly_isless(da, db)
end

"""
    denominator_factors(c::ExactScalar) -> Vector{Pair{ExactScalar, Int}}

Return the canonical primitive denominator factors `(factor => multiplicity)` of a rational
function [`ExactScalar`](@ref), or an empty vector for polynomial and raw coefficients.

# Examples

```jldoctest
julia> using ExactScalars: denominator_factors

julia> @variables Δ g;

julia> c = ExactScalar(1) / (ExactScalar(Δ) - ExactScalar(g))^2;

julia> length(denominator_factors(c))
1
```

See also [`partial_fractions`](@ref).
"""
function denominator_factors(c::ExactScalar)::Vector{Pair{ExactScalar, Int}}
    t = coeff_tail(c)
    return t isa RatFunc ? Pair{ExactScalar, Int}[poly_coeff(f) => e for (f, e) in t.den] : Pair{ExactScalar, Int}[]
end

#########################
#  Univariate / Parametric Partial Fraction Decomposition
#########################

function poly_to_coeff_uni_typed(
        p::Poly, scalars::Vector{E}, var::RawExpression,
    )::Tuple{Bool, Vector{ExactScalar}} where {E <: ExactGaussian}
    n = length(scalars)
    n == 0 && return (true, ExactScalar[])
    vid = find_var_id(p, var)
    iszero(vid) && return (true, ExactScalar[from_csr_poly(p)])
    max_d = 0
    @inbounds for i in 1:n
        k = csr_find_var_in_term(p, i, vid)
        iszero(k) && continue
        e = p.exps[k]
        (isone(denominator(e)) && numerator(e) >= 0) || return (false, ExactScalar[])
        max_d = max(max_d, Int(numerator(e)))
    end
    buckets = [ScalarAccumulator() for _ in 0:max_d]
    @inbounds for i in 1:n
        k = csr_find_var_in_term(p, i, vid)
        d = iszero(k) ? 0 : Int(numerator(p.exps[k]))
        accumulate!(buckets[d + 1], csr_extract_term_coeff(p, scalars, i, k))
    end
    return (true, uni_trim!(ExactScalar[build(b) for b in buckets]))
end

poly_to_coeff_uni(p::Poly, var::RawExpression) = poly_to_coeff_uni_typed(p, p.scalars, var)

function coeff_uni_to_coeff(c::Vector{ExactScalar}, var_c::ExactScalar)::ExactScalar
    isempty(c) && return CNUM_ZERO
    acc = ScalarAccumulator(length(c))
    vpow = CNUM_ONE
    for ci in c
        accumulate!(acc, ci, vpow)
        vpow = vpow * var_c
    end
    return build(acc)
end

function coeff_uni_mul(a::Vector{ExactScalar}, b::Vector{ExactScalar})::Vector{ExactScalar}
    (isempty(a) || isempty(b)) && return ExactScalar[]
    out = fill(CNUM_ZERO, length(a) + length(b) - 1)
    for i in eachindex(a)
        iszero(a[i]) && continue
        for j in eachindex(b)
            iszero(b[j]) && continue
            out[i + j - 1] = out[i + j - 1] + a[i] * b[j]
        end
    end
    return uni_trim!(out)
end

function coeff_uni_sub_mul(a::Vector{ExactScalar}, q::Vector{ExactScalar}, b::Vector{ExactScalar})::Vector{ExactScalar}
    p = coeff_uni_mul(q, b)
    n = max(length(a), length(p))
    out = Vector{ExactScalar}(undef, n)
    @inbounds for i in 1:n
        ai = i <= length(a) ? a[i] : CNUM_ZERO
        pi = i <= length(p) ? p[i] : CNUM_ZERO
        out[i] = ai - pi
    end
    return uni_trim!(out)
end

coeff_uni_pow(a::Vector{ExactScalar}, n::Int)::Vector{ExactScalar} =
    binary_pow(coeff_uni_mul, ExactScalar[CNUM_ONE], a, n)

function coeff_uni_xgcd(
        a::Vector{ExactScalar}, b::Vector{ExactScalar},
    )::Tuple{Vector{ExactScalar}, Vector{ExactScalar}, Vector{ExactScalar}}
    r0, r1 = uni_trim!(copy(a)), uni_trim!(copy(b))
    s0, s1 = ExactScalar[CNUM_ONE], ExactScalar[]
    t0, t1 = ExactScalar[], ExactScalar[CNUM_ONE]
    while !isempty(r1)
        q, r2 = uni_divmod(r0, r1)
        r0, r1 = r1, r2
        s0, s1 = s1, coeff_uni_sub_mul(s0, q, s1)
        t0, t1 = t1, coeff_uni_sub_mul(t0, q, t1)
    end
    isempty(r0) && return (r0, s0, t0)
    inv_lead = inv(r0[end])
    for v in (r0, s0, t0), i in eachindex(v)
        v[i] = v[i] * inv_lead
    end
    return (r0, s0, t0)
end

function try_exact_gaussian_sqrt(c::ExactScalar)::Union{Nothing, ExactScalar}
    iszero(c) && return CNUM_ZERO
    t = c.tail
    z = t isa Native ? native_scalar(c) :
        (t isa Poly && is_constant_poly(t) ? poly_constant_scalar(t) : nothing)
    z isa ExactGaussian || return nothing
    a, b = Rational{BigInt}(z.re, z.den), Rational{BigInt}(z.im, z.den)
    if iszero(b)
        ok, r = exact_rational_root(abs(a), 1 // 2)
        return ok ? scalar_coeff(a > 0 ? BigExactComplex(r, 0 // 1) : BigExactComplex(0 // 1, r)) : nothing
    end
    ok_n, d = exact_rational_root(a * a + b * b, 1 // 2)
    ok_n || return nothing
    ok_re, rr = exact_rational_root((d + a) // 2, 1 // 2)
    ok_im, ri = ok_re ? exact_rational_root((d - a) // 2, 1 // 2) : (false, 0 // 1)
    return ok_im ? scalar_coeff(BigExactComplex(rr, b > 0 ? ri : -ri)) : nothing
end

function split_quadratic_factor(f::Vector{ExactScalar})::Vector{Pair{Vector{ExactScalar}, Int}}
    length(f) == 3 || return Pair{Vector{ExactScalar}, Int}[f => 1]
    root_disc = try_exact_gaussian_sqrt(f[2] * f[2] - to_cnum(4) * f[1])
    root_disc === nothing && return Pair{Vector{ExactScalar}, Int}[f => 1]
    r1 = (-f[2] + root_disc) * CNUM_HALF
    r2 = (-f[2] - root_disc) * CNUM_HALF
    return isequal(r1, r2) ? Pair{Vector{ExactScalar}, Int}[ExactScalar[-r1, CNUM_ONE] => 2] :
        Pair{Vector{ExactScalar}, Int}[ExactScalar[-r1, CNUM_ONE] => 1, ExactScalar[-r2, CNUM_ONE] => 1]
end

function coeff_uni_squarefree(f::Vector{ExactScalar})::Vector{Pair{Vector{ExactScalar}, Int}}
    fm = uni_monic!(copy(f))
    length(fm) <= 1 && return Pair{Vector{ExactScalar}, Int}[]
    df = uni_trim!(ExactScalar[fm[i] * to_cnum(i - 1) for i in 2:length(fm)])
    g = uni_gcd(fm, df)
    length(g) <= 1 && return split_quadratic_factor(fm)
    w, _ = uni_divmod(fm, g)
    out = Pair{Vector{ExactScalar}, Int}[]
    i = 1
    while length(w) > 1
        y = uni_gcd(w, g)
        z, _ = uni_divmod(w, y)
        if length(z) > 1
            for (sf, sm) in split_quadratic_factor(uni_monic!(z))
                push!(out, sf => (sm * i))
            end
        end
        w = y
        g, _ = uni_divmod(g, y)
        i += 1
    end
    return out
end

function merge_coprime_step!(work::Vector{Pair{Vector{ExactScalar}, Int}})::Bool
    for i in 1:length(work)
        fi, ei = work[i]
        (ei <= 0 || length(fi) <= 1) && continue
        for j in (i + 1):length(work)
            fj, ej = work[j]
            (ej <= 0 || length(fj) <= 1) && continue
            g = uni_gcd(fi, fj)
            if length(g) > 1
                work[i] = uni_monic!(uni_divmod(fi, g)[1]) => ei
                work[j] = uni_monic!(uni_divmod(fj, g)[1]) => ej
                push!(work, g => (ei + ej))
                return true
            end
        end
    end
    return false
end

function merge_coprime_uni_factors(
        factors::Vector{Pair{Vector{ExactScalar}, Int}},
    )::Vector{Pair{Vector{ExactScalar}, Int}}
    work = Pair{Vector{ExactScalar}, Int}[uni_monic!(copy(f)) => e for (f, e) in factors if length(f) > 1 && e > 0]
    while merge_coprime_step!(work)
        filter!(p -> p.second > 0 && length(p.first) > 1, work)
    end
    return work
end

function clear_uni_denominators(qi::Vector{ExactScalar})::Tuple{ExactScalar, Vector{ExactScalar}}
    neg_exps = Dict{RawExpression, Int}()
    den_lcm = Dict{Poly, Int}()
    for ci in qi
        t = coeff_tail(ci)
        p = t isa Poly ? t : (t isa RatFunc ? t.num : nothing)
        if p !== nothing
            @inbounds for k in eachindex(p.exps)
                e = p.exps[k]
                if isone(denominator(e)) && numerator(e) < 0
                    v = p.vars[p.var_ids[k]]
                    neg_exps[v] = max(get(neg_exps, v, 0), -Int(numerator(e)))
                end
            end
        end
        if t isa RatFunc
            for (f, e) in t.den
                den_lcm[f] = max(get(den_lcm, f, 0), e)
            end
        end
    end
    (isempty(neg_exps) && isempty(den_lcm)) && return (CNUM_ONE, qi)
    scale = isempty(den_lcm) ? CNUM_ONE : poly_coeff(den_product_poly(collect(den_lcm)))
    if !isempty(neg_exps)
        syms = collect(keys(neg_exps))
        exps = Rational{Int}[neg_exps[v] // 1 for v in syms]
        scale = scale * csr_single_term_coeff(EXACT_ONE, syms, exps)
    end
    return (scale, ExactScalar[ci * scale for ci in qi])
end

"""
    partial_fractions(c::ExactScalar, var) -> Vector{ExactScalar}

Decompose a rational function `c` into partial fractions in `var`.

Returns the polynomial part plus proper partial fractions over squarefree coprime powers of
denominator factors in `var`, preserving arbitrary symbolic coefficients in other
parameters. The returned terms satisfy `sum(partial_fractions(c, var)) == c`.

# Examples

```jldoctest
julia> @variables ω Δ;

julia> c = ExactScalar(1) / ExactScalar(ω - Δ) / ExactScalar(ω + Δ);

julia> parts = partial_fractions(c, ω);

julia> length(parts) == 2 && sum(parts) == c
true
```

See also [`denominator_factors`](@ref), [`series`](@ref).
"""
function partial_fractions(c::ExactScalar, var)::Vector{ExactScalar}
    iszero(c) && return ExactScalar[]
    atom = unwrap_var_atom(var)
    var_c = atom_coeff(atom)
    t = coeff_tail(c)
    t isa Native && return ExactScalar[c]
    (t isa Poly || t isa RatFunc) ||
        throw(ArgumentError("partial_fractions requires a polynomial or rational function ExactScalar, got `$c`"))
    num_poly, den = t isa Poly ? (t, EMPTY_DEN) : (t.num, t.den)
    const_den = DenFactors()
    raw_factors = Pair{Vector{ExactScalar}, Int}[]
    lead_scale = CNUM_ONE
    for (f, e) in den
        if iszero(find_var_id(f, atom))
            push!(const_den, f => e)
        else
            ok, fu = poly_to_coeff_uni(f, atom)
            ok || throw(ArgumentError("denominator factor is not polynomial in `$var`"))
            lead_scale = lead_scale * (fu[end]^e)
            for (sq, mult) in coeff_uni_squarefree(fu)
                push!(raw_factors, sq => (mult * e))
            end
        end
    end
    ok_num, num_uni = poly_to_coeff_uni(num_poly, atom)
    if !ok_num
        min_e = csr_min_exponent(num_poly, atom)
        (isone(denominator(min_e)) && numerator(min_e) < 0) ||
            throw(ArgumentError("partial_fractions requires integer powers of `$var`, got `$c`"))
        k = -Int(numerator(min_e))
        ok_shifted, num_uni = poly_to_coeff_uni(
            coeff_as_poly(poly_coeff(num_poly) * pow_cnum_integer(var_c, k)), atom,
        )
        ok_shifted || throw(ArgumentError("numerator is not polynomial in `$atom`"))
        push!(raw_factors, ExactScalar[CNUM_ZERO, CNUM_ONE] => k)
    end
    isempty(raw_factors) && return ExactScalar[c]
    const_scale = isempty(const_den) ? inv(lead_scale) :
        inv(lead_scale) * ratfunc_build(POLY_ONE, const_den)
    factors = merge_coprime_uni_factors(raw_factors)
    isempty(factors) && return ExactScalar[coeff_uni_to_coeff(num_uni, var_c) * const_scale]
    powers = Vector{ExactScalar}[coeff_uni_pow(f, m) for (f, m) in factors]
    total_den = foldl(coeff_uni_mul, powers; init = ExactScalar[CNUM_ONE])
    poly_quot, rem = uni_divmod(num_uni, total_den)
    out = ExactScalar[]
    if !isempty(poly_quot)
        p_c = coeff_uni_to_coeff(poly_quot, var_c) * const_scale
        iszero(p_c) || push!(out, p_c)
    end
    isempty(rem) && return out
    nf = length(factors)
    for i in 1:nf
        qi, mi = factors[i]
        ai = powers[i]
        rem_i = if nf == 1
            rem
        else
            _, _, t_bez = coeff_uni_xgcd(ai, uni_divmod(total_den, ai)[1])
            uni_divmod(coeff_uni_mul(rem, t_bez), ai)[2]
        end
        qi_scale, qi_cleared = clear_uni_denominators(qi)
        qi_c = coeff_uni_to_coeff(qi_cleared, var_c)
        cur = rem_i
        for k in 0:(mi - 1)
            isempty(cur) && break
            cur, ck = uni_divmod(cur, qi)
            isempty(ck) && continue
            p_exp = mi - k
            num_c = coeff_uni_to_coeff(ck, var_c) * const_scale
            isone(qi_scale) || (num_c = num_c * pow_cnum_integer(qi_scale, p_exp))
            iszero(num_c) || push!(out, num_c / pow_cnum_integer(qi_c, p_exp))
        end
    end
    return out
end
