# Exact formal Taylor, Laurent, and Puiseux series expansion directly on `Coeff`.
#
# Handles polynomials, `RatFunc` denominators `(D_0 + δD)^(-k)`, fractional powers
# `(c_0 + δ)^r`, and analytic unary calls (`expim`, `exp`, `cos`, `sin`, `cosh`, `sinh`,
# `log`) without leaving exact `Coeff` arithmetic.

function series_single_weight(atom::RawExpression)::WeightTable
    return WeightTable([Pair{RawExpression, Rational{Int}}(atom, 1 // 1)])
end

function series_eval_at_zero(c::Coeff, atom::RawExpression)::Coeff
    return substitute_cnum(c, ScalarRules(atom => RAW_ZERO))
end

function series_extract_leading(
        p::Poly, atom::RawExpression,
    )::Tuple{Rational{Int}, Coeff, Coeff}
    # Split `p = atom^p0 * (lead + rest)` where `lead` is independent of `atom` and nonzero,
    # and every term in `rest` has strictly positive `atom`-exponent.
    p0 = csr_extremal_exponent(p, atom, false)
    shifted = iszero(p0) ? poly_coeff(p) : poly_coeff(p) * factor_cnum(atom, -p0)
    lead = truncate_exponent(shifted, atom; min = 0 // 1, max = 0 // 1)
    rest = shifted - lead
    return (p0, lead, rest)
end

function series_poly_has_nested_var(p::Poly, atom::RawExpression)::Bool
    @inbounds for v in p.vars
        v === atom && continue
        raw_depends_on(v, atom) && return true
    end
    return false
end

function series_binomial_one_plus_u(
        u::Coeff,
        r::Rational{Int},
        wt::WeightTable,
        max_order::Rational{Int},
    )::Coeff
    max_order < 0 && return CNUM_ZERO
    iszero(u) && return CNUM_ONE
    iszero(r) && return CNUM_ONE
    u_min, _ = weighted_order_bounds(u, wt)
    u_min > 0 || throw(
        ArgumentError("series expansion of `(1 + u)^r` requires strictly positive order in `u`"),
    )
    max_k = Int(floor(Int, max_order / u_min))
    acc = CNUM_ONE
    u_pow = CNUM_ONE
    binom = BigExactComplex(1, 0)
    for k in 1:max_k
        num_factor = BigExactComplex(numerator(r) - (k - 1) * denominator(r), 0)
        den_factor = BigExactComplex(k * denominator(r), 0)
        binom = binom * num_factor * inv(den_factor)
        iszero(binom) && break
        u_pow = mul_truncated_parsed(u_pow, u, wt, max_order)
        iszero(u_pow) && break
        acc = acc + scalar_coeff(binom) * u_pow
    end
    return acc
end

function series_exp_u(
        u::Coeff, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    max_order < 0 && return CNUM_ZERO
    iszero(u) && return CNUM_ONE
    u_min, _ = weighted_order_bounds(u, wt)
    u_min > 0 || throw(ArgumentError("series expansion of `exp(u)` requires positive order in `u`"))
    max_k = Int(floor(Int, max_order / u_min))
    acc = CNUM_ONE
    u_pow = CNUM_ONE
    fact = BigInt(1)
    for k in 1:max_k
        fact *= k
        u_pow = mul_truncated_parsed(u_pow, u, wt, max_order)
        iszero(u_pow) && break
        acc = acc + scalar_coeff(unsafe_gaussian(BigInt(1), BigInt(0), fact)) * u_pow
    end
    return acc
end

function series_cos_sin_u(
        u::Coeff, wt::WeightTable, max_order::Rational{Int}, hyperbolic::Bool,
    )::Tuple{Coeff, Coeff}
    max_order < 0 && return (CNUM_ZERO, CNUM_ZERO)
    iszero(u) && return (CNUM_ONE, CNUM_ZERO)
    u_min, _ = weighted_order_bounds(u, wt)
    u_min > 0 || throw(ArgumentError("series expansion of trig/hyperbolic call requires positive order in `u`"))
    max_k = Int(floor(Int, max_order / u_min))
    c_acc = CNUM_ONE
    s_acc = CNUM_ZERO
    u_pow = CNUM_ONE
    fact = BigInt(1)
    for k in 1:max_k
        fact *= k
        u_pow = mul_truncated_parsed(u_pow, u, wt, max_order)
        iszero(u_pow) && break
        inv_fact = scalar_coeff(unsafe_gaussian(BigInt(1), BigInt(0), fact))
        if iseven(k)
            sign_k = (!hyperbolic && isodd(k ÷ 2)) ? -inv_fact : inv_fact
            c_acc = c_acc + sign_k * u_pow
        else
            sign_k = (!hyperbolic && isodd((k - 1) ÷ 2)) ? -inv_fact : inv_fact
            s_acc = s_acc + sign_k * u_pow
        end
    end
    return (c_acc, s_acc)
end

function series_log_one_plus_u(
        u::Coeff, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    max_order <= 0 && return CNUM_ZERO
    iszero(u) && return CNUM_ZERO
    u_min, _ = weighted_order_bounds(u, wt)
    u_min > 0 || throw(ArgumentError("series expansion of `log(1 + u)` requires positive order in `u`"))
    max_k = Int(floor(Int, max_order / u_min))
    acc = CNUM_ZERO
    u_pow = CNUM_ONE
    for k in 1:max_k
        u_pow = mul_truncated_parsed(u_pow, u, wt, max_order)
        iszero(u_pow) && break
        coeff_k = scalar_coeff(unsafe_gaussian(isodd(k) ? 1 : -1, 0, k))
        acc = acc + coeff_k * u_pow
    end
    return acc
end

function series_unary_call(
        @nospecialize(op), arg::Coeff, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    max_order < 0 && return CNUM_ZERO
    arg_s = series_inner(arg, atom, wt, max_order)
    a0 = truncate_order_parsed(arg_s, wt, 0 // 1, 0 // 1)
    delta = arg_s - a0
    if !iszero(delta)
        dmin, _ = weighted_order_bounds(delta, wt)
        dmin > 0 || throw(
            ArgumentError("cannot expand `$op($arg)` around `$atom = 0`: argument has negative order $dmin"),
        )
    end
    if op === expim
        base_phase = iszero(a0) ? CNUM_ONE : expim(a0)
        return base_phase * series_exp_u(CNUM_IM * delta, wt, max_order)
    elseif op === cis
        base_phase = iszero(a0) ? CNUM_ONE : expim(a0)
        return base_phase * series_exp_u(CNUM_IM * delta, wt, max_order)
    elseif op === exp
        base_val = iszero(a0) ? CNUM_ONE : to_cnum(exp(to_num(a0)))
        return base_val * series_exp_u(delta, wt, max_order)
    elseif op === cos || op === sin
        cd, sd = series_cos_sin_u(delta, wt, max_order, false)
        if iszero(a0)
            return op === cos ? cd : sd
        end
        ca = to_cnum(cos(to_num(a0)))
        sa = to_cnum(sin(to_num(a0)))
        return op === cos ? (ca * cd - sa * sd) : (sa * cd + ca * sd)
    elseif op === cosh || op === sinh
        cd, sd = series_cos_sin_u(delta, wt, max_order, true)
        if iszero(a0)
            return op === cosh ? cd : sd
        end
        ca = to_cnum(cosh(to_num(a0)))
        sa = to_cnum(sinh(to_num(a0)))
        return op === cosh ? (ca * cd + sa * sd) : (sa * cd + ca * sd)
    elseif op === log
        iszero(a0) && throw(ArgumentError("cannot expand `log($arg)` around `$atom = 0`: logarithmic singularity"))
        base_log = isone(a0) ? CNUM_ZERO : to_cnum(log(to_num(a0)))
        u = delta / a0
        return base_log + series_log_one_plus_u(u, wt, max_order)
    end
    throw(ArgumentError("unsupported unary operation `$op` in `series`"))
end

function series_pow_coeff(
        base::Coeff,
        r::Rational{Int},
        atom::RawExpression,
        wt::WeightTable,
        max_order::Rational{Int},
    )::Coeff
    iszero(r) && return max_order >= 0 ? CNUM_ONE : CNUM_ZERO
    iszero(base) && return r > 0 ? CNUM_ZERO : throw(DivideError())
    if isone(denominator(r))
        n = Int(numerator(r))
        if n >= 0
            # Find minimum order of base to compute needed precision.
            b0 = series_inner(base, atom, wt, max_order)
            iszero(b0) && return CNUM_ZERO
            bmin, _ = weighted_order_bounds(b0, wt)
            need = max_order - (n - 1) * bmin
            bs = need > max_order ? series_inner(base, atom, wt, need) : b0
            return series_int_pow(bs, n, wt, max_order)
        end
    end
    # General rational or negative integer power: factor out leading `atom^p0 * c0`.
    # First obtain the leading term of `base`.
    probe_order = max(0 // 1, max_order)
    bs_probe = series_inner(base, atom, wt, probe_order)
    if iszero(bs_probe)
        # Base starts at order > probe_order; try a higher probe if base is polynomial/ratfunc.
        t = coeff_tail(base)
        if t isa Poly || t isa RatFunc
            bmin, _ = weighted_order_bounds(base, wt)
            bs_probe = series_inner(base, atom, wt, bmin)
        else
            return CNUM_ZERO
        end
    end
    bmin, _ = weighted_order_bounds(bs_probe, wt)
    shift = r * bmin
    budget = max_order - shift
    budget < 0 && return CNUM_ZERO
    bs = series_inner(base, atom, wt, bmin + budget)
    shifted = iszero(bmin) ? bs : bs * factor_cnum(atom, -bmin)
    c0 = truncate_order_parsed(shifted, wt, 0 // 1, 0 // 1)
    iszero(c0) && throw(ArgumentError("failed to extract nonzero leading term in `series`"))
    u = (shifted - c0) / c0
    u_trunc = truncate_order_parsed(u, wt, nothing, budget)
    c0_pow = isone(denominator(r)) ? pow_cnum_integer(c0, Int(numerator(r))) : c0^r
    var_pow = iszero(shift) ? CNUM_ONE : factor_cnum(atom, shift)
    series_part = series_binomial_one_plus_u(u_trunc, r, wt, budget)
    return truncate_order_parsed(c0_pow * var_pow * series_part, wt, nothing, max_order)
end

function series_int_pow(
        base::Coeff, n::Int, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    n == 0 && return max_order >= 0 ? CNUM_ONE : CNUM_ZERO
    n == 1 && return truncate_order_parsed(base, wt, nothing, max_order)
    res = CNUM_ONE
    cur = base
    k = n
    while k > 0
        if isodd(k)
            res = mul_truncated_parsed(res, cur, wt, max_order)
        end
        k >>= 1
        if k > 0
            cur = mul_truncated_parsed(cur, cur, wt, max_order)
        end
    end
    return res
end

function series_atom(
        v::RawExpression, e::Rational{Int}, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    v === atom && return factor_cnum(atom, e)
    raw_depends_on(v, atom) || return factor_cnum(v, e)
    if SymbolicUtils.iscall(v)
        op = SymbolicUtils.operation(v)
        args = SymbolicUtils.arguments(v)
        if length(args) == 1
            if op === conj
                inner = series_inner(to_cnum(only(args)), atom, wt, max_order)
                return series_pow_coeff(conj(inner), e, atom, wt, max_order)
            end
            inner = series_unary_call(op, to_cnum(only(args)), atom, wt, max_order)
            return isone(e) ? inner : series_pow_coeff(inner, e, atom, wt, max_order)
        end
    end
    throw(ArgumentError("cannot expand atom `$v` in `series` with respect to `$atom`"))
end

function series_poly_with_nested(
        p::Poly, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    # Expand each monomial whose atoms depend on `atom`.
    terms = poly_to_terms(p)
    acc = CNUM_ZERO
    for m in terms
        term = scalar_coeff(monomial_scalar(m))
        # First accumulate direct `atom` exponent to know the shifted budget for nested atoms.
        direct_e = 0 // 1
        other = CNUM_ONE
        nested_idx = Int[]
        @inbounds for i in eachindex(m.syms)
            s = m.syms[i]
            e = m.exps[i]
            if s === atom
                direct_e += e
            elseif raw_depends_on(s, atom)
                push!(nested_idx, i)
            else
                other = other * factor_cnum(s, e)
            end
        end
        budget = max_order - direct_e
        budget < 0 && continue
        nested_prod = CNUM_ONE
        for idx in nested_idx
            fac = series_atom(m.syms[idx], m.exps[idx], atom, wt, budget)
            nested_prod = mul_truncated_parsed(nested_prod, fac, wt, budget)
            iszero(nested_prod) && break
        end
        iszero(nested_prod) && continue
        var_fac = iszero(direct_e) ? CNUM_ONE : factor_cnum(atom, direct_e)
        acc = acc + truncate_order_parsed(term * other * var_fac * nested_prod, wt, nothing, max_order)
    end
    return acc
end

function series_ratfunc(
        r::RatFunc, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    # Expand denominator factors first to find total leading shift `den_shift`.
    den_shift = 0 // 1
    den_expanded = Vector{Tuple{Coeff, Int, Rational{Int}, Coeff}}(undef, length(r.den))
    for (idx, (f, e)) in enumerate(r.den)
        if !poly_depends_on(f, atom)
            den_expanded[idx] = (CNUM_ZERO, e, 0 // 1, poly_coeff(f))
            continue
        end
        if series_poly_has_nested_var(f, atom)
            # Fall back to general power expansion on expanded factor.
            f_probe = series_poly_with_nested(f, atom, wt, max(0 // 1, max_order))
            iszero(f_probe) && throw(ArgumentError("zero denominator factor in `series`"))
            p0, _ = weighted_order_bounds(f_probe, wt)
            den_shift += e * p0
            den_expanded[idx] = (poly_coeff(f), e, p0, CNUM_ZERO)
        else
            p0, lead, rest = series_extract_leading(f, atom)
            den_shift += e * p0
            den_expanded[idx] = (rest, e, p0, lead)
        end
    end
    # Numerator leading order determines denominator expansion budget.
    num_budget = max_order + den_shift
    num_series = series_poly(r.num, atom, wt, num_budget)
    iszero(num_series) && return CNUM_ZERO
    num_min, _ = weighted_order_bounds(num_series, wt)
    inv_den_budget = max_order - (num_min - den_shift)
    inv_den_budget < 0 && return CNUM_ZERO

    # Build inverse of each denominator factor truncated to `inv_den_budget` (above `-e*p0`).
    acc = num_series
    # Shift numerator by `-den_shift` so we work directly in target order `max_order`.
    if !iszero(den_shift)
        acc = acc * factor_cnum(atom, -den_shift)
    end
    for (rest_or_f, e, p0, lead) in den_expanded
        if iszero(lead)
            # Nested-var denominator factor: expand `f^(-e)` directly.
            inv_f = series_pow_coeff(rest_or_f, Rational{Int}(-e), atom, wt, max_order - (num_min - den_shift) - e * p0)
            # Undo the `-e*p0` shift already applied to `acc`.
            if !iszero(p0)
                inv_f = inv_f * factor_cnum(atom, e * p0)
            end
            acc = mul_truncated_parsed(acc, inv_f, wt, max_order)
        elseif iszero(rest_or_f)
            # Pure constant factor in `atom`.
            acc = acc / pow_cnum_integer(lead, e)
        else
            u = rest_or_f / lead
            u_trunc = truncate_order_parsed(u, wt, nothing, inv_den_budget)
            inv_lead = inv(pow_cnum_integer(lead, e))
            inv_fac = inv_lead * series_binomial_one_plus_u(u_trunc, Rational{Int}(-e), wt, inv_den_budget)
            acc = mul_truncated_parsed(acc, inv_fac, wt, max_order)
        end
        iszero(acc) && return CNUM_ZERO
    end
    return truncate_order_parsed(acc, wt, nothing, max_order)
end

function series_poly(
        p::Poly, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    if series_poly_has_nested_var(p, atom)
        return series_poly_with_nested(p, atom, wt, max_order)
    end
    return csr_truncate_weighted(p, wt, nothing, max_order)
end

function series_raw(
        x::RawExpression, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    if !raw_depends_on(x, atom)
        return max_order >= 0 ? to_cnum(x) : CNUM_ZERO
    end
    x === atom && return max_order >= 1 ? factor_cnum(atom, 1 // 1) : CNUM_ZERO
    SymbolicUtils.iscall(x) || return to_cnum(x)
    op = SymbolicUtils.operation(x)
    args = SymbolicUtils.arguments(x)
    if op === (+)
        acc = CNUM_ZERO
        for a in args
            acc = acc + series_raw(a, atom, wt, max_order)
        end
        return acc
    elseif op === (-)
        length(args) == 1 && return -series_raw(args[1], atom, wt, max_order)
        return series_raw(args[1], atom, wt, max_order) - series_raw(args[2], atom, wt, max_order)
    elseif op === (*)
        # Expand each factor up to a sufficient budget; compute min orders first.
        n = length(args)
        facs = Vector{Coeff}(undef, n)
        mins = Vector{Rational{Int}}(undef, n)
        for i in 1:n
            ci = to_cnum(args[i])
            f_probe = series_inner(ci, atom, wt, max(0 // 1, max_order))
            if iszero(f_probe)
                return CNUM_ZERO
            end
            mins[i], _ = weighted_order_bounds(f_probe, wt)
            facs[i] = ci
        end
        total_min = sum(mins)
        total_min > max_order && return CNUM_ZERO
        acc = CNUM_ONE
        for i in 1:n
            budget = max_order - (total_min - mins[i])
            fi = series_inner(facs[i], atom, wt, budget)
            acc = mul_truncated_parsed(acc, fi, wt, max_order)
            iszero(acc) && return CNUM_ZERO
        end
        return acc
    elseif op === (/) && length(args) == 2
        num_c = to_cnum(args[1])
        den_c = to_cnum(args[2])
        inv_den = series_pow_coeff(den_c, -1 // 1, atom, wt, max(0 // 1, max_order))
        # Re-evaluate numerator & inverse denominator with mutual min-order shifts.
        n_probe = series_inner(num_c, atom, wt, max(0 // 1, max_order))
        iszero(n_probe) && return CNUM_ZERO
        n_min, _ = weighted_order_bounds(n_probe, wt)
        d_min, _ = weighted_order_bounds(inv_den, wt)
        n_min + d_min > max_order && return CNUM_ZERO
        n_ser = series_inner(num_c, atom, wt, max_order - d_min)
        d_ser = series_pow_coeff(den_c, -1 // 1, atom, wt, max_order - n_min)
        return mul_truncated_parsed(n_ser, d_ser, wt, max_order)
    elseif op === (^) && length(args) == 2
        base_c = to_cnum(args[1])
        if is_const_int(args[2])
            return series_pow_coeff(base_c, Rational{Int}(const_int(args[2])), atom, wt, max_order)
        elseif is_rational_exponent(args[2])
            return series_pow_coeff(base_c, rational_exponent(args[2]), atom, wt, max_order)
        end
        throw(ArgumentError("non-rational exponent in `series` for `$x`"))
    elseif op === sqrt && length(args) == 1
        return series_pow_coeff(to_cnum(only(args)), 1 // 2, atom, wt, max_order)
    elseif op === cbrt && length(args) == 1
        return series_pow_coeff(to_cnum(only(args)), 1 // 3, atom, wt, max_order)
    elseif length(args) == 1
        if op === conj
            return conj(series_raw(only(args), atom, wt, max_order))
        end
        return series_unary_call(op, to_cnum(only(args)), atom, wt, max_order)
    end
    throw(ArgumentError("unsupported expression `$x` in `series`"))
end

function series_inner(
        c::Coeff, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    iszero(c) && return CNUM_ZERO
    t = coeff_tail(c)
    if t isa Native
        return max_order >= 0 ? c : CNUM_ZERO
    elseif t isa Poly
        return series_poly(t, atom, wt, max_order)
    elseif t isa RatFunc
        return series_ratfunc(t, atom, wt, max_order)
    end
    return series_raw((t::RawSymbolicCoeff).expr, atom, wt, max_order)
end

"""
    series(c, var, order; min_order = nothing) -> Coeff

Expand `c` as an exact formal Taylor, Laurent, or Puiseux series in `var` around `var = 0`
up to `var^order` (retaining exponents `<= order`, and `>= min_order` when supplied).

Handles polynomials, `RatFunc` denominators `(D_0 + δD)^(-k)`, fractional powers
`(c_0 + δ)^r`, and analytic calls (`expim`, `exp`, `cos`, `sin`, `cosh`, `sinh`, `log`).
"""
function series(
        c::Coeff,
        var,
        order::Union{Integer, Rational};
        min_order::Union{Nothing, Integer, Rational} = nothing,
    )::Coeff
    atom = unwrap_var_atom(var)
    wt = series_single_weight(atom)
    max_r = Rational{Int}(order)
    min_r = min_order === nothing ? nothing : Rational{Int}(min_order)
    min_r !== nothing && min_r > max_r && return CNUM_ZERO
    res = series_inner(c, atom, wt, max_r)
    return min_r === nothing ? res : truncate_order_parsed(res, wt, min_r, max_r)
end

series(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, var, order::Union{Integer, Rational}; min_order::Union{Nothing, Integer, Rational} = nothing) =
    series(to_cnum(x), var, order; min_order)
