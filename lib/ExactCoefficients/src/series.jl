# Exact formal Taylor, Laurent, and Puiseux series expansion directly on `Coeff`.
#
# Handles polynomials, `RatFunc` denominators `(D_0 + δD)^(-k)`, fractional powers
# `(c_0 + δ)^r`, and analytic unary calls (`expim`, `exp`, `cos`, `sin`, `cosh`, `sinh`,
# `log`) without leaving exact `Coeff` arithmetic.

function series_single_weight(atom::RawExpression)::WeightTable
    return WeightTable([Pair{RawExpression, Rational{Int}}(atom, 1 // 1)])
end

function series_leading_order(
        c::Coeff, atom::RawExpression, wt::WeightTable, hint::Rational{Int},
    )::Union{Nothing, Rational{Int}}
    iszero(c) && return nothing
    t = coeff_tail(c)
    if t isa Native
        return 0 // 1
    elseif t isa Poly && !series_poly_has_nested_var(t, atom)
        lo, _ = csr_weighted_bounds(t, wt)
        return lo
    elseif t isa RatFunc
        if !series_poly_has_nested_var(t.num, atom) &&
                !any(p -> series_poly_has_nested_var(p.first, atom), t.den)
            lo_n, _ = csr_weighted_bounds(t.num, wt)
            lo_d = 0 // 1
            for (f, e) in t.den
                lf, _ = csr_weighted_bounds(f, wt)
                lo_d += e * lf
            end
            return lo_n - lo_d
        end
    end
    probe = max(0 // 1, hint)
    for _ in 1:6
        s = series_inner(c, atom, wt, probe)
        if !iszero(s)
            lo, _ = order_bounds(s, wt)
            return lo
        end
        probe = probe <= 0 ? 2 // 1 : probe * 2
    end
    return nothing
end

function series_mul_shifted(
        a::Coeff, a_min::Rational{Int},
        b::Coeff, b_min::Rational{Int},
        atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    (iszero(a) || iszero(b)) && return CNUM_ZERO
    total_min = a_min + b_min
    total_min > max_order && return CNUM_ZERO
    if a_min >= 0 && b_min >= 0
        return mul_truncated_parsed(a, b, wt, max_order)
    end
    a_sh = iszero(a_min) ? a : a * factor_cnum(atom, -a_min)
    b_sh = iszero(b_min) ? b : b * factor_cnum(atom, -b_min)
    prod_sh = mul_truncated_parsed(a_sh, b_sh, wt, max_order - total_min)
    iszero(prod_sh) && return CNUM_ZERO
    return iszero(total_min) ? prod_sh : prod_sh * factor_cnum(atom, total_min)
end

function series_extract_leading(
        p::Poly, atom::RawExpression,
    )::Tuple{Rational{Int}, Coeff, Coeff}
    # Split `p = atom^p0 * (lead + rest)` where `lead` is independent of `atom` and nonzero,
    # and every term in `rest` has strictly positive `atom`-exponent.
    p0 = csr_extremal_exponent(p, atom, false)
    shifted = iszero(p0) ? poly_coeff(p) : poly_coeff(p) * factor_cnum(atom, -p0)
    lead = truncate_order(shifted, atom; min = 0 // 1, max = 0 // 1)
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
    u_min, _ = order_bounds(u, wt)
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
    u_min, _ = order_bounds(u, wt)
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
    u_min, _ = order_bounds(u, wt)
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
    u_min, _ = order_bounds(u, wt)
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

function series_unary_base_arg(a0::Coeff)
    if cnum_is_real(a0)
        if !is_native(a0)
            return real(to_num(a0))
        end
        s = native_scalar(a0)
        real(s) > 0 && return real(to_num(a0))
    end
    return to_num(a0)
end

function series_unary_call(
        @nospecialize(op), arg::Coeff, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::Coeff
    probe_order = max(0 // 1, max_order)
    arg_s = series_inner(arg, atom, wt, probe_order)
    a0 = truncate_order_parsed(arg_s, wt, 0 // 1, 0 // 1)
    delta = arg_s - a0
    if !iszero(delta)
        dmin, _ = order_bounds(delta, wt)
        dmin > 0 || throw(
            ArgumentError("cannot expand `$op($arg)` around `$atom = 0`: argument has negative order $dmin"),
        )
    end
    if op === log && iszero(a0)
        throw(ArgumentError("cannot expand `log($arg)` around `$atom = 0`: logarithmic singularity"))
    end
    max_order < 0 && return CNUM_ZERO
    if op === expim || op === cis
        base_phase = iszero(a0) ? CNUM_ONE : expim(a0)
        return base_phase * series_exp_u(CNUM_IM * delta, wt, max_order)
    elseif op === exp
        base_val = iszero(a0) ? CNUM_ONE : to_cnum(exp(series_unary_base_arg(a0)))
        return base_val * series_exp_u(delta, wt, max_order)
    elseif op === cos || op === sin
        cd, sd = series_cos_sin_u(delta, wt, max_order, false)
        if iszero(a0)
            return op === cos ? cd : sd
        end
        a0_arg = cnum_is_real(a0) ? real(to_num(a0)) : to_num(a0)
        ca = to_cnum(cos(a0_arg))
        sa = to_cnum(sin(a0_arg))
        return op === cos ? (ca * cd - sa * sd) : (sa * cd + ca * sd)
    elseif op === cosh || op === sinh
        cd, sd = series_cos_sin_u(delta, wt, max_order, true)
        if iszero(a0)
            return op === cosh ? cd : sd
        end
        a0_arg = cnum_is_real(a0) ? real(to_num(a0)) : to_num(a0)
        ca = to_cnum(cosh(a0_arg))
        sa = to_cnum(sinh(a0_arg))
        return op === cosh ? (ca * cd + sa * sd) : (sa * cd + ca * sd)
    elseif op === log
        base_log = isone(a0) ? CNUM_ZERO : to_cnum(log(series_unary_base_arg(a0)))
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
    bmin = series_leading_order(base, atom, wt, max_order)
    if bmin === nothing
        return r > 0 ? CNUM_ZERO : throw(DivideError())
    end
    shift = r * bmin
    budget = max_order - shift
    budget < 0 && return CNUM_ZERO
    if isone(denominator(r))
        n = Int(numerator(r))
        if n >= 0
            bs = series_inner(base, atom, wt, bmin + budget)
            return series_int_pow(bs, n, bmin, atom, wt, max_order)
        end
    end
    # General rational or negative integer power: factor out leading `atom^bmin * c0`.
    bs = series_inner(base, atom, wt, bmin + budget)
    shifted = iszero(bmin) ? bs : bs * factor_cnum(atom, -bmin)
    c0 = truncate_order_parsed(shifted, wt, 0 // 1, 0 // 1)
    iszero(c0) && throw(ArgumentError("failed to extract nonzero leading term in `series`"))
    u = (shifted - c0) / c0
    u_trunc = truncate_order_parsed(u, wt, nothing, budget)
    c0_pow = isone(denominator(r)) ? pow_cnum_integer(c0, Int(numerator(r))) : c0^r
    var_pow = iszero(shift) ? CNUM_ONE : factor_cnum(atom, shift)
    series_part = series_binomial_one_plus_u(u_trunc, r, wt, budget)
    return c0_pow * var_pow * series_part
end

function series_int_pow(
        base::Coeff, n::Int, bmin::Rational{Int}, atom::RawExpression, wt::WeightTable,
        max_order::Rational{Int},
    )::Coeff
    n == 0 && return max_order >= 0 ? CNUM_ONE : CNUM_ZERO
    n == 1 && return truncate_order_parsed(base, wt, nothing, max_order)
    if bmin < 0
        shift = n * bmin
        budget = max_order - shift
        budget < 0 && return CNUM_ZERO
        shifted = base * factor_cnum(atom, -bmin)
        pow_sh = series_int_pow(shifted, n, 0 // 1, atom, wt, budget)
        iszero(pow_sh) && return CNUM_ZERO
        return pow_sh * factor_cnum(atom, shift)
    end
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

function series_atom_base_coeff(v::RawExpression)::Coeff
    return raw_coeff(v, SymbolicUtils.symtype(v) <: Real)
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
            isone(e) || return series_pow_coeff(series_atom_base_coeff(v), e, atom, wt, max_order)
            if op === conj
                return conj(series_inner(to_cnum(only(args)), atom, wt, max_order))
            end
            return series_unary_call(op, to_cnum(only(args)), atom, wt, max_order)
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
        if isempty(nested_idx)
            direct_e > max_order && continue
            var_fac = iszero(direct_e) ? CNUM_ONE : factor_cnum(atom, direct_e)
            acc = acc + term * other * var_fac
            continue
        end
        nf = length(nested_idx)
        mins = Vector{Rational{Int}}(undef, nf)
        zero_term = false
        for j in 1:nf
            idx = nested_idx[j]
            base_min = series_leading_order(series_atom_base_coeff(m.syms[idx]), atom, wt, max_order)
            if base_min === nothing
                m.exps[idx] > 0 || throw(DivideError())
                zero_term = true
                break
            end
            mins[j] = m.exps[idx] * base_min
        end
        zero_term && continue
        nested_min_sum = sum(mins)
        total_min = direct_e + nested_min_sum
        total_min > max_order && continue
        nested_budget = max_order - direct_e
        nested_prod = CNUM_ONE
        prod_min = 0 // 1
        for j in 1:nf
            idx = nested_idx[j]
            rem_min = nested_min_sum - mins[j]
            fac_budget = nested_budget - rem_min
            fac = series_atom(m.syms[idx], m.exps[idx], atom, wt, fac_budget)
            nested_prod = series_mul_shifted(
                nested_prod, prod_min, fac, mins[j], atom, wt, nested_budget - (nested_min_sum - prod_min - mins[j]),
            )
            prod_min += mins[j]
            iszero(nested_prod) && break
        end
        iszero(nested_prod) && continue
        var_fac = iszero(direct_e) ? CNUM_ONE : factor_cnum(atom, direct_e)
        acc = acc + term * other * var_fac * nested_prod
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
            p0 = series_leading_order(poly_coeff(f), atom, wt, max_order)
            p0 === nothing && throw(ArgumentError("zero denominator factor in `series`"))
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
    num_min, _ = order_bounds(num_series, wt)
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
            mi = series_leading_order(ci, atom, wt, max_order)
            mi === nothing && return CNUM_ZERO
            mins[i] = mi
            facs[i] = ci
        end
        total_min = sum(mins)
        total_min > max_order && return CNUM_ZERO
        acc = CNUM_ONE
        acc_min = 0 // 1
        for i in 1:n
            budget = max_order - (total_min - mins[i])
            fi = series_inner(facs[i], atom, wt, budget)
            rem_min = total_min - acc_min - mins[i]
            acc = series_mul_shifted(acc, acc_min, fi, mins[i], atom, wt, max_order - rem_min)
            acc_min += mins[i]
            iszero(acc) && return CNUM_ZERO
        end
        return acc
    elseif op === (/) && length(args) == 2
        num_c = to_cnum(args[1])
        den_c = to_cnum(args[2])
        n_min = series_leading_order(num_c, atom, wt, max_order)
        n_min === nothing && return CNUM_ZERO
        d_min_den = series_leading_order(den_c, atom, wt, max_order)
        d_min_den === nothing && throw(DivideError())
        d_min = -d_min_den
        n_min + d_min > max_order && return CNUM_ZERO
        n_series = series_inner(num_c, atom, wt, max_order - d_min)
        d_series = series_pow_coeff(den_c, -1 // 1, atom, wt, max_order - n_min)
        return series_mul_shifted(n_series, n_min, d_series, d_min, atom, wt, max_order)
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

Handles polynomials, rational functions `(D_0 + δD)^(-k)`, fractional powers `(c_0 + δ)^r`,
and analytic calls (`expim`, `exp`, `cos`, `sin`, `cosh`, `sinh`, `log`).

# Examples

```jldoctest
julia> @variables g Δ;

julia> series(Coeff(1) / Coeff(Δ - g), g, 2) == Coeff(1 / Δ + g / Δ^2 + g^2 / Δ^3)
true
```

See also [`order_bounds`](@ref), [`truncate_order`](@ref), [`mul_truncated`](@ref).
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
