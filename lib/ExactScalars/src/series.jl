# Exact formal Taylor, Laurent, and Puiseux series expansion directly on `ExactScalar`.
#
# Handles polynomials, `RatFunc` denominators `(D_0 + δD)^(-k)`, fractional powers
# `(c_0 + δ)^r`, and analytic unary calls (`expim`, `exp`, `cos`, `sin`, `cosh`, `sinh`,
# `log`) without leaving exact `ExactScalar` arithmetic.

series_poly_has_nested_var(p::Poly, atom::RawExpression)::Bool =
    any(v -> v !== atom && raw_depends_on(v, atom), p.vars)

function series_leading_order(
        c::ExactScalar, atom::RawExpression, wt::WeightTable, hint::Rational{Int},
    )::Union{Nothing, Rational{Int}}
    iszero(c) && return nothing
    t = coeff_tail(c)
    t isa Native && return 0 // 1
    if t isa Poly && !series_poly_has_nested_var(t, atom)
        return csr_weighted_bounds(t, wt)[1]
    elseif t isa RatFunc && !series_poly_has_nested_var(t.num, atom) &&
            !any(p -> series_poly_has_nested_var(p.first, atom), t.den)
        lo_n = csr_weighted_bounds(t.num, wt)[1]
        lo_d = sum(e * csr_weighted_bounds(f, wt)[1] for (f, e) in t.den; init = 0 // 1)
        return lo_n - lo_d
    end
    probe = max(0 // 1, hint)
    for _ in 1:6
        s = series_inner(c, atom, wt, probe)
        iszero(s) || return order_bounds(s, wt)[1]
        probe = probe <= 0 ? 2 // 1 : probe * 2
    end
    return nothing
end

function series_mul_shifted(
        a::ExactScalar, a_min::Rational{Int},
        b::ExactScalar, b_min::Rational{Int},
        atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar
    (iszero(a) || iszero(b)) && return CNUM_ZERO
    total_min = a_min + b_min
    total_min > max_order && return CNUM_ZERO
    (a_min >= 0 && b_min >= 0) && return mul_truncated_parsed(a, b, wt, max_order)
    a_sh = iszero(a_min) ? a : a * factor_cnum(atom, -a_min)
    b_sh = iszero(b_min) ? b : b * factor_cnum(atom, -b_min)
    prod_sh = mul_truncated_parsed(a_sh, b_sh, wt, max_order - total_min)
    return (iszero(prod_sh) || iszero(total_min)) ? prod_sh : prod_sh * factor_cnum(atom, total_min)
end

function series_taylor_limit(
        u::ExactScalar, wt::WeightTable, max_order::Rational{Int}, name::String,
    )::Int
    u_min = order_bounds(u, wt)[1]
    u_min > 0 || throw(
        ArgumentError("series expansion of `$name` requires strictly positive order in `u`"),
    )
    return Int(floor(Int, max_order / u_min))
end

@inline function series_power_sum(
        step::F, state, init::ExactScalar, u::ExactScalar, wt::WeightTable,
        max_order::Rational{Int}, name::String,
    )::ExactScalar where {F}
    max_order < 0 && return CNUM_ZERO
    iszero(u) && return init
    acc, u_pow = init, CNUM_ONE
    for k in 1:series_taylor_limit(u, wt, max_order, name)
        state, ck = step(state, k)
        iszero(ck) && break
        u_pow = mul_truncated_parsed(u_pow, u, wt, max_order)
        iszero(u_pow) && break
        acc = acc + ck * u_pow
    end
    return acc
end

function series_binomial_one_plus_u(
        u::ExactScalar, r::Rational{Int}, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar
    iszero(r) && return max_order >= 0 ? CNUM_ONE : CNUM_ZERO
    nr, dr = numerator(r), denominator(r)
    return series_power_sum(BigExactComplex(1, 0), CNUM_ONE, u, wt, max_order, "(1 + u)^r") do binom, k
        next = binom * BigExactComplex(nr - (k - 1) * dr, 0) * inv(BigExactComplex(k * dr, 0))
        return (next, scalar_coeff(next))
    end
end

function series_exp_u(u::ExactScalar, wt::WeightTable, max_order::Rational{Int})::ExactScalar
    return series_power_sum(BigInt(1), CNUM_ONE, u, wt, max_order, "exp(u)") do fact, k
        next = fact * k
        return (next, scalar_coeff(unsafe_gaussian(BigInt(1), BigInt(0), next)))
    end
end

function series_cos_sin_u(
        u::ExactScalar, wt::WeightTable, max_order::Rational{Int}, hyperbolic::Bool,
    )::Tuple{ExactScalar, ExactScalar}
    max_order < 0 && return (CNUM_ZERO, CNUM_ZERO)
    iszero(u) && return (CNUM_ONE, CNUM_ZERO)
    c_acc, s_acc, u_pow, fact = CNUM_ONE, CNUM_ZERO, CNUM_ONE, BigInt(1)
    for k in 1:series_taylor_limit(u, wt, max_order, "trig/hyperbolic call")
        fact *= k
        u_pow = mul_truncated_parsed(u_pow, u, wt, max_order)
        iszero(u_pow) && break
        sgn = (!hyperbolic && isodd(k >> 1)) ? -1 : 1
        term = scalar_coeff(unsafe_gaussian(BigInt(sgn), BigInt(0), fact)) * u_pow
        iseven(k) ? (c_acc = c_acc + term) : (s_acc = s_acc + term)
    end
    return (c_acc, s_acc)
end

series_unary_base_arg(a0::ExactScalar) =
    (cnum_is_real(a0) && (!is_native(a0) || real(native_scalar(a0)) > 0)) ? num_real(a0) : to_num(a0)

function series_unary_call(
        @nospecialize(op), arg::ExactScalar, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar
    arg_s = series_inner(arg, atom, wt, max(0 // 1, max_order))
    a0 = truncate_order_parsed(arg_s, wt, 0 // 1, 0 // 1)
    delta = arg_s - a0
    if !iszero(delta)
        dmin = order_bounds(delta, wt)[1]
        dmin > 0 || throw(
            ArgumentError("cannot expand `$op($arg)` around `$atom = 0`: argument has negative order $dmin"),
        )
    end
    (op === log && iszero(a0)) &&
        throw(ArgumentError("cannot expand `log($arg)` around `$atom = 0`: logarithmic singularity"))
    max_order < 0 && return CNUM_ZERO
    if op === expim || op === cis
        return (iszero(a0) ? CNUM_ONE : expim(a0)) * series_exp_u(CNUM_IM * delta, wt, max_order)
    elseif op === exp
        base_val = iszero(a0) ? CNUM_ONE : to_cnum(exp(series_unary_base_arg(a0)))
        return base_val * series_exp_u(delta, wt, max_order)
    elseif op === cos || op === sin || op === cosh || op === sinh
        is_hyp = op === cosh || op === sinh
        is_cos = op === cos || op === cosh
        cd, sd = series_cos_sin_u(delta, wt, max_order, is_hyp)
        iszero(a0) && return is_cos ? cd : sd
        a0_arg = cnum_is_real(a0) ? num_real(a0) : to_num(a0)
        ca = to_cnum(is_hyp ? cosh(a0_arg) : cos(a0_arg))
        sa = to_cnum(is_hyp ? sinh(a0_arg) : sin(a0_arg))
        if is_cos
            return is_hyp ? ca * cd + sa * sd : ca * cd - sa * sd
        end
        return sa * cd + ca * sd
    elseif op === log
        base_log = isone(a0) ? CNUM_ZERO : to_cnum(log(series_unary_base_arg(a0)))
        if max_order <= 0
            return base_log
        end
        log_u = series_power_sum(nothing, CNUM_ZERO, delta / a0, wt, max_order, "log(1 + u)") do _, k
            return (nothing, scalar_coeff(unsafe_gaussian(isodd(k) ? 1 : -1, 0, k)))
        end
        return base_log + log_u
    end
    throw(ArgumentError("unsupported unary operation `$op` in `series`"))
end

function series_pow_unshifted(
        base::ExactScalar, r::Rational{Int}, bmin::Rational{Int},
        atom::RawExpression, wt::WeightTable, budget::Rational{Int},
    )::ExactScalar
    bs = series_inner(base, atom, wt, bmin + budget)
    shifted = iszero(bmin) ? bs : bs * factor_cnum(atom, -bmin)
    c0 = truncate_order_parsed(shifted, wt, 0 // 1, 0 // 1)
    iszero(c0) && throw(ArgumentError("failed to extract nonzero leading term in `series`"))
    u_trunc = truncate_order_parsed((shifted - c0) / c0, wt, nothing, budget)
    c0_pow = isone(denominator(r)) ? pow_cnum_integer(c0, Int(numerator(r))) : c0^r
    return c0_pow * series_binomial_one_plus_u(u_trunc, r, wt, budget)
end

function series_pow_coeff(
        base::ExactScalar, r::Rational{Int}, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar
    iszero(r) && return max_order >= 0 ? CNUM_ONE : CNUM_ZERO
    iszero(base) && return r > 0 ? CNUM_ZERO : throw(DivideError())
    bmin = series_leading_order(base, atom, wt, max_order)
    bmin === nothing && return r > 0 ? CNUM_ZERO : throw(DivideError())
    shift = r * bmin
    budget = max_order - shift
    budget < 0 && return CNUM_ZERO
    unshifted = if isone(denominator(r)) && numerator(r) >= 0
        n = Int(numerator(r))
        bs = series_inner(base, atom, wt, bmin + budget)
        n == 1 && return truncate_order_parsed(bs, wt, nothing, max_order)
        shifted = iszero(bmin) ? bs : bs * factor_cnum(atom, -bmin)
        binary_pow((x, y) -> mul_truncated_parsed(x, y, wt, budget), CNUM_ONE, shifted, n)
    else
        series_pow_unshifted(base, r, bmin, atom, wt, budget)
    end
    return (iszero(shift) || iszero(unshifted)) ? unshifted : unshifted * factor_cnum(atom, shift)
end

series_atom_base_coeff(v::RawExpression)::ExactScalar = raw_coeff(v, SymbolicUtils.symtype(v) <: Real)

function series_shifted_product(
        expand::F, mins::Vector{Rational{Int}}, atom::RawExpression,
        wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar where {F}
    total_min = sum(mins; init = 0 // 1)
    total_min > max_order && return CNUM_ZERO
    acc, acc_min = CNUM_ONE, 0 // 1
    @inbounds for i in eachindex(mins)
        mi = mins[i]
        fi = expand(i, max_order - (total_min - mi))
        acc = series_mul_shifted(acc, acc_min, fi, mi, atom, wt, max_order - (total_min - acc_min - mi))
        acc_min += mi
        iszero(acc) && return CNUM_ZERO
    end
    return acc
end

function series_poly_with_nested_typed(
        p::Poly, scalars::Vector{E}, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar where {E <: ExactGaussian}
    acc = CNUM_ZERO
    @inbounds for i in eachindex(scalars)
        term = scalar_coeff(unpack_scalar(scalars[i]))
        direct_e, other, nested_pos = 0 // 1, CNUM_ONE, Int[]
        for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
            s, e = p.vars[p.var_ids[k]], p.exps[k]
            if s === atom
                direct_e += e
            elseif raw_depends_on(s, atom)
                push!(nested_pos, k)
            else
                other = other * factor_cnum(s, e)
            end
        end
        var_fac = iszero(direct_e) ? CNUM_ONE : factor_cnum(atom, direct_e)
        if isempty(nested_pos)
            direct_e <= max_order && (acc = acc + term * other * var_fac)
            continue
        end
        mins = Vector{Rational{Int}}(undef, length(nested_pos))
        zero_term = false
        for (j, k) in enumerate(nested_pos)
            s, e = p.vars[p.var_ids[k]], p.exps[k]
            base_min = series_leading_order(series_atom_base_coeff(s), atom, wt, max_order)
            if base_min === nothing
                e > 0 || throw(DivideError())
                zero_term = true
                break
            end
            mins[j] = e * base_min
        end
        zero_term && continue
        nested_prod = series_shifted_product(mins, atom, wt, max_order - direct_e) do j, fac_budget
            k = nested_pos[j]
            s, e = p.vars[p.var_ids[k]], p.exps[k]
            return isone(e) ? series_raw(s, atom, wt, fac_budget) :
                series_pow_coeff(series_atom_base_coeff(s), e, atom, wt, fac_budget)
        end
        iszero(nested_prod) || (acc = acc + term * other * var_fac * nested_prod)
    end
    return acc
end

function series_ratfunc(
        r::RatFunc, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar
    den_shift = 0 // 1
    dep_factors = Tuple{ExactScalar, Int, Rational{Int}}[]
    const_factors = Tuple{ExactScalar, Int}[]
    for (f, e) in r.den
        fc = poly_coeff(f)
        if !poly_depends_on(f, atom)
            push!(const_factors, (fc, e))
            continue
        end
        p0 = series_leading_order(fc, atom, wt, max_order)
        p0 === nothing && throw(ArgumentError("zero denominator factor in `series`"))
        den_shift += e * p0
        push!(dep_factors, (fc, e, p0))
    end
    num_series = series_poly(r.num, atom, wt, max_order + den_shift)
    iszero(num_series) && return CNUM_ZERO
    inv_den_budget = max_order - (order_bounds(num_series, wt)[1] - den_shift)
    inv_den_budget < 0 && return CNUM_ZERO
    acc = iszero(den_shift) ? num_series : num_series * factor_cnum(atom, -den_shift)
    for (fc, e, p0) in dep_factors
        inv_fac = series_pow_unshifted(fc, Rational{Int}(-e), p0, atom, wt, inv_den_budget)
        acc = mul_truncated_parsed(acc, inv_fac, wt, max_order)
        iszero(acc) && return CNUM_ZERO
    end
    for (fc, e) in const_factors
        acc = acc / pow_cnum_integer(fc, e)
    end
    return truncate_order_parsed(acc, wt, nothing, max_order)
end

series_poly(p::Poly, atom::RawExpression, wt::WeightTable, max_order::Rational{Int})::ExactScalar =
    series_poly_has_nested_var(p, atom) ?
    series_poly_with_nested_typed(p, p.scalars, atom, wt, max_order) :
    csr_truncate_weighted(p, wt, nothing, max_order)

function series_raw(
        x::RawExpression, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar
    raw_depends_on(x, atom) || return max_order >= 0 ? to_cnum(x) : CNUM_ZERO
    x === atom && return max_order >= 1 ? factor_cnum(atom, 1 // 1) : CNUM_ZERO
    SymbolicUtils.iscall(x) || return to_cnum(x)
    op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
    if op === (+)
        return foldl((acc, a) -> acc + series_raw(a, atom, wt, max_order), args; init = CNUM_ZERO)
    elseif op === (-)
        return length(args) == 1 ? -series_raw(args[1], atom, wt, max_order) :
            series_raw(args[1], atom, wt, max_order) - series_raw(args[2], atom, wt, max_order)
    elseif op === (*)
        n = length(args)
        facs, mins = Vector{ExactScalar}(undef, n), Vector{Rational{Int}}(undef, n)
        for i in 1:n
            ci = to_cnum(args[i])
            mi = series_leading_order(ci, atom, wt, max_order)
            mi === nothing && return CNUM_ZERO
            facs[i], mins[i] = ci, mi
        end
        return series_shifted_product(mins, atom, wt, max_order) do i, budget
            return series_inner(facs[i], atom, wt, budget)
        end
    elseif op === (/) && length(args) == 2
        num_c, den_c = to_cnum(args[1]), to_cnum(args[2])
        n_min = series_leading_order(num_c, atom, wt, max_order)
        n_min === nothing && return CNUM_ZERO
        d_min_den = series_leading_order(den_c, atom, wt, max_order)
        d_min_den === nothing && throw(DivideError())
        d_min = -d_min_den
        n_min + d_min > max_order && return CNUM_ZERO
        return series_mul_shifted(
            series_inner(num_c, atom, wt, max_order - d_min), n_min,
            series_pow_coeff(den_c, -1 // 1, atom, wt, max_order - n_min), d_min,
            atom, wt, max_order,
        )
    elseif op === (^) && length(args) == 2
        r = is_const_int(args[2]) ? Rational{Int}(const_int(args[2])) :
            is_rational_exponent(args[2]) ? rational_exponent(args[2]) :
            throw(ArgumentError("non-rational exponent in `series` for `$x`"))
        return series_pow_coeff(to_cnum(args[1]), r, atom, wt, max_order)
    elseif length(args) == 1
        a1 = to_cnum(only(args))
        op === sqrt && return series_pow_coeff(a1, 1 // 2, atom, wt, max_order)
        op === cbrt && return series_pow_coeff(a1, 1 // 3, atom, wt, max_order)
        op === conj && return conj(series_inner(a1, atom, wt, max_order))
        return series_unary_call(op, a1, atom, wt, max_order)
    end
    throw(ArgumentError("unsupported expression `$x` in `series`"))
end

function series_inner(
        c::ExactScalar, atom::RawExpression, wt::WeightTable, max_order::Rational{Int},
    )::ExactScalar
    iszero(c) && return CNUM_ZERO
    t = coeff_tail(c)
    t isa Native && return max_order >= 0 ? c : CNUM_ZERO
    t isa Poly && return series_poly(t, atom, wt, max_order)
    t isa RatFunc && return series_ratfunc(t, atom, wt, max_order)
    return series_raw((t::RawSymbolicCoeff).expr, atom, wt, max_order)
end

"""
    series(c, var, order; min_order = nothing) -> ExactScalar

Expand `c` as an exact formal Taylor, Laurent, or Puiseux series in `var` around `var = 0`
up to `var^order` (retaining exponents `<= order`, and `>= min_order` when supplied).

Handles polynomials, rational functions `(D_0 + δD)^(-k)`, fractional powers `(c_0 + δ)^r`,
and analytic calls (`expim`, `exp`, `cos`, `sin`, `cosh`, `sinh`, `log`).

# Examples

```jldoctest
julia> @variables g Δ;

julia> series(ExactScalar(1) / ExactScalar(Δ - g), g, 2) == ExactScalar(1 / Δ + g / Δ^2 + g^2 / Δ^3)
true
```

See also [`order_bounds`](@ref), [`truncate_order`](@ref), [`mul_truncated`](@ref).
"""
function series(
        c::ExactScalar,
        var,
        order::Union{Integer, Rational};
        min_order::Union{Nothing, Integer, Rational} = nothing,
    )::ExactScalar
    atom = unwrap_var_atom(var)
    wt = parse_weights(atom)
    max_r = Rational{Int}(order)
    min_r = min_order === nothing ? nothing : Rational{Int}(min_order)
    min_r !== nothing && min_r > max_r && return CNUM_ZERO
    res = series_inner(c, atom, wt, max_r)
    return min_r === nothing ? res : truncate_order_parsed(res, wt, min_r, max_r)
end

series(x::ScalarInput, var, order::Union{Integer, Rational}; min_order::Union{Nothing, Integer, Rational} = nothing) =
    series(to_cnum(x), var, order; min_order)
