# Exact ℤ[i][x₁, …, xₘ] UFD polynomial arithmetic: Gaussian-integer Euclidean GCD,
# canonical primitive parts, sparse degrevlex multivariate exact division, and
# univariate ℚ(i)[x] GCD. All kernels operate strictly below `Coeff` arithmetic.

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

function is_ufd_monomial(m::Monomial)::Bool
    holds_float(m.slot) && return false
    @inbounds for i in eachindex(m.syms)
        s = m.syms[i]
        (is_radical_atom(s) || is_phase(s)) && return false
        e = m.exps[i]
        (isone(denominator(e)) && numerator(e) >= 0) || return false
    end
    return true
end

function is_ufd_poly(p::Poly)::Bool
    isempty(p.terms) && return false
    return all(is_ufd_monomial, p.terms)
end

function downcast_poly(terms::Vector{Monomial{BigExactComplex}})::Poly
    if all(fits_small, terms)
        return Poly(as_tier(ExactComplex, terms))
    end
    return Poly(terms)
end

function poly_primitive_content(p::Poly)::Tuple{BigExactComplex, Poly}
    terms = as_tier(BigExactComplex, p.terms)
    n = length(terms)
    den_lcm = one(BigInt)
    @inbounds for i in 1:n
        s = monomial_scalar(terms[i])::BigExactComplex
        den_lcm = lcm(den_lcm, s.den)
    end
    gints = Vector{Complex{BigInt}}(undef, n)
    g = Complex{BigInt}(0, 0)
    @inbounds for i in 1:n
        s = monomial_scalar(terms[i])::BigExactComplex
        scale = div(den_lcm, s.den)
        ci = Complex{BigInt}(s.re * scale, s.im * scale)
        gints[i] = ci
        g = i == 1 ? gaussian_canonical_unit(ci) * ci : gaussian_gcd(g, ci)
    end
    prim_ints = Vector{Complex{BigInt}}(undef, n)
    @inbounds for i in 1:n
        q, _ = gaussian_divrem(gints[i], g)
        prim_ints[i] = q
    end
    # Leading term in degrevlex is last(terms).
    u = gaussian_canonical_unit(prim_ints[n])
    out = Vector{Monomial{BigExactComplex}}(undef, n)
    @inbounds for i in 1:n
        pi = u * prim_ints[i]
        s = unsafe_gaussian(real(pi), imag(pi), one(BigInt))
        out[i] = Monomial{BigExactComplex}(Unchecked(), s, terms[i])
    end
    cg = conj(u) * g
    content = normalized(real(cg), imag(cg), den_lcm)
    return (content, downcast_poly(out))
end

function monomial_divide_factors(
        a::Monomial, b::Monomial,
    )::Tuple{Bool, Vector{RawExpression}, Vector{Rational{Int}}}
    na, nb = length(a.syms), length(b.syms)
    na < nb && return (false, EMPTY_SYMS, EMPTY_EXPS)
    syms = RawExpression[]
    exps = Rational{Int}[]
    sizehint!(syms, na)
    sizehint!(exps, na)
    ia, ib = 1, 1
    @inbounds while ia <= na && ib <= nb
        sa, sb = a.syms[ia], b.syms[ib]
        if sa === sb
            diff = a.exps[ia] - b.exps[ib]
            diff < 0 && return (false, EMPTY_SYMS, EMPTY_EXPS)
            if !iszero(diff)
                push!(syms, sa)
                push!(exps, diff)
            end
            ia += 1
            ib += 1
        elseif atom_less(sa, sb)
            push!(syms, sa)
            push!(exps, a.exps[ia])
            ia += 1
        else
            return (false, EMPTY_SYMS, EMPTY_EXPS)
        end
    end
    ib <= nb && return (false, EMPTY_SYMS, EMPTY_EXPS)
    @inbounds while ia <= na
        push!(syms, a.syms[ia])
        push!(exps, a.exps[ia])
        ia += 1
    end
    return (true, syms, exps)
end

const MAX_DIVEXACT_STEPS = 4096

function poly_divexact_terms(
        a::Vector{Monomial{BigExactComplex}},
        b::Vector{Monomial{BigExactComplex}},
    )::Union{Nothing, Vector{Monomial{BigExactComplex}}}
    isempty(b) && throw(DivideError())
    isempty(a) && return Monomial{BigExactComplex}[]
    if length(b) == 1
        bm = b[1]
        inv_bs = inv(monomial_scalar(bm)::BigExactComplex)
        out = Vector{Monomial{BigExactComplex}}(undef, length(a))
        @inbounds for i in eachindex(a)
            ok, syms, exps = monomial_divide_factors(a[i], bm)
            ok || return nothing
            s = (monomial_scalar(a[i])::BigExactComplex) * inv_bs
            out[i] = Monomial{BigExactComplex}(s, syms, exps)
        end
        return out
    end
    if terms_isequal(a, b)
        return Monomial{BigExactComplex}[constant_term(BigExactComplex, one(BigExactComplex))]
    end
    lt_b = b[end]
    deg_b = total_degree(lt_b)
    total_degree(a[end]) < deg_b && return nothing
    inv_lt_b = inv(monomial_scalar(lt_b)::BigExactComplex)
    rem = copy(a)
    quot = Monomial{BigExactComplex}[]
    steps = 0
    while !isempty(rem)
        steps += 1
        steps > MAX_DIVEXACT_STEPS && return nothing
        lt_r = rem[end]
        total_degree(lt_r) < deg_b && return nothing
        ok, q_syms, q_exps = monomial_divide_factors(lt_r, lt_b)
        ok || return nothing
        q_scalar = (monomial_scalar(lt_r)::BigExactComplex) * inv_lt_b
        q_term = Monomial{BigExactComplex}(q_scalar, q_syms, q_exps)
        push!(quot, q_term)
        neg_q = Monomial{BigExactComplex}(-q_scalar, q_syms, q_exps)
        # degrevlex is multiplicative, so multiplying sorted `b` by `neg_q` preserves order.
        sub = Vector{Monomial{BigExactComplex}}(undef, length(b))
        @inbounds for j in eachindex(b)
            sub[j] = term_mul(neg_q, b[j])
        end
        rem = poly_add(rem, sub)
    end
    return canonical_terms!(quot)
end

function poly_divexact(a::Poly, b::Poly)::Union{Nothing, Poly}
    (is_ufd_poly(a) && is_ufd_poly(b)) || return nothing
    q = poly_divexact_terms(as_tier(BigExactComplex, a.terms), as_tier(BigExactComplex, b.terms))
    q === nothing && return nothing
    return downcast_poly(q)
end

function single_ufd_var(p::Poly)::Tuple{Bool, Union{Nothing, RawExpression}}
    is_ufd_poly(p) || return (false, nothing)
    var::Union{Nothing, RawExpression} = nothing
    for m in p.terms
        @inbounds for i in eachindex(m.syms)
            s = m.syms[i]
            if var === nothing
                var = s
            elseif !(var === s)
                return (false, nothing)
            end
        end
    end
    return (true, var)
end

function poly_to_dense_uni(p::Poly, var::RawExpression)::Vector{BigExactComplex}
    terms = as_tier(BigExactComplex, p.terms)
    max_d = 0
    for m in terms
        isempty(m.syms) && continue
        d = Int(numerator(m.exps[1]))
        d > max_d && (max_d = d)
    end
    coeffs = fill(zero(BigExactComplex), max_d + 1)
    for m in terms
        d = isempty(m.syms) ? 0 : Int(numerator(m.exps[1]))
        coeffs[d + 1] = coeffs[d + 1] + (monomial_scalar(m)::BigExactComplex)
    end
    return trim_dense_uni!(coeffs)
end

function trim_dense_uni!(c::Vector{BigExactComplex})::Vector{BigExactComplex}
    n = length(c)
    while n > 0 && iszero(c[n])
        n -= 1
    end
    resize!(c, n)
    return c
end

function dense_uni_to_poly(c::Vector{BigExactComplex}, var::RawExpression)::Poly
    terms = Monomial{BigExactComplex}[]
    @inbounds for i in eachindex(c)
        s = c[i]
        iszero(s) && continue
        d = i - 1
        if d == 0
            push!(terms, constant_term(BigExactComplex, s))
        else
            push!(terms, Monomial{BigExactComplex}(s, RawExpression[var], Rational{Int}[d // 1]))
        end
    end
    return downcast_poly(terms)
end

function dense_uni_divmod(
        a::Vector{BigExactComplex}, b::Vector{BigExactComplex},
    )::Tuple{Vector{BigExactComplex}, Vector{BigExactComplex}}
    isempty(b) && throw(DivideError())
    rem = copy(a)
    trim_dense_uni!(rem)
    db = length(b) - 1
    length(rem) - 1 < db && return (BigExactComplex[], rem)
    inv_lb = inv(b[end])
    q = fill(zero(BigExactComplex), length(rem) - db)
    while length(rem) > db
        shift = length(rem) - db - 1
        coeff = rem[end] * inv_lb
        q[shift + 1] = coeff
        @inbounds for j in 1:(db + 1)
            rem[shift + j] = rem[shift + j] - coeff * b[j]
        end
        trim_dense_uni!(rem)
    end
    return (trim_dense_uni!(q), rem)
end

function dense_uni_gcd(
        a::Vector{BigExactComplex}, b::Vector{BigExactComplex},
    )::Vector{BigExactComplex}
    u = trim_dense_uni!(copy(a))
    v = trim_dense_uni!(copy(b))
    while !isempty(v)
        _, r = dense_uni_divmod(u, v)
        u, v = v, r
    end
    isempty(u) && return u
    inv_lead = inv(u[end])
    @inbounds for i in eachindex(u)
        u[i] = u[i] * inv_lead
    end
    return u
end

function poly_gcd_univariate(a::Poly, b::Poly, var::RawExpression)::Poly
    da = poly_to_dense_uni(a, var)
    db = poly_to_dense_uni(b, var)
    g = dense_uni_gcd(da, db)
    gp = dense_uni_to_poly(g, var)
    isempty(gp.terms) && return gp
    _, prim = poly_primitive_content(gp)
    return prim
end
