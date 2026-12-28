# Exact π atom, 24th-root-of-unity phase folding, Gaussian/quadratic square-root
# denesting, and bounded norm-based radical denominator rationalization.

const PI_ATOM = SymbolicUtils.unwrap(Num(π))
const RADICAL_2 = radical_atom(2)
const RADICAL_3 = radical_atom(3)

@noinline function poly_scale_native(p::Poly, c::Coeff)::Coeff
    return csr_poly_scale(p, native_scalar(c))
end

function scale_exact_unit(c::Coeff, unit::Union{ExactComplex, ComplexF64})::Coeff
    t = c.tail
    t isa Native && return native(scalar_mul(native_scalar(c)::ExactComplex, unit))
    return csr_poly_scale(t::Poly, unit)
end

function attach_phase_atom(folded::Coeff, atom::RawExpression, exp::Rational{Int})::Coeff
    t = folded.tail
    if t isa Native
        return poly_coeff(
            Poly(
                Monomial{ExactComplex}[
                    Monomial{ExactComplex}(
                        native_scalar(folded)::ExactComplex,
                        RawExpression[atom],
                        Rational{Int}[exp],
                    ),
                ],
            ),
        )
    end
    terms = poly_to_terms(ExactComplex, t::Poly)
    out = Vector{Monomial{ExactComplex}}(undef, length(terms))
    @inbounds for i in eachindex(terms)
        m = terms[i]
        nsyms = Vector{RawExpression}(undef, length(m.syms) + 1)
        nexps = Vector{Rational{Int}}(undef, length(m.exps) + 1)
        for j in eachindex(m.syms)
            nsyms[j] = m.syms[j]
            nexps[j] = m.exps[j]
        end
        nsyms[end] = atom
        nexps[end] = exp
        out[i] = Monomial{ExactComplex}(monomial_scalar(m)::ExactComplex, nsyms, nexps)
    end
    return poly_coeff(Poly(out))
end

@noinline function poly_or_native_mul(a::Coeff, b::Coeff)::Coeff
    ta, tb = a.tail, b.tail
    if ta isa Native && tb isa Native
        return mul_native(native_scalar(a), native_scalar(b))
    elseif ta isa Poly && tb isa Poly
        return csr_poly_mul(ta, tb)
    elseif ta isa Poly && tb isa Native
        return poly_scale_native(ta, b)
    elseif tb isa Poly && ta isa Native
        return poly_scale_native(tb, a)
    end
    throw(ArgumentError("poly_or_native_mul requires Native or Poly operands"))
end

@inline function is_pi_atom(x::RawExpression)::Bool
    SymbolicUtils.isconst(x) && return x.val isa Irrational{:π}
    if is_call_of(x, identity)
        args = SymbolicUtils.arguments(x)
        return length(args) == 1 && SymbolicUtils.isconst(args[1]) &&
            args[1].val isa Irrational{:π}
    end
    return false
end
@inline is_pi_atom(_) = false

function pi_multiple(x::RawExpression)::Tuple{Bool, Rational{Int}}
    is_pi_atom(x) && return (true, 1 // 1)
    is_call_of(x, *) || return (false, 0 // 1)
    args = SymbolicUtils.arguments(x)
    found_pi = false
    coeff = BigInt(1) // BigInt(1)
    for a in args
        if is_pi_atom(a)
            found_pi && return (false, 0 // 1)
            found_pi = true
        elseif is_exact_number(a)
            coeff = coeff * exact_number(a)
        else
            return (false, 0 // 1)
        end
    end
    found_pi || return (false, 0 // 1)
    reduced = mod(coeff, BigInt(2) // BigInt(1))
    fits_small(reduced) || return (false, 0 // 1)
    return (true, Rational{Int}(reduced))
end

function split_pi_offset(u::RawExpression)::Tuple{Rational{Int}, RawExpression}
    ok, q = pi_multiple(u)
    if ok && 12 % denominator(q) == 0
        return (q, RAW_ZERO)
    end
    is_call_of(u, +) || return (0 // 1, u)
    args = SymbolicUtils.arguments(u)
    pi_q = BigInt(0) // BigInt(1)
    found = false
    rest = RawExpression[]
    for a in args
        a_ok, aq = pi_multiple(a)
        if a_ok && 12 % denominator(aq) == 0
            pi_q += aq
            found = true
        else
            push!(rest, a)
        end
    end
    found || return (0 // 1, u)
    reduced = mod(pi_q, BigInt(2) // BigInt(1))
    fits_small(reduced) || return (0 // 1, u)
    r_q = Rational{Int}(reduced)
    isempty(rest) && return (r_q, RAW_ZERO)
    return (r_q, length(rest) == 1 ? rest[1] : reduce(+, rest))
end

function first_quadrant_twelfth(m::Int)::Coeff
    # e^{i * m * π / 12} for m in 0:5 in ℚ(i)[√2, √3], already in canonical degrevlex order.
    m == 0 && return CNUM_ONE
    if m == 1
        return poly_coeff(
            Poly(
                Monomial{ExactComplex}[
                    Monomial{ExactComplex}(
                        unsafe_gaussian(1, -1, 4), RawExpression[RADICAL_2], Rational{Int}[1 // 2],
                    ),
                    Monomial{ExactComplex}(
                        unsafe_gaussian(1, 1, 4),
                        RawExpression[RADICAL_2, RADICAL_3],
                        Rational{Int}[1 // 2, 1 // 2],
                    ),
                ],
            ),
        )
    elseif m == 2
        return poly_coeff(
            Poly(
                Monomial{ExactComplex}[
                    Monomial{ExactComplex}(
                        unsafe_gaussian(0, 1, 2), RawExpression[], Rational{Int}[],
                    ),
                    Monomial{ExactComplex}(
                        unsafe_gaussian(1, 0, 2), RawExpression[RADICAL_3], Rational{Int}[1 // 2],
                    ),
                ],
            ),
        )
    elseif m == 3
        return poly_coeff(
            Poly(
                Monomial{ExactComplex}[
                    Monomial{ExactComplex}(
                        unsafe_gaussian(1, 1, 2), RawExpression[RADICAL_2], Rational{Int}[1 // 2],
                    ),
                ],
            ),
        )
    elseif m == 4
        return poly_coeff(
            Poly(
                Monomial{ExactComplex}[
                    Monomial{ExactComplex}(
                        unsafe_gaussian(1, 0, 2), RawExpression[], Rational{Int}[],
                    ),
                    Monomial{ExactComplex}(
                        unsafe_gaussian(0, 1, 2), RawExpression[RADICAL_3], Rational{Int}[1 // 2],
                    ),
                ],
            ),
        )
    else
        return poly_coeff(
            Poly(
                Monomial{ExactComplex}[
                    Monomial{ExactComplex}(
                        unsafe_gaussian(-1, 1, 4), RawExpression[RADICAL_2], Rational{Int}[1 // 2],
                    ),
                    Monomial{ExactComplex}(
                        unsafe_gaussian(1, 1, 4),
                        RawExpression[RADICAL_2, RADICAL_3],
                        Rational{Int}[1 // 2, 1 // 2],
                    ),
                ],
            ),
        )
    end
end

"""
    expim_pi(r::Union{Integer, Rational}) -> Coeff

Exact value of ``e^{i r \\pi}``. Whenever `12 % denominator(r) == 0` (all 24th roots of
unity, covering multiples of ``\\pi/12``, ``\\pi/6``, ``\\pi/4``, ``\\pi/3``, ``\\pi/2``,
``\\pi``), folds directly into ``\\mathbb{Q}(i)[\\sqrt{2}, \\sqrt{3}]``; otherwise returns
`expim(r * π)`.

# Examples

```jldoctest
julia> using ExactCoefficients: expim_pi

julia> expim_pi(1 // 2) == Coeff(im)
true

julia> expim_pi(1 // 4) == (1 + im) / sqrt(Coeff(2))
true
```

See also [`expim`](@ref).
"""
function expim_pi(r::Rational)::Coeff
    reduced = mod(r, 2)
    d = denominator(reduced)
    if d <= 12 && 12 % d == 0
        k = Int(numerator(reduced) * div(12, d))
        q, m = divrem(k, 6)
        base = first_quadrant_twelfth(m)
        q == 0 && return base
        q == 1 && return scale_exact_unit(base, EXACT_IM)
        q == 2 && return scale_exact_unit(base, -EXACT_ONE)
        return scale_exact_unit(base, -EXACT_IM)
    end
    return phase_coeff_no_pi(Num(reduced * PI_ATOM))
end
expim_pi(n::Integer)::Coeff = iseven(n) ? CNUM_ONE : CNUM_NEG1

"""
    denest_gaussian_sqrt(z::ExactScalar) -> Union{Nothing, Coeff}

Exact square root of a non-real Gaussian rational `a + b*im` when its norm `a^2 + b^2` is
an exact rational square `d^2`: `sqrt(a + b*im) = sqrt((d + a)/2) + sign(b)*im*sqrt((d - a)/2)`.
"""
function denest_gaussian_sqrt(z::ExactScalar)
    iszero(z.im) && return nothing
    a = Rational{BigInt}(z.re, z.den)
    b = Rational{BigInt}(z.im, z.den)
    norm_sq = a * a + b * b
    exact, d = exact_rational_root(norm_sq, 1 // 2)
    exact || return nothing
    re_rad = numeric_radical((d + a) // 2, 1 // 2, RAW_ONE)
    im_rad = numeric_radical((d - a) // 2, 1 // 2, RAW_ONE)
    (is_raw_coeff(re_rad) || is_raw_coeff(im_rad)) && return nothing
    return b > 0 ? re_rad + CNUM_IM * im_rad : re_rad - CNUM_IM * im_rad
end

function extract_pure_sqrt_radicand(m::Monomial)::Tuple{Bool, BigInt}
    rad = one(BigInt)
    @inbounds for i in eachindex(m.syms)
        s = m.syms[i]
        (is_radical_atom(s) && m.exps[i] == 1 // 2) || return (false, zero(BigInt))
        rad *= BigInt(s.val::RadicalPrime)
    end
    return (true, rad)
end

"""
    denest_quadratic_sqrt(p::Poly) -> Union{Nothing, Coeff}

Exact square root of a 2-term real quadratic surd `a + b*sqrt(c)` with `a > 0` when
`a^2 - b^2 * c` is a positive rational square `d^2`.
"""
function denest_quadratic_sqrt(p::Poly)
    poly_nterms(p) == 2 || return nothing
    t1, t2 = poly_term(p, 1), poly_term(p, 2)
    if isempty(t1.syms) && !isempty(t2.syms)
        const_m, surd_m = t1, t2
    elseif isempty(t2.syms) && !isempty(t1.syms)
        const_m, surd_m = t2, t1
    else
        return nothing
    end
    sa, sb = monomial_scalar(const_m), monomial_scalar(surd_m)
    sa isa ExactScalar || return nothing
    sb isa ExactScalar || return nothing
    (iszero(sa.im) && iszero(sb.im)) || return nothing
    ok, rad = extract_pure_sqrt_radicand(surd_m)
    ok || return nothing
    a = Rational{BigInt}(sa.re, sa.den)
    b = Rational{BigInt}(sb.re, sb.den)
    a > 0 || return nothing
    disc = a * a - b * b * rad
    disc > 0 || return nothing
    exact, d = exact_rational_root(disc, 1 // 2)
    exact || return nothing
    u = numeric_radical((a + d) // 2, 1 // 2, RAW_ONE)
    v = numeric_radical((a - d) // 2, 1 // 2, RAW_ONE)
    (is_raw_coeff(u) || is_raw_coeff(v)) && return nothing
    return b > 0 ? u + v : u - v
end

const MAX_RATIONALIZE_PRIMES = 4

function collect_sqrt_radical_primes(terms::Vector{<:Monomial})::Tuple{Bool, Vector{RawExpression}}
    primes = RawExpression[]
    for m in terms
        holds_float(m.slot) && return (false, primes)
        @inbounds for i in eachindex(m.syms)
            s = m.syms[i]
            (is_radical_atom(s) && m.exps[i] == 1 // 2) || return (false, primes)
            if !any(p -> p === s, primes)
                length(primes) >= MAX_RATIONALIZE_PRIMES && return (false, primes)
                push!(primes, s)
            end
        end
    end
    return (!isempty(primes), primes)
end

function flip_radical_sign(p::Poly, prime::RawExpression)::Coeff
    return flip_radical_terms(poly_to_terms(p), prime)
end

function flip_radical_terms(terms::Vector{Monomial{E}}, prime::RawExpression)::Coeff where {E}
    out = Vector{Monomial{E}}(undef, length(terms))
    @inbounds for k in eachindex(terms)
        m = terms[k]
        if iszero(find_factor(m, prime))
            out[k] = m
        else
            out[k] = with_scalar(m, -monomial_scalar(m))
        end
    end
    return from_poly(out)
end

"""
    try_rationalize_radical(p::Poly) -> Union{Nothing, Coeff}

Exact norm-based denominator rationalization for an exact polynomial over at most
`MAX_RATIONALIZE_PRIMES` (= 4) distinct prime square roots (`1 / (1 + √2) -> √2 - 1`).
"""
function try_rationalize_radical(p::Poly)
    csr_has_flag(p, VAR_RADICAL) || return nothing
    ok, primes = collect_sqrt_radical_primes(poly_to_terms(p))
    ok || return nothing
    num = CNUM_ONE
    den = poly_coeff(p)
    for prime in primes
        dt = den.tail
        dt isa Poly || break
        !iszero(find_var_id(dt, prime)) || continue
        conj_factor = flip_radical_sign(dt, prime)
        num = poly_or_native_mul(num, conj_factor)
        den = poly_or_native_mul(den, conj_factor)
        iszero(den) && return nothing
    end
    dt = den.tail
    if dt isa Native
        s = native_scalar(den)
        inv_s = s isa ComplexF64 ? native(inv(s)) : scalar_coeff(inv(BigExactComplex(s)))
        return poly_or_native_mul(num, inv_s)
    elseif dt isa Poly && is_constant_poly(dt)
        s = poly_constant_scalar(dt)
        inv_s = s isa ComplexF64 ? native(inv(s)) : scalar_coeff(inv(s))
        return poly_or_native_mul(num, inv_s)
    end
    return nothing
end
