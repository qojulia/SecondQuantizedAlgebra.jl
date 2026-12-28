# Exact π atom, 24th-root-of-unity phase folding, Gaussian/quadratic square-root
# denesting, and bounded norm-based radical denominator rationalization.

const PI_ATOM = SymbolicUtils.unwrap(Num(π))

@noinline poly_scale_native(p::Poly, c::ExactScalar)::ExactScalar = csr_poly_scale(p, native_scalar(c))

@noinline function poly_or_native_mul(a::ExactScalar, b::ExactScalar)::ExactScalar
    ta, tb = a.tail, b.tail
    ta isa Native && tb isa Native && return mul_native(native_scalar(a), native_scalar(b))
    ta isa Poly && tb isa Poly && return csr_poly_mul(ta, tb)
    ta isa Poly && tb isa Native && return poly_scale_native(ta, b)
    tb isa Poly && ta isa Native && return poly_scale_native(tb, a)
    throw(ArgumentError("poly_or_native_mul requires Native or Poly operands"))
end

@inline function is_pi_atom(x::RawExpression)::Bool
    SymbolicUtils.isconst(x) && return x.val isa Irrational{:π}
    return is_call_of(x, identity) && length(SymbolicUtils.arguments(x)) == 1 &&
        is_pi_atom(only(SymbolicUtils.arguments(x)))
end
@inline is_pi_atom(_) = false

function pi_multiple(x::RawExpression)::Tuple{Bool, Rational{Int}}
    is_pi_atom(x) && return (true, 1 // 1)
    is_call_of(x, *) || return (false, 0 // 1)
    found_pi, coeff = false, BigInt(1) // BigInt(1)
    for a in SymbolicUtils.arguments(x)
        if is_pi_atom(a)
            found_pi && return (false, 0 // 1)
            found_pi = true
        elseif is_exact_number(a)
            coeff *= exact_number(a)
        else
            return (false, 0 // 1)
        end
    end
    found_pi || return (false, 0 // 1)
    reduced = mod(coeff, BigInt(2) // BigInt(1))
    return fits_small(reduced) ? (true, Rational{Int}(reduced)) : (false, 0 // 1)
end

function split_pi_offset(u::RawExpression)::Tuple{Bool, Rational{Int}, RawExpression}
    ok, q = pi_multiple(u)
    (ok && 12 % denominator(q) == 0) && return (true, q, RAW_ZERO)
    is_call_of(u, +) || return (false, 0 // 1, u)
    twelfths, found, rest = 0, false, RawExpression[]
    for a in SymbolicUtils.arguments(u)
        a_ok, aq = pi_multiple(a)
        if a_ok && 12 % denominator(aq) == 0
            twelfths = mod(twelfths + numerator(aq) * div(12, denominator(aq)), 24)
            found = true
        else
            push!(rest, a)
        end
    end
    found || return (false, 0 // 1, u)
    r_q = twelfths // 12
    rem = if isempty(rest)
        RAW_ZERO
    elseif length(rest) == 1
        rest[1]
    else
        reduce(+, rest)
    end
    return (true, r_q, rem)
end

# Precomputed 24th roots of unity e^{i * k * π / 12} (k = 0:23) in ℚ(i)[√2, √3],
# stored in canonical degrevlex CSR order.
const TWENTYFOURTH_ROOTS::NTuple{24, ExactScalar} = let r2 = radical_atom(2), r3 = radical_atom(3)
    rf, h = VAR_RADICAL | VAR_REAL, 1 // 2
    v2, f2 = RawExpression[r2], UInt8[rf]
    v3, f3 = RawExpression[r3], UInt8[rf]
    v23, f23 = RawExpression[r2, r3], UInt8[rf, rf]
    o1, o2, o23 = Int32[1, 2], Int32[1, 1, 2], Int32[1, 2, 4]
    i1, i23 = UInt32[1], UInt32[1, 1, 2]
    e1, e23 = Rational{Int}[h], Rational{Int}[h, h, h]
    first_quad = (
        CNUM_ONE,
        poly_coeff(Poly(v23, f23, ExactComplex[unsafe_gaussian(1, -1, 4), unsafe_gaussian(1, 1, 4)], o23, i23, e23)),
        poly_coeff(Poly(v3, f3, ExactComplex[unsafe_gaussian(0, 1, 2), unsafe_gaussian(1, 0, 2)], o2, i1, e1)),
        poly_coeff(Poly(v2, f2, ExactComplex[unsafe_gaussian(1, 1, 2)], o1, i1, e1)),
        poly_coeff(Poly(v3, f3, ExactComplex[unsafe_gaussian(1, 0, 2), unsafe_gaussian(0, 1, 2)], o2, i1, e1)),
        poly_coeff(Poly(v23, f23, ExactComplex[unsafe_gaussian(-1, 1, 4), unsafe_gaussian(1, 1, 4)], o23, i23, e23)),
    )
    units = (EXACT_ONE, EXACT_IM, -EXACT_ONE, -EXACT_IM)
    ntuple(24) do idx
        q, m = divrem(idx - 1, 6)
        base = first_quad[m + 1]
        q == 0 && return base
        u = units[q + 1]
        base.tail isa Native ? native(scalar_mul(native_scalar(base)::ExactComplex, u)) :
            csr_poly_scale(base.tail::Poly, u)
    end
end

function expim_pi(r::Rational)::ExactScalar
    reduced = mod(r, 2)
    d = denominator(reduced)
    return (d <= 12 && 12 % d == 0) ?
        TWENTYFOURTH_ROOTS[Int(numerator(reduced) * div(12, d)) + 1] :
        phase_coeff_no_pi(Num(reduced * PI_ATOM))
end
expim_pi(n::Integer)::ExactScalar = iseven(n) ? CNUM_ONE : CNUM_NEG1

@inline function cispi_const(z::ExactGaussian, c::ExactScalar)::ExactScalar
    iszero(z.im) || nonreal_phase_argument(c)
    return expim_pi(z.re // z.den)
end
@inline function cispi_const(z::ComplexF64, c::ExactScalar)::ExactScalar
    iszero(imag(z)) || nonreal_phase_argument(c)
    return native(cispi(real(z)))
end

Base.cis(c::ExactScalar)::ExactScalar = expim(c)

function Base.cispi(c::ExactScalar)::ExactScalar
    is_native(c) && return cispi_const(native_scalar(c), c)
    t = coeff_tail(c)
    t isa Poly && is_constant_poly(t) && return cispi_const(poly_constant_scalar(t), c)
    cnum_is_real(c) || nonreal_phase_argument(c)
    return expim(c * atom_coeff(PI_ATOM))
end

"""
    denest_gaussian_sqrt(z::ExactGaussian) -> Union{Nothing, ExactScalar}

Exact square root of a non-real Gaussian rational `a + b*im` when its norm `a^2 + b^2` is
an exact rational square `d^2`: `sqrt(a + b*im) = sqrt((d + a)/2) + sign(b)*im*sqrt((d - a)/2)`.
"""
function denest_gaussian_sqrt(z::ExactGaussian)
    iszero(z.im) && return nothing
    a, b = Rational{BigInt}(z.re, z.den), Rational{BigInt}(z.im, z.den)
    exact, d = exact_rational_root(a * a + b * b, 1 // 2)
    exact || return nothing
    re_rad = numeric_radical((d + a) // 2, 1 // 2, RAW_ONE)
    im_rad = numeric_radical((d - a) // 2, 1 // 2, RAW_ONE)
    (is_raw_coeff(re_rad) || is_raw_coeff(im_rad)) && return nothing
    return b > 0 ? re_rad + CNUM_IM * im_rad : re_rad - CNUM_IM * im_rad
end

"""
    denest_quadratic_sqrt(p::Poly) -> Union{Nothing, ExactScalar}

Exact square root of a 2-term real quadratic surd `a + b*sqrt(c)` with `a > 0` when
`a^2 - b^2 * c` is a positive rational square `d^2`.
"""
function denest_quadratic_sqrt(p::Poly)
    poly_nterms(p) == 2 || return nothing
    c1, c2 = csr_term_is_constant(p, 1), csr_term_is_constant(p, 2)
    c1 == c2 && return nothing
    const_idx, surd_idx = c1 ? (1, 2) : (2, 1)
    sa, sb = csr_term_scalar(p, const_idx), csr_term_scalar(p, surd_idx)
    sa isa ExactGaussian || return nothing
    sb isa ExactGaussian || return nothing
    (iszero(sa.im) && iszero(sb.im)) || return nothing
    rad = one(BigInt)
    @inbounds for k in Int(p.offsets[surd_idx]):(Int(p.offsets[surd_idx + 1]) - 1)
        vid = p.var_ids[k]
        (!iszero(p.var_flags[vid] & VAR_RADICAL) && p.exps[k] == 1 // 2) || return nothing
        rad *= BigInt(p.vars[vid].val::RadicalPrime)
    end
    a, b = Rational{BigInt}(sa.re, sa.den), Rational{BigInt}(sb.re, sb.den)
    disc = a * a - b * b * rad
    (a > 0 && disc > 0) || return nothing
    exact, d = exact_rational_root(disc, 1 // 2)
    exact || return nothing
    u = numeric_radical((a + d) // 2, 1 // 2, RAW_ONE)
    v = numeric_radical((a - d) // 2, 1 // 2, RAW_ONE)
    (is_raw_coeff(u) || is_raw_coeff(v)) && return nothing
    return b > 0 ? u + v : u - v
end

const MAX_RATIONALIZE_PRIMES = 4

function flip_radical_sign_typed(
        p::Poly, scalars::Vector{E}, vid::UInt32,
    )::ExactScalar where {E <: ExactGaussian}
    out = Vector{E}(undef, length(scalars))
    @inbounds for i in eachindex(scalars)
        s = scalars[i]
        out[i] = iszero(csr_find_var_in_term(p, i, vid)) ? s :
            pack_scalar(E, normalize_scalar(-unpack_scalar(s)))
    end
    return from_csr_poly(Poly(p.vars, p.var_flags, out, p.offsets, p.var_ids, p.exps))
end

"""
    try_rationalize_radical(p::Poly) -> Union{Nothing, ExactScalar}

Exact norm-based denominator rationalization for an exact polynomial over at most
`MAX_RATIONALIZE_PRIMES` (= 4) distinct prime square roots (`1 / (1 + √2) -> √2 - 1`).
"""
function try_rationalize_radical(p::Poly)
    (
        csr_has_flag(p, VAR_RADICAL) && !csr_has_float(p) &&
            1 <= length(p.vars) <= MAX_RATIONALIZE_PRIMES &&
            all(is_radical_atom, p.vars) && all(==(1 // 2), p.exps)
    ) || return nothing
    num, den = CNUM_ONE, poly_coeff(p)
    for prime in p.vars
        dt = den.tail
        dt isa Poly || break
        vid = find_var_id(dt, prime)
        iszero(vid) && continue
        conj_factor = flip_radical_sign_typed(dt, dt.scalars, vid)
        num = poly_or_native_mul(num, conj_factor)
        den = poly_or_native_mul(den, conj_factor)
        iszero(den) && return nothing
    end
    dt = den.tail
    return (dt isa Native || (dt isa Poly && is_constant_poly(dt))) ?
        poly_or_native_mul(num, inv(den)) : nothing
end
