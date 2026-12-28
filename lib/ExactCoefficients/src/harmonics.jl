# Scalar Fourier decomposition, single-tone and multi-tone harmonics, and secular
# projection directly on `Coeff`, without `Symbolics.derivative`.

"""
    FrequencyTerm

One linear-in-`t` Fourier component `amplitude * expim(frequency * t)` returned by
[`frequency_terms`](@ref). Any `t`-independent phase offset is absorbed into `amplitude`
as an [`expim`](@ref) factor.

See also [`frequency_terms`](@ref), [`PhaseTerm`](@ref).
"""
struct FrequencyTerm
    amplitude::Coeff
    frequency::Coeff
end

@noinline harmonic_arg_error(msg::String) = throw(ArgumentError(msg))

function validate_time_var(t)::RawExpression
    atom = unwrap_var_atom(t)
    SymbolicUtils.issym(atom) ||
        harmonic_arg_error("the time argument must be a symbolic variable; got `$t`")
    return atom
end

function extract_linear_phase(phase::Num, t_atom::RawExpression, t)::Tuple{Coeff, Coeff}
    return extract_linear_phase_coeff(to_cnum(phase), phase, t_atom, t)
end

function extract_linear_phase_coeff(
        pc::Coeff, phase::Num, t_atom::RawExpression, t,
    )::Tuple{Coeff, Coeff}
    iszero(pc) && return (CNUM_ZERO, CNUM_ZERO)
    pt = coeff_tail(pc)
    if pt isa Native
        return (CNUM_ZERO, pc)
    elseif pt isa Poly
        if series_poly_has_nested_var(pt, t_atom)
            harmonic_arg_error("the phase `$phase` is not linear in `$t`")
        end
        id_t = find_var_id(pt, t_atom)
        id_t == UInt32(0) && return (CNUM_ZERO, pc)
        # Verify every term has t-exponent in {0, 1}.
        @inbounds for i in eachindex(pt.scalars)
            lo = Int(pt.offsets[i])
            hi = Int(pt.offsets[i + 1]) - 1
            for k in lo:hi
                if pt.var_ids[k] == id_t
                    e = pt.exps[k]
                    (e == 0 // 1 || e == 1 // 1) ||
                        harmonic_arg_error("the phase `$phase` is not linear in `$t`")
                end
            end
        end
        freq = coeff(pc, t_atom)
        offset = truncate_order(pc, t_atom; min = 0, max = 0)
        return (freq, offset)
    elseif pt isa RatFunc
        den_depends_on_atom(pt.den, t_atom) &&
            harmonic_arg_error("the phase `$phase` is not linear in `$t`")
        num_freq, num_off = extract_linear_phase_coeff(poly_coeff(pt.num), phase, t_atom, t)
        den_c = CNUM_ONE
        for (f, e) in pt.den
            den_c = den_c * pow_cnum_integer(poly_coeff(f), e)
        end
        return (num_freq / den_c, num_off / den_c)
    end
    # Fallback for RawSymbolicCoeff phases (e.g. non-polynomial constant factors * t).
    raw_depends_on(pt.expr, t_atom) || return (CNUM_ZERO, pc)
    t_num = Num(t_atom)
    rate = expand(Symbolics.derivative(phase, t_num))
    raw_depends_on(SymbolicUtils.unwrap(rate), t_atom) &&
        harmonic_arg_error("the phase `$phase` is not linear in `$t`")
    freq = to_cnum(rate)
    offset = to_cnum(expand(phase - rate * t_num))
    return (freq, offset)
end

"""
    frequency_terms(c, t) -> Vector{FrequencyTerm}

Decompose scalar `c` into linear-in-`t` Fourier components `amplitude * expim(frequency * t)`.
Any `t`-independent phase offset is absorbed into `amplitude` via [`expim`](@ref).

Throws an `ArgumentError` if any amplitude depends on `t` outside a phase or if any phase
is nonlinear in `t`.

# Examples

```jldoctest
julia> using ExactCoefficients: frequency_terms

julia> @variables ω t φ;

julia> terms = frequency_terms(expim(ω * t + φ) + expim(-ω * t), t);

julia> length(terms)
2
```

See also [`FrequencyTerm`](@ref), [`phase_terms`](@ref), [`harmonics`](@ref).
"""
function frequency_terms(c::Coeff, t)::Vector{FrequencyTerm}
    t_atom = validate_time_var(t)
    pts = phase_terms(c)
    isempty(pts) && return FrequencyTerm[]
    out = FrequencyTerm[]
    slots = Dict{Coeff, Int}()
    for pt in pts
        depends_on(pt.amplitude, t_atom) && harmonic_arg_error(
            "the amplitude `$(to_num(pt.amplitude))` depends on `$t` outside a phase " *
                "`expim(n*ω*$t)`, so it is not a finite sum of harmonics",
        )
        freq, offset = extract_linear_phase(pt.phase, t_atom, t)
        amp = iszero(offset) ? pt.amplitude : pt.amplitude * phase_coeff(raw_tail(offset))
        iszero(amp) && continue
        k = get(slots, freq, 0)
        if iszero(k)
            push!(out, FrequencyTerm(amp, freq))
            slots[freq] = length(out)
        else
            out[k] = FrequencyTerm(out[k].amplitude + amp, freq)
        end
    end
    filter!(ft -> !iszero(ft.amplitude), out)
    return out
end

frequency_terms(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, t) =
    frequency_terms(to_cnum(x), t)

function validate_base_frequency(ω, t_atom::RawExpression, t)::Coeff
    freq = to_cnum(ω)
    iszero(freq) && harmonic_arg_error("the base frequency must be nonzero")
    depends_on(freq, t_atom) &&
        harmonic_arg_error("the base frequency `$ω` depends on `$t`")
    cnum_is_real(freq) || harmonic_arg_error("the base frequency `$ω` must be real")
    return freq
end

function single_tone_order(rate::Coeff, frequency::Coeff, ω, t)::Int
    iszero(rate) && return 0
    ratio = rate / frequency
    ok, n = try_int(ratio)
    ok || ((ok, n) = try_int(simplify_prefactor(ratio)))
    (ok && iszero(rate - n * frequency)) || harmonic_arg_error(
        "the phase `$(to_num(rate * to_cnum(t)))` is not an integer multiple of `$ω * $t`",
    )
    return n
end

"""
    harmonics(c, ω, t) -> Dict{Int, Coeff}
    harmonics(c, freqs::NTuple{K, Any}, t) -> Dict{NTuple{K, Int}, Coeff}

Decompose scalar `c` into its Fourier harmonics in base frequency `ω` (or linearly
independent multi-tone base frequencies `freqs`). Zero components are omitted.

# Examples

```jldoctest
julia> @variables ω t g;

julia> h = harmonics(g * (expim(ω * t) + expim(-ω * t)) / 2 + 1, ω, t);

julia> h[0], h[1]
(1, (1//2)*g)
```

See also [`harmonic`](@ref), [`secular`](@ref), [`frequency_terms`](@ref).
"""
function harmonics(c::Coeff, ω, t)::Dict{Int, Coeff}
    t_atom = validate_time_var(t)
    frequency = validate_base_frequency(ω, t_atom, t)
    fts = frequency_terms(c, t_atom)
    out = Dict{Int, Coeff}()
    for ft in fts
        n = single_tone_order(ft.frequency, frequency, ω, t)
        total = get(out, n, CNUM_ZERO) + ft.amplitude
        iszero(total) ? delete!(out, n) : (out[n] = total)
    end
    return out
end

harmonics(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, ω, t) =
    harmonics(to_cnum(x), ω, t)

# Monomial basis decomposition for exact multi-tone integer matching.
const FrequencyMonomialKey = Tuple{Vector{RawExpression}, Vector{Rational{Int}}}

function collect_coeff_monomials!(basis::Dict{FrequencyMonomialKey, Int}, c::Coeff)
    iszero(c) && return basis
    t = coeff_tail(c)
    if t isa Native
        key = (RawExpression[], Rational{Int}[])
        haskey(basis, key) || (basis[key] = length(basis) + 1)
    elseif t isa Poly
        for m in poly_to_terms(t)
            key = (m.syms, m.exps)
            haskey(basis, key) || (basis[key] = length(basis) + 1)
        end
    else
        # Treat opaque non-polynomial frequency atom as its own basis direction.
        raw_expr = raw_tail(c)
        key = (RawExpression[raw_expr], Rational{Int}[1 // 1])
        haskey(basis, key) || (basis[key] = length(basis) + 1)
    end
    return basis
end

function coeff_basis_vector(
        basis::Dict{FrequencyMonomialKey, Int}, c::Coeff,
    )::Tuple{Bool, Vector{Coeff}}
    m = length(basis)
    vec = fill(CNUM_ZERO, m)
    iszero(c) && return (true, vec)
    t = coeff_tail(c)
    if t isa Native
        idx = get(basis, (RawExpression[], Rational{Int}[]), 0)
        idx == 0 && return (false, vec)
        vec[idx] = c
        return (true, vec)
    elseif t isa Poly
        for mon in poly_to_terms(t)
            idx = get(basis, (mon.syms, mon.exps), 0)
            idx == 0 && return (false, vec)
            vec[idx] = vec[idx] + scalar_coeff(monomial_scalar(mon))
        end
        return (true, vec)
    end
    idx = get(basis, (RawExpression[raw_tail(c)], Rational{Int}[1 // 1]), 0)
    idx == 0 && return (false, vec)
    vec[idx] = CNUM_ONE
    return (true, vec)
end

struct MultiToneBasis{K}
    freqs::NTuple{K, Coeff}
    common_den::Coeff
    monomial_index::Dict{FrequencyMonomialKey, Int}
    pivot_rows::Vector{Int}
    pivot_matrix::Matrix{Coeff}
end

function common_frequency_denominator(fcoeffs::NTuple{K, Coeff})::Coeff where {K}
    den_lcm = DenFactors()
    for j in 1:K
        t = coeff_tail(fcoeffs[j])
        t isa RatFunc || continue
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
    isempty(den_lcm) && return CNUM_ONE
    return poly_coeff(den_product_poly(den_lcm))
end

function build_multitone_basis(freqs::NTuple{K, Any}, t_atom::RawExpression, t)::MultiToneBasis{K} where {K}
    K >= 1 || harmonic_arg_error("multi-tone harmonics requires at least one base frequency")
    fcoeffs = ntuple(j -> validate_base_frequency(freqs[j], t_atom, t), Val(K))
    common_den = common_frequency_denominator(fcoeffs)
    scaled = isone(common_den) ? fcoeffs : ntuple(j -> fcoeffs[j] * common_den, Val(K))
    basis = Dict{FrequencyMonomialKey, Int}()
    for j in 1:K
        collect_coeff_monomials!(basis, scaled[j])
    end
    m = length(basis)
    A = Matrix{Coeff}(undef, m, K)
    for j in 1:K
        _, col = coeff_basis_vector(basis, scaled[j])
        @inbounds for i in 1:m
            A[i, j] = col[i]
        end
    end
    # Find K linearly independent rows by applying `rref` to `transpose(A)`.
    At = Matrix{Coeff}(undef, K, m)
    @inbounds for i in 1:m, j in 1:K
        At[j, i] = A[i, j]
    end
    _, pivs = rref(At)
    length(pivs) == K || harmonic_arg_error(
        "base frequencies `$freqs` are not linearly independent over the rationals",
    )
    P = Matrix{Coeff}(undef, K, K)
    @inbounds for i in 1:K, j in 1:K
        P[i, j] = A[pivs[i], j]
    end
    return MultiToneBasis{K}(fcoeffs, common_den, basis, pivs, P)
end

function multitone_order(
        mt::MultiToneBasis{K}, rate::Coeff, freqs, t,
    )::NTuple{K, Int} where {K}
    iszero(rate) && return ntuple(_ -> 0, Val(K))
    scaled_rate = isone(mt.common_den) ? rate : rate * mt.common_den
    ok, b = coeff_basis_vector(mt.monomial_index, scaled_rate)
    ok || harmonic_arg_error(
        "the phase `$(to_num(rate * to_cnum(t)))` is not an integer combination of `$freqs * $t`",
    )
    rhs = Vector{Coeff}(undef, K)
    @inbounds for i in 1:K
        rhs[i] = b[mt.pivot_rows[i]]
    end
    sol = exact_solve(mt.pivot_matrix, rhs)
    ints = Vector{Int}(undef, K)
    recon = CNUM_ZERO
    for j in 1:K
        ok_j, n_j = try_int(sol[j])
        ok_j || ((ok_j, n_j) = try_int(simplify_prefactor(sol[j])))
        ok_j || harmonic_arg_error(
            "the phase `$(to_num(rate * to_cnum(t)))` is not an integer combination of `$freqs * $t`",
        )
        ints[j] = n_j
        if !iszero(n_j)
            recon = recon + n_j * mt.freqs[j]
        end
    end
    iszero(rate - recon) || harmonic_arg_error(
        "the phase `$(to_num(rate * to_cnum(t)))` is not an integer combination of `$freqs * $t`",
    )
    return ntuple(j -> ints[j], Val(K))
end

function harmonics(c::Coeff, freqs::NTuple{K, Any}, t)::Dict{NTuple{K, Int}, Coeff} where {K}
    t_atom = validate_time_var(t)
    mt = build_multitone_basis(freqs, t_atom, t)
    fts = frequency_terms(c, t_atom)
    out = Dict{NTuple{K, Int}, Coeff}()
    for ft in fts
        key = multitone_order(mt, ft.frequency, freqs, t)
        total = get(out, key, CNUM_ZERO) + ft.amplitude
        iszero(total) ? delete!(out, key) : (out[key] = total)
    end
    return out
end

harmonics(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, freqs::NTuple{K, Any}, t) where {K} =
    harmonics(to_cnum(x), freqs, t)

"""
    harmonic(c, ω, t, n::Integer) -> Coeff
    harmonic(c, freqs::NTuple{K, Any}, t, ns::NTuple{K, Integer}) -> Coeff

Extract the single harmonic component `n` (or multi-tone harmonic tuple `ns`) of scalar `c`.

# Examples

```jldoctest
julia> using ExactCoefficients: harmonic

julia> @variables ω t g;

julia> harmonic(g * (expim(ω * t) + expim(-ω * t)) / 2, ω, t, 1)
(1//2)*g
```

See also [`harmonics`](@ref), [`secular`](@ref).
"""
harmonic(c::Coeff, ω, t, n::Integer)::Coeff = get(harmonics(c, ω, t), Int(n), CNUM_ZERO)
harmonic(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, ω, t, n::Integer)::Coeff =
    harmonic(to_cnum(x), ω, t, n)

function harmonic(c::Coeff, freqs::NTuple{K, Any}, t, ns::NTuple{K, Integer})::Coeff where {K}
    key = ntuple(j -> Int(ns[j]), Val(K))
    return get(harmonics(c, freqs, t), key, CNUM_ZERO)
end
harmonic(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, freqs::NTuple{K, Any}, t, ns::NTuple{K, Integer}) where {K} =
    harmonic(to_cnum(x), freqs, t, ns)

"""
    secular(c, ω, t) -> Coeff
    secular(c, freqs::NTuple{K, Any}, t) -> Coeff

Extract the time-independent (`n = 0` or all-zero tuple) secular component of scalar `c`.

# Examples

```jldoctest
julia> @variables ω t g Δ;

julia> secular(Δ + g * expim(ω * t) + g * expim(-ω * t), ω, t) == Coeff(Δ)
true
```

See also [`harmonics`](@ref), [`harmonic`](@ref).
"""
secular(c::Coeff, ω, t)::Coeff = harmonic(c, ω, t, 0)
secular(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, ω, t)::Coeff =
    secular(to_cnum(x), ω, t)

function secular(c::Coeff, freqs::NTuple{K, Any}, t)::Coeff where {K}
    return harmonic(c, freqs, t, ntuple(_ -> 0, Val(K)))
end
secular(x::Union{Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic}, freqs::NTuple{K, Any}, t) where {K} =
    secular(to_cnum(x), freqs, t)
