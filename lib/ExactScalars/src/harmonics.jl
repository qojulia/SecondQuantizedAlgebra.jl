# Scalar Fourier decomposition, single-tone and multi-tone harmonics, and secular
# projection directly on `ExactScalar`, without `Symbolics.derivative`.

"""
    FrequencyTerm

One linear-in-`t` Fourier component `amplitude * expim(frequency * t)` returned by
[`frequency_terms`](@ref). Any `t`-independent phase offset is absorbed into `amplitude`
as an [`expim`](@ref) factor.

See also [`frequency_terms`](@ref), [`PhaseTerm`](@ref).
"""
struct FrequencyTerm
    amplitude::ExactScalar
    frequency::ExactScalar
end

@noinline harmonic_arg_error(msg::String) = throw(ArgumentError(msg))

function validate_time_var(t)::RawExpression
    atom = unwrap_var_atom(t)
    SymbolicUtils.issym(atom) ||
        harmonic_arg_error("the time argument must be a symbolic variable; got `$t`")
    return atom
end

function extract_linear_phase_coeff(
        pc::ExactScalar, phase::Num, t_atom::RawExpression, t,
    )::Tuple{ExactScalar, ExactScalar}
    iszero(pc) && return (CNUM_ZERO, CNUM_ZERO)
    pt = coeff_tail(pc)
    pt isa Native && return (CNUM_ZERO, pc)
    nonlinear_err() = harmonic_arg_error("the phase `$phase` is not linear in `$t`")
    if pt isa Poly
        series_poly_has_nested_var(pt, t_atom) && nonlinear_err()
        id_t = find_var_id(pt, t_atom)
        iszero(id_t) && return (CNUM_ZERO, pc)
        @inbounds for k in eachindex(pt.var_ids)
            if pt.var_ids[k] == id_t
                e = pt.exps[k]
                (e == 0 // 1 || e == 1 // 1) || nonlinear_err()
            end
        end
        return (coeff(pc, t_atom), truncate_order(pc, t_atom; min = 0, max = 0))
    elseif pt isa RatFunc
        den_depends_on_atom(pt.den, t_atom) && nonlinear_err()
        num_freq, num_off = extract_linear_phase_coeff(poly_coeff(pt.num), phase, t_atom, t)
        return (
            ratfunc_build(coeff_as_poly(num_freq), copy(pt.den)),
            ratfunc_build(coeff_as_poly(num_off), copy(pt.den)),
        )
    end
    raw_depends_on(pt.expr, t_atom) || return (CNUM_ZERO, pc)
    t_num = Num(t_atom)
    rate = expand(Symbolics.derivative(phase, t_num))
    raw_depends_on(SymbolicUtils.unwrap(rate), t_atom) && nonlinear_err()
    return (to_cnum(rate), to_cnum(expand(phase - rate * t_num)))
end

"""
    frequency_terms(c, t) -> Vector{FrequencyTerm}

Decompose scalar `c` into linear-in-`t` Fourier components `amplitude * expim(frequency * t)`.
Any `t`-independent phase offset is absorbed into `amplitude` via [`expim`](@ref).

Throws an `ArgumentError` if any amplitude depends on `t` outside a phase or if any phase
is nonlinear in `t`.

# Examples

```jldoctest
julia> using ExactScalars: frequency_terms

julia> @variables ω t φ;

julia> terms = frequency_terms(expim(ω * t + φ) + expim(-ω * t), t);

julia> length(terms)
2
```

See also [`FrequencyTerm`](@ref), [`phase_terms`](@ref), [`harmonics`](@ref).
"""
function frequency_terms(c::ExactScalar, t)::Vector{FrequencyTerm}
    t_atom = validate_time_var(t)
    pts = phase_terms(c)
    isempty(pts) && return FrequencyTerm[]
    out = FrequencyTerm[]
    slots = Dict{ExactScalar, Int}()
    for pt in pts
        depends_on(pt.amplitude, t_atom) && harmonic_arg_error(
            "the amplitude `$(to_num(pt.amplitude))` depends on `$t` outside a phase " *
                "`expim(n*ω*$t)`, so it is not a finite sum of harmonics",
        )
        freq, offset = extract_linear_phase_coeff(to_cnum(pt.phase), pt.phase, t_atom, t)
        amp = iszero(offset) ? pt.amplitude : pt.amplitude * phase_coeff(raw_tail(offset), false)
        iszero(amp) && continue
        k = get(slots, freq, 0)
        if iszero(k)
            push!(out, FrequencyTerm(amp, freq))
            slots[freq] = length(out)
        else
            out[k] = FrequencyTerm(out[k].amplitude + amp, freq)
        end
    end
    return filter!(ft -> !iszero(ft.amplitude), out)
end

frequency_terms(x::ScalarInput, t) = frequency_terms(to_cnum(x), t)

function validate_base_frequency(ω, t_atom::RawExpression, t)::ExactScalar
    freq = to_cnum(ω)
    iszero(freq) && harmonic_arg_error("the base frequency must be nonzero")
    depends_on(freq, t_atom) && harmonic_arg_error("the base frequency `$ω` depends on `$t`")
    cnum_is_real(freq) || harmonic_arg_error("the base frequency `$ω` must be real")
    return freq
end

function try_exact_int(c::ExactScalar)::Tuple{Bool, Int}
    ok, n = try_int(c)
    return ok ? (ok, n) : try_int(simplify_prefactor(c))
end

function single_tone_order(rate::ExactScalar, frequency::ExactScalar, ω, t)::Int
    iszero(rate) && return 0
    ok, n = try_exact_int(rate / frequency)
    (ok && iszero(rate - n * frequency)) || harmonic_arg_error(
        "the phase `$(to_num(rate * to_cnum(t)))` is not an integer multiple of `$ω * $t`",
    )
    return n
end

function collect_harmonics(
        ::Type{K}, order_fn::F, c::ExactScalar, t_atom::RawExpression,
    )::Dict{K, ExactScalar} where {K, F}
    out = Dict{K, ExactScalar}()
    for ft in frequency_terms(c, t_atom)
        key = order_fn(ft.frequency)::K
        total = get(out, key, CNUM_ZERO) + ft.amplitude
        iszero(total) ? delete!(out, key) : (out[key] = total)
    end
    return out
end

"""
    harmonics(c, ω, t) -> Dict{Int, ExactScalar}
    harmonics(c, freqs::NTuple{K, Any}, t) -> Dict{NTuple{K, Int}, ExactScalar}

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
function harmonics(c::ExactScalar, ω, t)::Dict{Int, ExactScalar}
    t_atom = validate_time_var(t)
    frequency = validate_base_frequency(ω, t_atom, t)
    return collect_harmonics(Int, f -> single_tone_order(f, frequency, ω, t), c, t_atom)
end

harmonics(x::ScalarInput, ω, t) = harmonics(to_cnum(x), ω, t)

# Term basis decomposition for exact multi-tone integer matching.
function each_basis_term_poly(f::F, p::Poly, scalars::Vector{E})::Bool where {F, E <: ExactGaussian}
    @inbounds for i in eachindex(scalars)
        syms, exps = csr_term_factors(p, i)
        f(FactorKey{RawExpression}(syms, exps), scalar_coeff(unpack_scalar(scalars[i]))) || return false
    end
    return true
end

function each_basis_term(f::F, c::ExactScalar)::Bool where {F}
    iszero(c) && return true
    t = coeff_tail(c)
    t isa Native && return f(FactorKey{RawExpression}(EMPTY_VARS, EMPTY_EXPS), c)
    t isa Poly && return each_basis_term_poly(f, t, t.scalars)
    return f(FactorKey{RawExpression}(RawExpression[raw_tail(c)], Rational{Int}[1 // 1]), CNUM_ONE)
end

function coeff_basis_vector(
        basis::Dict{FactorKey{RawExpression}, Int}, c::ExactScalar,
    )::Tuple{Bool, Vector{ExactScalar}}
    vec = fill(CNUM_ZERO, length(basis))
    ok = each_basis_term(c) do key, w
        idx = get(basis, key, 0)
        idx == 0 && return false
        vec[idx] = vec[idx] + w
        return true
    end
    return (ok, vec)
end

struct MultiToneBasis{K}
    freqs::NTuple{K, ExactScalar}
    common_den::ExactScalar
    term_index::Dict{FactorKey{RawExpression}, Int}
    pivot_rows::Vector{Int}
    pivot_lu::ExactLU
end

function build_multitone_basis(freqs::NTuple{K, Any}, t_atom::RawExpression, t)::MultiToneBasis{K} where {K}
    K >= 1 || harmonic_arg_error("multi-tone harmonics requires at least one base frequency")
    fcoeffs = ntuple(j -> validate_base_frequency(freqs[j], t_atom, t), Val(K))
    den_lcm = DenFactors()
    for j in 1:K
        tj = coeff_tail(fcoeffs[j])
        tj isa RatFunc || continue
        for (f, e) in tj.den
            idx = findfirst(p -> isequal(p.first, f), den_lcm)
            if idx === nothing
                push!(den_lcm, f => e)
            elseif e > den_lcm[idx].second
                den_lcm[idx] = f => e
            end
        end
    end
    common_den = isempty(den_lcm) ? CNUM_ONE : poly_coeff(den_product_poly(den_lcm))
    scaled = isone(common_den) ? fcoeffs : ntuple(j -> fcoeffs[j] * common_den, Val(K))
    basis = Dict{FactorKey{RawExpression}, Int}()
    for j in 1:K
        each_basis_term(scaled[j]) do key, _
            haskey(basis, key) || (basis[key] = length(basis) + 1)
            true
        end
    end
    m = length(basis)
    At = Matrix{ExactScalar}(undef, K, m)
    for j in 1:K
        _, col = coeff_basis_vector(basis, scaled[j])
        @inbounds At[j, :] = col
    end
    _, pivs = rref(At)
    length(pivs) == K || harmonic_arg_error(
        "base frequencies `$freqs` are not linearly independent over the rationals",
    )
    P = ExactScalar[At[j, pivs[i]] for i in 1:K, j in 1:K]
    return MultiToneBasis{K}(fcoeffs, common_den, basis, pivs, LinearAlgebra.lu(P))
end

function multitone_order(mt::MultiToneBasis{K}, rate::ExactScalar, freqs, t)::NTuple{K, Int} where {K}
    iszero(rate) && return ntuple(_ -> 0, Val(K))
    fail() = harmonic_arg_error(
        "the phase `$(to_num(rate * to_cnum(t)))` is not an integer combination of `$freqs * $t`",
    )
    ok, b = coeff_basis_vector(mt.term_index, isone(mt.common_den) ? rate : rate * mt.common_den)
    ok || fail()
    sol = mt.pivot_lu \ ExactScalar[b[r] for r in mt.pivot_rows]
    ints = Vector{Int}(undef, K)
    recon = CNUM_ZERO
    for j in 1:K
        ok_j, n_j = try_exact_int(sol[j])
        ok_j || fail()
        ints[j] = n_j
        iszero(n_j) || (recon = recon + n_j * mt.freqs[j])
    end
    iszero(rate - recon) || fail()
    return ntuple(j -> ints[j], Val(K))
end

function harmonics(c::ExactScalar, freqs::NTuple{K, Any}, t)::Dict{NTuple{K, Int}, ExactScalar} where {K}
    t_atom = validate_time_var(t)
    mt = build_multitone_basis(freqs, t_atom, t)
    return collect_harmonics(NTuple{K, Int}, f -> multitone_order(mt, f, freqs, t), c, t_atom)
end

"""
    harmonic(c, ω, t, n::Integer) -> ExactScalar
    harmonic(c, freqs::NTuple{K, Any}, t, ns::NTuple{K, Integer}) -> ExactScalar

Extract the single harmonic component `n` (or multi-tone harmonic tuple `ns`) of scalar `c`.

# Examples

```jldoctest
julia> using ExactScalars: harmonic

julia> @variables ω t g;

julia> harmonic(g * (expim(ω * t) + expim(-ω * t)) / 2, ω, t, 1)
(1//2)*g
```

See also [`harmonics`](@ref), [`secular`](@ref).
"""
harmonic(c::ExactScalar, ω, t, n::Integer)::ExactScalar = get(harmonics(c, ω, t), Int(n), CNUM_ZERO)
harmonic(x::ScalarInput, ω, t, n)::ExactScalar = harmonic(to_cnum(x), ω, t, n)
function harmonic(c::ExactScalar, freqs::NTuple{K, Any}, t, ns::NTuple{K, Integer})::ExactScalar where {K}
    return get(harmonics(c, freqs, t), ntuple(j -> Int(ns[j]), Val(K)), CNUM_ZERO)
end

"""
    secular(c, ω, t) -> ExactScalar
    secular(c, freqs::NTuple{K, Any}, t) -> ExactScalar

Extract the time-independent (`n = 0` or all-zero tuple) secular component of scalar `c`.

# Examples

```jldoctest
julia> @variables ω t g Δ;

julia> secular(Δ + g * expim(ω * t) + g * expim(-ω * t), ω, t) == ExactScalar(Δ)
true
```

See also [`harmonics`](@ref), [`harmonic`](@ref).
"""
secular(c::ExactScalar, ω, t)::ExactScalar = harmonic(c, ω, t, 0)
secular(x::ScalarInput, ω, t)::ExactScalar = secular(to_cnum(x), ω, t)
function secular(c::ExactScalar, freqs::NTuple{K, Any}, t)::ExactScalar where {K}
    return harmonic(c, freqs, t, ntuple(_ -> 0, Val(K)))
end
