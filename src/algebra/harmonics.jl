"""
    harmonics(x::Union{QSym, QAdd, SuperOperator, Lindbladian}, ω::Real, t::Num) -> Dict{Int}

Decompose a quantum expression, [`SuperOperator`](@ref), or [`Lindbladian`](@ref) into its
Fourier components in base frequency `ω`, so that

```julia
x == sum(xₙ * expim(n * ω * t) for (n, xₙ) in harmonics(x, ω, t))
```

after [`exponential_form`](@ref). Zero components are omitted.

For a `Lindbladian` the projection acts on the GKSL form (`H`, rates, and jumps) and returns
a `Lindbladian`; a jump `J = Σ Jₘ expim(m ω t)` with partner `K = Σ Kₗ expim(l ω t)`
contributes `𝒟[Jₘ, Kₗ]` to harmonic `m - l`. Only the secular (`n = 0`) part is again
Hermiticity preserving in general.

See also [`harmonic`](@ref), [`secular`](@ref).
"""
harmonics(op::QSym, ω::Real, t::Num) =
    harmonics(to_qadd(op), ω, t)

function harmonic_parts(args::Dict{K, CNum}, ω::Real, t::Num) where {K}
    isempty(args) && harmonics(CNUM_ZERO, ω, t)
    parts = Dict{Int, Dict{K, CNum}}()
    for (term, c) in args, (n, cn) in harmonics(c, ω, t)
        addto_key!(get!(Dict{K, CNum}, parts, n), copy_key(term), cn)
    end
    return parts
end

harmonics(q::QAdd{A}, ω::Real, t::Num) where {A} = Dict{Int, QAdd{A}}(
    n => QAdd(d, drop_unused_indices(d, q.indices)) for (n, d) in harmonic_parts(q.arguments, ω, t)
)

"""
    harmonic(x::Union{QSym, QAdd, SuperOperator, Lindbladian}, ω::Real, t::Num, n::Integer)

The coefficient of `expim(n * ω * t)` in `x`, preserving the type of `x`. Every phase in
`x` must be an exact integer multiple of `ω * t` plus a constant; see [`harmonics`](@ref).

# Examples

```julia
@variables ω0::Real ωd::Real F::Real t::Real
@qnumbers a::Destroy(FockSpace(:a))
H = ω0 * a' * a - F * (a + a') * (expim(ωd * t) + expim(-ωd * t)) / 2
Ht = transform(H, Rotation(a, ωd * t, t))
secular(Ht, ωd, t)      # (ω0 - ωd) a'a - F/2 (a + a')
harmonic(Ht, ωd, t, 2)  # -F/2 a'
```

See also [`secular`](@ref), [`phase_terms`](@ref).
"""
harmonic(q::Union{QSym, QAdd}, ω::Real, t::Num, n::Integer) =
    map_coefficients(harmonic_map(ω, t, n), q)

function harmonic_map(ω::Real, t::Num, n::Integer)
    harmonics(CNUM_ZERO, ω, t)
    return c -> harmonic(c, ω, t, n)
end
