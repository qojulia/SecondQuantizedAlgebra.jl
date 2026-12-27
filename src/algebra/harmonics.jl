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

harmonic(q::Union{QSym, QAdd}, ω::Real, t::Num, n::Integer) =
    map_coefficients(harmonic_map(ω, t, n), q)

function harmonic_map(ω::Real, t::Num, n::Integer)
    harmonics(CNUM_ZERO, ω, t)
    return c -> harmonic(c, ω, t, n)
end
