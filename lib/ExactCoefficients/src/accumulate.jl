# Single-pass mutable polynomial accumulation for linear-time sums of `Coeff`.

"""
    CoeffAccumulator

Mutable accumulator for summing many [`Coeff`](@ref) values in linear time, avoiding the
quadratic cost of chained `+`. Add terms with [`accumulate!`](@ref) and finalize with
[`build`](@ref).

# Examples

```jldoctest
julia> using ExactCoefficients: CoeffAccumulator, accumulate!, build

julia> @variables g;

julia> acc = CoeffAccumulator();

julia> for k in 1:4; accumulate!(acc, Coeff(k * g)); end

julia> build(acc) == Coeff(10g)
true
```

See also [`accumulate!`](@ref), [`build`](@ref).
"""
mutable struct CoeffAccumulator
    native_sum::Coeff
    small_terms::Vector{Monomial{ExactComplex}}
    big_terms::Vector{Monomial{BigExactComplex}}
    index::Dict{MonomialKey, Int}
    is_big::Bool
    rat_sum::Coeff
    has_rat::Bool
    raw_sum::Coeff
    has_raw::Bool
end

function CoeffAccumulator(hint::Int = 0)
    small = Monomial{ExactComplex}[]
    idx = Dict{MonomialKey, Int}()
    if hint > 0
        sizehint!(small, hint)
        sizehint!(idx, hint)
    end
    return CoeffAccumulator(
        CNUM_ZERO, small, Monomial{BigExactComplex}[], idx, false,
        CNUM_ZERO, false, CNUM_ZERO, false,
    )
end

@noinline function promote_accumulator_to_big!(acc::CoeffAccumulator)
    acc.is_big && return acc
    sizehint!(acc.big_terms, length(acc.small_terms))
    for m in acc.small_terms
        push!(acc.big_terms, as_tier(BigExactComplex, m))
    end
    empty!(acc.small_terms)
    acc.is_big = true
    return acc
end

function add_monomial_big!(acc::CoeffAccumulator, m::Monomial)
    mb = as_tier(BigExactComplex, m)
    key = MonomialKey(mb.syms, mb.exps)
    pos = get(acc.index, key, 0)
    if iszero(pos)
        push!(acc.big_terms, normalize_monomial(mb))
        acc.index[key] = length(acc.big_terms)
    else
        acc.big_terms[pos] = add_scalars(acc.big_terms[pos], mb)
    end
    return acc
end

function add_monomial_small!(acc::CoeffAccumulator, m::Monomial{ExactComplex})
    key = MonomialKey(m.syms, m.exps)
    pos = get(acc.index, key, 0)
    if iszero(pos)
        push!(acc.small_terms, normalize_monomial(m))
        acc.index[key] = length(acc.small_terms)
        return acc
    end
    try
        acc.small_terms[pos] = add_scalars(acc.small_terms[pos], m)
    catch err
        err isa OverflowError || rethrow()
        promote_accumulator_to_big!(acc)
        acc.big_terms[pos] = add_scalars(acc.big_terms[pos], as_tier(BigExactComplex, m))
    end
    return acc
end

function add_poly_terms!(acc::CoeffAccumulator, terms::Vector{Monomial{ExactComplex}})
    if acc.is_big
        for m in terms
            add_monomial_big!(acc, m)
        end
    else
        for m in terms
            if acc.is_big
                add_monomial_big!(acc, m)
            else
                add_monomial_small!(acc, m)
            end
        end
    end
    return acc
end

function add_poly_terms!(acc::CoeffAccumulator, terms::Vector{Monomial{BigExactComplex}})
    acc.is_big || promote_accumulator_to_big!(acc)
    for m in terms
        add_monomial_big!(acc, m)
    end
    return acc
end

"""
    accumulate!(acc::CoeffAccumulator, c::Coeff) -> CoeffAccumulator
    accumulate!(acc::CoeffAccumulator, c::Coeff, scale::Coeff) -> CoeffAccumulator

Add `c` (or `c * scale`) into `acc` in place.

See also [`CoeffAccumulator`](@ref), [`build`](@ref).
"""
function accumulate!(acc::CoeffAccumulator, c::Coeff)
    iszero(c) && return acc
    t = coeff_tail(c)
    if t isa Native
        s = acc.native_sum + c
        if s.tail isa Native
            acc.native_sum = s
        else
            acc.native_sum = CNUM_ZERO
            add_poly_terms!(acc, poly_to_terms(s.tail::Poly))
        end
    elseif t isa Poly
        add_poly_terms!(acc, poly_to_terms(t))
    elseif t isa RatFunc
        acc.rat_sum = acc.has_rat ? acc.rat_sum + c : c
        acc.has_rat = true
    else
        acc.raw_sum = acc.has_raw ? acc.raw_sum + c : c
        acc.has_raw = true
    end
    return acc
end

function accumulate!(acc::CoeffAccumulator, c::Coeff, scale::Coeff)
    (iszero(c) || iszero(scale)) && return acc
    return accumulate!(acc, isone(scale) ? c : c * scale)
end

function finalize_terms!(terms::Vector{Monomial{E}}) where {E}
    filter!(t -> !scalar_iszero(t), terms)
    if length(terms) <= 32
        insertion_sort!(terms, term_less)
    else
        sort!(terms; alg = MergeSort, lt = term_less)
    end
    return from_poly(terms)
end

"""
    build(acc::CoeffAccumulator) -> Coeff

Finalize `acc` into a canonical [`Coeff`](@ref). `acc` should not be mutated after `build`.

See also [`CoeffAccumulator`](@ref), [`accumulate!`](@ref).
"""
function build(acc::CoeffAccumulator)::Coeff
    has_poly = acc.is_big ? !isempty(acc.big_terms) : !isempty(acc.small_terms)
    result = if has_poly
        if !iszero(acc.native_sum)
            z = native_scalar(acc.native_sum)
            if acc.is_big
                add_monomial_big!(acc, constant_term(BigExactComplex, z))
            else
                add_monomial_small!(acc, constant_term(ExactComplex, z))
            end
        end
        acc.is_big ? finalize_terms!(acc.big_terms) : finalize_terms!(acc.small_terms)
    else
        acc.native_sum
    end
    if acc.has_rat
        result = iszero(result) ? acc.rat_sum : result + acc.rat_sum
    end
    return acc.has_raw ? result + acc.raw_sum : result
end

function Base.sum(a::AbstractArray{Coeff})
    n = length(a)
    n == 0 && return CNUM_ZERO
    n == 1 && return first(a)
    acc = CoeffAccumulator(min(n, 64))
    @inbounds for x in a
        accumulate!(acc, x)
    end
    return build(acc)
end
