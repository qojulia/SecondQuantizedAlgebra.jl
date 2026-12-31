# Single-pass mutable polynomial accumulation for linear-time sums of `ExactScalar`.

mutable struct ScalarAccumulator
    native_sum::ExactScalar
    vars::Vector{RawExpression}
    var_index::Dict{RawExpression, UInt32}
    keys::Vector{CsrMonomialKey}
    small_scalars::Vector{ExactComplex}
    big_scalars::Vector{BigExactComplex}
    key_index::Dict{CsrMonomialKey, Int}
    is_big::Bool
    rat_sum::ExactScalar
    raw_sum::ExactScalar
end

function ScalarAccumulator(hint::Int = 0)
    keys = CsrMonomialKey[]
    small = ExactComplex[]
    idx = Dict{CsrMonomialKey, Int}()
    if hint > 0
        sizehint!(keys, hint)
        sizehint!(small, hint)
        sizehint!(idx, hint)
    end
    return ScalarAccumulator(
        CNUM_ZERO, RawExpression[], Dict{RawExpression, UInt32}(),
        keys, small, BigExactComplex[], idx, false,
        CNUM_ZERO, CNUM_ZERO,
    )
end

@noinline function promote_accumulator_to_big!(acc::ScalarAccumulator)
    acc.is_big && return acc
    n = length(acc.small_scalars)
    resize!(acc.big_scalars, n)
    @inbounds for i in 1:n
        acc.big_scalars[i] = rebind_slot(BigExactComplex, acc.small_scalars[i])
    end
    empty!(acc.small_scalars)
    acc.is_big = true
    return acc
end

@inline function upsert_csr_key!(
        acc::ScalarAccumulator, scalars::Vector{E}, key::CsrMonomialKey, slot::E,
    )::Int where {E <: ExactGaussian}
    pos = get(acc.key_index, key, 0)
    if iszero(pos)
        push!(acc.keys, key)
        push!(scalars, slot)
        acc.key_index[key] = length(acc.keys)
        return 0
    end
    return pos
end

function add_csr_term!(acc::ScalarAccumulator, key::CsrMonomialKey, slot::BigExactComplex)
    acc.is_big || promote_accumulator_to_big!(acc)
    pos = upsert_csr_key!(acc, acc.big_scalars, key, slot)
    iszero(pos) || (acc.big_scalars[pos] = slot_add_raw(BigExactComplex, acc.big_scalars[pos], slot))
    return acc
end

function add_csr_term!(acc::ScalarAccumulator, key::CsrMonomialKey, slot::ExactComplex)
    acc.is_big && return add_csr_term!(acc, key, rebind_slot(BigExactComplex, slot))
    pos = upsert_csr_key!(acc, acc.small_scalars, key, slot)
    iszero(pos) && return acc
    try
        acc.small_scalars[pos] = slot_add_raw(ExactComplex, acc.small_scalars[pos], slot)
    catch err
        err isa OverflowError || rethrow()
        promote_accumulator_to_big!(acc)
        acc.big_scalars[pos] = slot_add_raw(
            BigExactComplex, acc.big_scalars[pos], rebind_slot(BigExactComplex, slot),
        )
    end
    return acc
end

function add_poly_scalars!(acc::ScalarAccumulator, p::Poly, scalars::Vector{E}) where {E <: ExactGaussian}
    if E === BigExactComplex
        acc.is_big || promote_accumulator_to_big!(acc)
    end
    csr_for_mapped_terms(acc.vars, acc.var_index, p, scalars) do key, slot
        add_csr_term!(acc, key, slot)
    end
    return acc
end

@inline add_poly!(acc::ScalarAccumulator, p::Poly) = add_poly_scalars!(acc, p, p.scalars)

function accumulate!(acc::ScalarAccumulator, c::ExactScalar)
    iszero(c) && return acc
    t = coeff_tail(c)
    if t isa Native
        s = acc.native_sum + c
        if s.tail isa Native
            acc.native_sum = s
        else
            acc.native_sum = CNUM_ZERO
            add_poly!(acc, s.tail::Poly)
        end
    elseif t isa Poly
        add_poly!(acc, t)
    elseif t isa RatFunc
        acc.rat_sum = acc.rat_sum + c
    else
        acc.raw_sum = acc.raw_sum + c
    end
    return acc
end

function accumulate!(acc::ScalarAccumulator, c::ExactScalar, scale::ExactScalar)
    (iszero(c) || iszero(scale)) && return acc
    return accumulate!(acc, isone(scale) ? c : c * scale)
end

function build(acc::ScalarAccumulator)::ExactScalar
    result = if !isempty(acc.keys)
        if !iszero(acc.native_sum)
            z = native_scalar(acc.native_sum)
            if acc.is_big
                add_csr_term!(acc, EMPTY_CSR_KEY, pack_scalar(BigExactComplex, as_tier(BigExactComplex, z)))
            else
                add_csr_term!(acc, EMPTY_CSR_KEY, pack_scalar(ExactComplex, z))
            end
        end
        if acc.is_big
            csr_finalize_entries!(acc.vars, acc.keys, acc.big_scalars)
        else
            csr_finalize_entries!(acc.vars, acc.keys, acc.small_scalars)
        end
    else
        acc.native_sum
    end
    return (result + acc.rat_sum) + acc.raw_sum
end

function accumulate_sum(
        f::F, a::AbstractArray{ExactScalar}, init::ExactScalar = CNUM_ZERO,
    )::ExactScalar where {F}
    isempty(a) && return init
    acc_scalar = init
    if is_native(acc_scalar)
        seen = 0
        for x in a
            seen += 1
            v = f(x)
            iszero(v) && continue
            if is_native(v)
                s = acc_scalar + v
                if is_native(s)
                    acc_scalar = s
                    continue
                end
                acc = ScalarAccumulator(min(length(a), 64))
                accumulate!(acc, s)
            else
                acc = ScalarAccumulator(min(length(a), 64))
                accumulate!(acc, acc_scalar)
                accumulate!(acc, v)
            end
            for rest in Iterators.drop(a, seen)
                accumulate!(acc, f(rest))
            end
            return build(acc)
        end
        return acc_scalar
    end
    acc = ScalarAccumulator(min(length(a), 64))
    accumulate!(acc, acc_scalar)
    for x in a
        accumulate!(acc, f(x))
    end
    return build(acc)
end

function Base.sum(a::AbstractArray{ExactScalar})
    n = length(a)
    n == 0 && return CNUM_ZERO
    n == 1 && return first(a)
    return accumulate_sum(identity, a)
end
