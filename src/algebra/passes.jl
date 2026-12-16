"""
    partial_sort!(ops::Vector{<:Op}, ne::Vector{NonEqualPair}) -> Bool

In-place stable partial-sort using `site_compare`. Distinct-site adjacents are
placed in canonical order; `Equal` and `Undetermined` pairs are left in
physical order so the sibling passes can interpret them. Returns whether the
reordering flipped the sign, an odd number of swaps of two odd operators.
"""
function partial_sort!(ops::Vector{<:Op}, ne::Vector{NonEqualPair})
    flip = false
    n = length(ops)
    n < 2 && return flip
    for i in 2:n
        j = i
        while j > 1
            a, b = ops[j - 1], ops[j]
            site_compare(a, b, ne) === Greater || break
            flip ⊻= op_is_odd(a) & op_is_odd(b)
            ops[j - 1], ops[j] = b, a
            j -= 1
        end
    end
    return flip
end

"""
    canonicalize_to_dict!(out::QTermDict, ops::Vector{<:Op}, c::CNum, ne::Vector{NonEqualPair})

Terminal sink for the pipeline. Constructs `QTerm(ops, ne)`, looks up in `out`,
sums `c`, drops zero-coefficient entries. Takes ownership of `ops`; the caller
must not mutate after this call. Pre-condition: `ops` is in canonical form.
"""
@inline function canonicalize_to_dict!(
        out::QTermDict, ops::Vector{<:Op}, c::CNum, ne::Vector{NonEqualPair},
    )
    iszero(c) && return out
    return addto_key!(out, QTerm(ops, canonical_ne(ne)), c)
end

"""
    reduce_ops!(ops::Vector{Op{A}}, c::CNum) -> CNum

Fold adjacent same-site pairs that contract (`PAIR_CONTRACT`) in place without forking.
Returns the updated scalar coefficient (`CNUM_ZERO` if the product annihilates).

Pre: `ops` is in canonical partial-sort order.
"""
function reduce_ops!(ops::Vector{Op{A}}, c::CNum) where {A}
    length(ops) < 2 && return c
    i = 1
    while i < length(ops)
        while i < length(ops) && !may_contract_pair(ops[i], ops[i + 1])
            i += 1
        end
        i < length(ops) || break
        a, b = ops[i], ops[i + 1]
        hit, is_op, r1, factor = eval_contract_rule(a, b)
        if hit
            iszero(factor) && return CNUM_ZERO
            c = c * factor
            splice_residual!(ops, i, a, r1, is_op)
            i = max(i - 1, 1)
        else
            i += 1
        end
    end
    return c
end

@noinline pair_rule_step(a::Op, b::Op) = eval_pair_rule(a, b)

"""
    rewrite_ops_at(sink, ops, c, start)

Rewrite adjacent same-site pairs via `product_rule` until a fixed point is reached, then pass
each resulting `(ops, c)` branch to `sink`.

Handles both contractions (`PAIR_CONTRACT`) and swaps (`PAIR_SWAP`) inline, so a swap that
creates an annihilating or contracting pair prunes immediately without dead-branch forking.
Pure swaps with zero residuals mutate `ops` in place with no copy.
"""
function rewrite_ops_at(sink::F, ops::Vector{Op{A}}, c::CNum, start::Int) where {F, A}
    i = start
    while true
        while i < length(ops) && is_keep_pair(ops[i], ops[i + 1])
            i += 1
        end
        i < length(ops) || break
        a, b = ops[i], ops[i + 1]
        rule = pair_rule_step(a, b)
        if rule.action === PAIR_CONTRACT
            iszero(rule.c1) && return
            c = c * rule.c1
            splice_residual!(ops, i, a, rule.r1, rule.r1_is_op)
            i = max(i - 1, 1)
        else
            c1_zero = iszero(rule.c1)
            c2_zero = iszero(rule.c2)
            if c1_zero && c2_zero
                ops[i], ops[i + 1] = b, a
                rule.sign < 0 && (c = -c)
                i = max(i - 1, 1)
            else
                swapped = copy(ops)
                swapped[i], swapped[i + 1] = b, a
                rewrite_ops_at(sink, swapped, rule.sign < 0 ? -c : c, max(i - 1, 1))
                if c1_zero
                    splice_residual!(ops, i, a, rule.r2, rule.r2_is_op)
                    c = c * rule.c2
                else
                    c2_zero || rewrite_ops_at(
                        sink, splice_residual!(copy(ops), i, a, rule.r2, rule.r2_is_op),
                        c * rule.c2, max(i - 1, 1),
                    )
                    splice_residual!(ops, i, a, rule.r1, rule.r1_is_op)
                    c = c * rule.c1
                end
                i = max(i - 1, 1)
            end
        end
    end
    sink(ops, c)
    return
end

@inline function splice_residual!(ops::Vector{Op{A}}, i::Int, a::Op{A}, r::RawOp, is_op::Bool) where {A}
    if is_op
        ops[i] = retag_rule_op(A, a, r)
        return deleteat!(ops, i + 1)
    end
    return deleteat!(ops, i:(i + 1))
end

"""
    expand_gs_ops(sink, ops, c)

Apply `σᵍᵍ → 1 - Σ_{k≠g} σᵏᵏ` to every `σᵍᵍ` in `ops`. May fork by `n_levels`
per `σᵍᵍ`; recurses to handle multiple `σᵍᵍ` atoms in one term. Each branch
receives its own `copy(ops)`; the original is not mutated.
"""
function find_gs_idx(ops::Vector{<:Op})
    for k in eachindex(ops)
        is_gs, _, _, _ = ground_state_expand(ops[k])
        is_gs && return k
    end
    return 0
end

function expand_gs_ops(sink::F, ops::Vector{Op{A}}, c::CNum) where {F, A}
    idx = find_gs_idx(ops)
    idx == 0 && (sink(ops, c); return)

    op = ops[idx]
    _, g, n_levels, site = ground_state_expand(op)
    id_ops = Op{A}[]
    sizehint!(id_ops, length(ops) - 1)
    for k in eachindex(ops)
        k == idx || push!(id_ops, ops[k])
    end
    expand_gs_ops(sink, id_ops, c)
    neg_c = -c
    for k in 1:n_levels
        k == g && continue
        new_ops = copy(ops)
        new_ops[idx] = Op{A}(OP_TRANSITION, op.name_id, site, op.index, k, k, g, n_levels)
        expand_gs_ops(sink, new_ops, neg_c)
    end
    return
end
