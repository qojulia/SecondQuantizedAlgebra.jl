"""
    commutator(a, b)

Commutator of `a` and `b`.

Returns ``[a, b] = ab - ba`` in canonical form. If either argument is a formal
operator function, the result stays formal until lowered with [`taylor`](@ref).

# Examples

```jldoctest
julia> h = FockSpace(:f);

julia> @qnumbers a::Destroy(h);

julia> commutator(a, a')
1

julia> commutator(a' * a, a)
-a
```

See also [`anticommutator`](@ref), [`normal_order`](@ref), [`taylor`](@ref).
"""
function commutator end

commutator(::Number, ::Number) = zero_qadd()
commutator(::Number, q::QField) = zero_qadd(algebras(q))
commutator(q::QField, ::Number) = zero_qadd(algebras(q))

function commutator(a::Op{A}, b::Op{A}) where {A}
    isequal(a, b) && return zero_qadd(A)
    op_is_odd(a) & op_is_odd(b) && return a * b - b * a
    site_compare(a, b, EMPTY_NE) === Equal || return zero_qadd(A)
    fwd = eval_pair_rule(a, b)
    rev = eval_pair_rule(b, a)
    if fwd.action === PAIR_SWAP && rev.action === PAIR_KEEP && fwd.sign == 1
        rule, flip = fwd, false
    elseif rev.action === PAIR_SWAP && fwd.action === PAIR_KEEP && rev.sign == 1
        rule, flip = rev, true
    else
        return a * b - b * a
    end
    c1 = flip ? -rule.c1 : rule.c1
    c2 = flip ? -rule.c2 : rule.c2
    d = QTermDict{A}()
    iszero(c1) || addto!(d, rule.r1_is_op ? Op{A}[retag_rule_op(A, a, rule.r1)] : no_ops(A), c1)
    iszero(c2) || addto!(d, rule.r2_is_op ? Op{A}[retag_rule_op(A, a, rule.r2)] : no_ops(A), c2)
    return QAdd(d, EMPTY_INDICES)
end

function commutator(a::QAdd{A}, b::Op{A}) where {A}
    term = QTerm(Op{A}[b], EMPTY_NE)
    return commute_terms(a, [(term, CNUM_ONE, acts_on(term), op_is_odd(b))], EMPTY_INDICES) do _, _
        b
    end
end
commutator(a::Op{A}, b::QAdd{A}) where {A} = -commutator(b, a)

function commutator(a::QAdd{A}, b::QAdd{A}) where {A}
    isequal(a, b) && return zero_qadd(A)
    bside = [(tb, cb, acts_on(tb), term_is_odd(tb.ops)) for (tb, cb) in b.arguments]
    return commute_terms(a, bside, b.indices) do tb, cb
        QAdd(QTermDict{A}(copy_key(tb) => cb), b.indices)
    end
end

commutator(a::Union{Op, QAdd}, b::Union{Op, QAdd}) = with_joint(commutator, a, b)

function commute_terms(
        bfactor::F, a::QAdd{A}, bside::Vector{Tuple{QTerm{A}, CNum, Vector{Int}, Bool}},
        b_indices::Vector{Index},
    ) where {F, A}
    indexed = !(isempty(a.indices) && isempty(b_indices))
    d = QTermDict{A}()
    indices = EMPTY_INDICES
    for (ta, ca) in a.arguments
        aon_a = acts_on(ta)
        odd_a = term_is_odd(ta.ops)
        qa = indexed ? QAdd(QTermDict{A}(copy_key(ta) => ca), a.indices) : zero_qadd(A)
        for (tb, cb, aon_b, odd_b) in bside
            isdisjoint(aon_a, aon_b) && !(odd_a && odd_b) && continue
            if indexed
                qb = bfactor(tb, cb)
                indices = merge_unique(indices, merge_into!(d, qa * qb - qb * qa))
            else
                emit_product!(d, ta.ops, ca, ta.ne, tb.ops, cb, tb.ne, EMPTY_INDICES, false)
                emit_product!(d, tb.ops, -cb, tb.ne, ta.ops, ca, ta.ne, EMPTY_INDICES, false)
            end
        end
    end
    return QAdd(d, drop_unused_indices(d, indices))
end

"""
    anticommutator(a, b)

Anticommutator of `a` and `b`.

Returns ``\\{a, b\\} = ab + ba`` in canonical form.

# Examples

```jldoctest
julia> h = FockSpace(:f);

julia> @qnumbers a::Destroy(h);

julia> anticommutator(a, a')
1 + 2 * a' * a
```

See also [`commutator`](@ref).
"""
anticommutator(a, b) = a * b + b * a
