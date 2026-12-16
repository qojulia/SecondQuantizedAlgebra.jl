"""
    SuperTerm

One term of a [`SuperOperator`](@ref), without its coefficient.

A term is a sandwich `ρ ↦ A * ρ * B`. Iterating a `SuperOperator` gives
`SuperTerm => coefficient` pairs. The two sides share their index inequalities, and are
read with [`left_operator`](@ref) and [`right_operator`](@ref).

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: sprepost

julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> first(sprepost(2a, a'))
a ⋅ (·) ⋅ a' => 2
```

See also [`left_operator`](@ref), [`coefficient`](@ref).
"""
struct SuperTerm{A}
    left::Vector{Op{A}}
    right::Vector{Op{A}}
    ne::Vector{NonEqualPair}
    hash::UInt
    SuperTerm(left::Vector{Op{A}}, right::Vector{Op{A}}, ne::Vector{NonEqualPair}) where {A} =
        new{A}(left, right, ne, superterm_hash(left, right, ne))
    SuperTerm(left::Vector{Op{A}}, right::Vector{Op{A}}, ne::Vector{NonEqualPair}, h::UInt) where {A} =
        new{A}(left, right, ne, h)
end

algebras(::SuperTerm{A}) where {A} = A

@inline superterm_hash(left::Vector{<:Op}, right::Vector{<:Op}, ne::Vector{NonEqualPair}) =
    hash(:SuperTerm, hash(left, hash(right, hash(ne, zero(UInt)))))

Base.isequal(a::SuperTerm, b::SuperTerm) = a.hash == b.hash && isequal(a.left, b.left) &&
    isequal(a.right, b.right) && isequal(a.ne, b.ne)
Base.:(==)(a::SuperTerm, b::SuperTerm) = isequal(a, b)
Base.hash(t::SuperTerm, h::UInt) = hash(t.hash, h)

const SuperTermDict{A} = Dict{SuperTerm{A}, CNum}

copy_key(t::SuperTerm) = SuperTerm(copy(t.left), copy(t.right), copy_ne(t.ne), t.hash)

"""
    superterm(left, right, ne = Tuple{Index, Index}[])

The key of one term of a `SuperOperator`, built from two operator products.

The term is the sandwich `ρ ↦ left * ρ * right`. `left` and `right` are vectors of operators, and `ne` lists pairs of indices that are
distinct. The sides are used as given, so `get(S, superterm(left, right), 0)` finds a
coefficient only for sides in canonical order, such as those of an iterated term.

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: sprepost, superterm

julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> get(sprepost(2a, a'), superterm([a], [a']), 0)
2
```

See also [`SuperTerm`](@ref).
"""
superterm(left::AbstractVector{Op{A}}, right::AbstractVector{Op{A}}, ne::Vector{NonEqualPair} = EMPTY_NE) where {A} =
    SuperTerm(Op{A}[o for o in left], Op{A}[o for o in right], canonical_ne(ne))
function superterm(left::AbstractVector{<:QSym}, right::AbstractVector{<:QSym}, ne::Vector{NonEqualPair} = EMPTY_NE)
    A = merge_algebras(algebra_union(algebras, left), algebra_union(algebras, right))
    check_algebras(A)
    return SuperTerm(Op{A}[retag(A, o) for o in left], Op{A}[retag(A, o) for o in right], canonical_ne(ne))
end

function depends_on_term(c::CNum, t::SuperTerm, idx::Index)
    for op in t.right
        op.index == idx && return true
    end
    return depends_on_index_term(c, t.left, idx)
end

mentions_in_scope(c::CNum, t::SuperTerm, idx::Index) = depends_on_term(c, t, idx) || ne_mentions(t.ne, idx)

with_ne(t::SuperTerm, ne::Vector{NonEqualPair}) = SuperTerm(copy(t.left), copy(t.right), ne)

bound_indices(t::SuperTerm, c::CNum, indices::Vector{Index}) =
    Index[idx for idx in indices if mentions_in_scope(c, t, idx)]

function drop_unused_indices(d::SuperTermDict, indices::Vector{Index})
    isempty(indices) && return indices
    used = Index[]
    for idx in indices
        for (term, c) in d
            if mentions_in_scope(c, term, idx)
                push!(used, idx)
                break
            end
        end
    end
    length(used) == length(indices) && return indices
    return used
end

"""
    canonical_sandwich!(out, left, right, c, ne)

Canonicalize each side under the shared constraints and add the outer product of the two
canonical sides into `out`. Both sides are copied.
"""
function canonical_sandwich!(
        out::SuperTermDict{A}, left::Vector{Op{A}}, right::Vector{Op{A}}, c::CNum,
        ne::Vector{NonEqualPair},
    ) where {A}
    iszero(c) && return out
    cne = canonical_ne(ne)
    lt = QTermDict{A}()
    canonicalize!(lt, copy(left), CNUM_ONE, cne)
    rt = QTermDict{A}()
    canonicalize!(rt, copy(right), CNUM_ONE, cne)
    for (a, ca) in lt, (b, cb) in rt
        addto_key!(out, SuperTerm(a.ops, b.ops, cne), c * (ca * cb))
    end
    return out
end

"""
    settle_scope!(out, temp::SuperTermDict, scope)

The two-sided analogue of the `QAdd` method: every scope index that a canonical sandwich of
`temp` no longer mentions through either side or its coefficient is eliminated with its
constrained count, or kept with its constraints when the count is unknown.
"""
function settle_scope!(out::SuperTermDict{A}, temp::SuperTermDict{A}, scope::Vector{Index}) where {A}
    for (term, cv) in temp
        mentions(c, idx) = depends_on_term(c, term, idx)
        coef, ne = eliminate_binders(mentions, cv, term.ne, scope)
        key = ne === term.ne ? term : SuperTerm(term.left, term.right, ne)
        addto_key!(out, key, coef)
    end
    return out
end

function settle_sandwich!(
        out::SuperTermDict{A}, left::Vector{Op{A}}, right::Vector{Op{A}}, c::CNum,
        ne::Vector{NonEqualPair}, scope::Vector{Index},
    ) where {A}
    isempty(scope) && return canonical_sandwich!(out, left, right, c, ne)
    temp = SuperTermDict{A}()
    canonical_sandwich!(temp, left, right, c, ne)
    return settle_scope!(out, temp, scope)
end

"""
    emit_sandwich!(out, left, right, c, ne, scope)

Emit one joint sandwich bound by `scope` (rules I5 and I6): partition the bound indices by
their coincidences with the indices of either side ([`partition_binders!`](@ref)), with the
diagonal substitution applied to the unsorted sides, then canonicalize both sides and count
every binder the result no longer mentions.
"""
function emit_sandwich!(
        out::SuperTermDict{A}, left::Vector{Op{A}}, right::Vector{Op{A}}, c::CNum,
        ne::Vector{NonEqualPair}, scope::Vector{Index},
    ) where {A}
    isempty(scope) && return canonical_sandwich!(out, left, right, c, ne)
    partition_binders!((left, right), c, ne, scope, scope) do (l, r), pc, pne, pscope, _
        settle_sandwich!(out, l, r, pc, pne, pscope)
    end
    return out
end

"""
    emit_applied!(out::QTermDict, ops, c, ne, scope)

The one-sided version of [`emit_sandwich!`](@ref), used when a map is applied to an operator.
"""
function emit_applied!(
        out::QTermDict{A}, ops::Vector{Op{A}}, c::CNum, ne::Vector{NonEqualPair},
        scope::Vector{Index},
    ) where {A}
    isempty(scope) && return canonicalize!(out, ops, c, ne)
    partition_binders!((ops,), c, ne, scope, scope) do (part,), pc, pne, pscope, _
        temp = QTermDict{A}()
        canonicalize!(temp, copy(part), pc, pne)
        settle_scope!(out, temp, pscope)
    end
    return out
end

reversed_adjoint(ops::Vector{Op{A}}) where {A} = Op{A}[adjoint(o) for o in Iterators.reverse(ops)]
