Base.adjoint(o::Op) = with_algebra(alg -> adjoint_rule(alg, o), algebras(o), o.kind)

adjoint_rule(::FockAlgebra, o::Op) = with_kind(o, o.kind === OP_DESTROY ? OP_CREATE : OP_DESTROY)
adjoint_rule(::TransitionAlgebra, o::Op) = with_levels(o, o.l2, o.l1)
adjoint_rule(::CollectiveAlgebra, o::Op) = with_levels(o, o.l2, o.l1)

"""
    order_key(op::Op) -> Tuple

Total ordering key of an operator that ties two operators exactly when they are `isequal`.

The tuple is `(space_index, kind, name rank, index, l1, l2, g, nlev)`: operators group by
subspace, then by kind, then alphabetically by name, and the packed level and axis fields
keep the remaining operators apart. Unlike `hash`, the key is reproducible across sessions
and Julia versions.
"""
order_key(o::Op) = (o.space_index, Int(o.kind.code), name_rank(o.name_id), index_key(o.index), Int(o.l1), Int(o.l2), Int(o.g), Int(o.nlev))

"""
    canonical_isless(a, b) -> Bool

Whether `a` precedes `b` in the canonical order of operators, operator sums, operator
functions, superoperators or dissipation channels.

The order is total and reproducible: for two objects of the same type, exactly one of
`canonical_isless(a, b)`, `canonical_isless(b, a)` and `isequal(a, b)` holds, in every
session and Julia version. Use it to pick a canonical representative, e.g. of an operator
and its adjoint, or to sort with `sort(v; lt = canonical_isless)`.

It is not a method of `Base.isless` on purpose. `a + b < 2a` would read as a comparison of
operator values, and `sort`, `max` and `<` would silently use an order that has no physical
meaning.

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: canonical_isless

julia> h = FockSpace(:cavity); a = Destroy(h, :a); b = Destroy(h, :b);

julia> canonical_isless(a, b), canonical_isless(b, a)
(true, false)

julia> sort([b, a]; lt = canonical_isless)
2-element Vector{Op{SecondQuantizedAlgebra.BuiltinAlgebras}}:
 a
 b
```

See also [`QAdd`](@ref), [`channels`](@ref).
"""
canonical_isless(a::Op, b::Op) = isless(order_key(a), order_key(b))

const SiteKey = Tuple{Int32, Index, Int32}

site_key(o::Op) = (
    o.space_index, o.index,
    with_algebra(named_sites, algebras(o), o.kind) ? o.name_id : Int32(0),
)

function site_compare(a::Op, b::Op, ne::Vector{NonEqualPair})
    a.space_index == b.space_index || return a.space_index < b.space_index ? Less : Greater
    ka = a.kind; kb = b.kind
    kind_algebra(ka) === kind_algebra(kb) || return ka < kb ? Less : Greater
    named = with_algebra(named_sites, algebras(a), ka)
    if named || ka === kb
        a.name_id == b.name_id || return name_rank(a.name_id) < name_rank(b.name_id) ? Less : Greater
    end
    a.index == b.index && return Equal
    named || return Undetermined
    ne_contains(ne, a.index, b.index) && return a.index < b.index ? Less : Greater
    return Undetermined
end

@inline op_is_odd(o::Op) = with_algebra(alg -> is_odd(alg, o), algebras(o), o.kind)

function term_is_odd(ops::Vector{<:Op})
    odd = false
    for o in ops
        odd ⊻= op_is_odd(o)
    end
    return odd
end

has_odd(ops::Vector{<:Op}) = any(op_is_odd, ops)

@inline site_equal(a::Op, b::Op) =
    a.space_index == b.space_index && kind_algebra(a.kind) === kind_algebra(b.kind) &&
    a.index == b.index &&
    (a.name_id == b.name_id || (a.kind !== b.kind && !with_algebra(named_sites, algebras(a), a.kind)))

can_commute(a::Op, b::Op) = with_algebra(alg -> is_ordered(alg, a, b), algebras(a), a.kind)

commute_pair(a::Op, b::Op) = with_algebra(alg -> commute_rule(alg, a, b), algebras(a), a.kind)

is_ordered(::FockAlgebra, a::Op, b::Op) = !(a.kind === OP_DESTROY && b.kind === OP_CREATE)
is_ordered(::TransitionAlgebra, ::Op, ::Op) = false
is_ordered(::PauliAlgebra, ::Op, ::Op) = false
is_ordered(::SpinAlgebra, a::Op, b::Op) = a.l1 <= b.l1
function is_ordered(::CollectiveAlgebra, a::Op, b::Op)
    a.name_id == b.name_id || return true
    return a.l1 > b.l1 || (a.l1 == b.l1 && a.l2 >= b.l2)
end
is_ordered(::PhaseSpaceAlgebra, a::Op, b::Op) = !(a.kind === OP_MOMENTUM && b.kind === OP_POSITION)

named_sites(::PhaseSpaceAlgebra) = false

commute_rule(::FockAlgebra, a::Op, ::Op) = (1, CNUM_ONE, a, CNUM_ZERO, a, 0)
commute_rule(::PhaseSpaceAlgebra, a::Op, ::Op) = (1, CNUM_NEG_IM, a, CNUM_ZERO, a, 0)
function commute_rule(::SpinAlgebra, a::Op, b::Op)
    contracted, c = axis_product(a, b)
    return (1, c, contracted, CNUM_ZERO, contracted, 1)
end
function commute_rule(::CollectiveAlgebra, a::Op, b::Op)
    c1 = a.l2 == b.l1 ? CNUM_ONE : CNUM_ZERO
    c2 = b.l2 == a.l1 ? CNUM_NEG1 : CNUM_ZERO
    return (1, c1, with_levels(a, a.l1, b.l2), c2, with_levels(a, b.l1, a.l2), 1)
end

const levi_civita = ((0, 1, -1), (-1, 0, 1), (1, -1, 0))

@inline levi_civita_coeff(eps::Int) = eps == 1 ? CNUM_IM : (eps == -1 ? CNUM_NEG_IM : CNUM_ZERO)

@inline axis_product(a::Op, b::Op) =
    (with_levels(a, 6 - a.l1 - b.l1, 0), levi_civita_coeff(levi_civita[a.l1][b.l1]))

@inline same_site(a::Op, b::Op) =
    a.name_id == b.name_id && a.space_index == b.space_index && a.index == b.index

@inline may_reduce(a::Op, b::Op) =
    kind_algebra(a.kind) === kind_algebra(b.kind) && with_algebra(reduces, algebras(a), a.kind)

function reduce_pair(a::Op, b::Op)
    same_site(a, b) || return (NoReduction, a, CNUM_ZERO)
    return with_algebra(alg -> reduce_rule(alg, a, b), algebras(a), a.kind)
end

reduces(::TransitionAlgebra) = true
reduces(::PauliAlgebra) = true

function reduce_rule(::TransitionAlgebra, a::Op, b::Op)
    a.l2 == b.l1 || return (ScalarReduction, a, CNUM_ZERO)
    return (OpReduction, with_levels(a, a.l1, b.l2), CNUM_ONE)
end
function reduce_rule(::PauliAlgebra, a::Op, b::Op)
    a.l1 == b.l1 && return (ScalarReduction, a, CNUM_ONE)
    product, c = axis_product(a, b)
    return (OpReduction, product, c)
end

function ground_state_expand(op::Op)
    op.kind === OP_TRANSITION || return (false, 0, 0, 0)
    (op.l1 == op.g && op.l2 == op.g) || return (false, 0, 0, 0)
    return (true, Int(op.g), Int(op.nlev), Int(op.space_index))
end
