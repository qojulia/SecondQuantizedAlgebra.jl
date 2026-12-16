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
order_key(o::Op) = (o.space_index, o.kind.code, name_rank(o.name_id), index_key(o.index), Int(o.l1), Int(o.l2), Int(o.g), Int(o.nlev))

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

const SiteKey = Tuple{Int32, UInt32, Index, Int32}

site_key(o::Op) = (
    o.space_index, kind_algebra(o.kind), o.index,
    with_algebra(named_sites, algebras(o), o.kind) ? o.name_id : Int32(0),
)

@inline distinct_slots(a::Index, b::Index) = !iszero(a.slot) & !iszero(b.slot) & (a.slot != b.slot)

function site_compare(a::Op, b::Op, ne::Vector{NonEqualPair})
    a.space_index == b.space_index || return a.space_index < b.space_index ? Less : Greater
    ka = a.kind; kb = b.kind
    kind_algebra(ka) === kind_algebra(kb) || return ka < kb ? Less : Greater
    if with_algebra(named_sites, algebras(a), ka)
        a.name_id == b.name_id || return name_rank(a.name_id) < name_rank(b.name_id) ? Less : Greater
    end
    a.index == b.index && return Equal
    if distinct_slots(a.index, b.index) || ne_contains(ne, a.index, b.index)
        return a.index < b.index ? Less : Greater
    end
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

@enum PairAction::UInt8 PAIR_KEEP PAIR_CONTRACT PAIR_SWAP

const RawOp = Op{BuiltinAlgebras}
const DUMMY_RAW_OP = RawOp(
    OpKind(UInt32(0)), Int32(0), Int32(0), NO_INDEX, Int32(0), Int32(0), Int32(0), Int32(0),
)

@inline raw_op(o::Op) = retag(BuiltinAlgebras, o)

@inline function retag_rule_op(::Type{A}, a::Op{A}, r::RawOp) where {A}
    (kind_algebra(r.kind) === kind_algebra(a.kind) || owns(A, r.kind)) || foreign_kind_error(A, r.kind)
    return retag(A, r)
end

"""
    ProductRule

Return value of [`product_rule`](@ref), describing how an adjacent same-site pair `a * b`
rewrites. Constructed with [`keep`](@ref), [`contract`](@ref), [`commute`](@ref), or
[`anticommute`](@ref).

See also [`product_rule`](@ref), [`OpAlgebra`](@ref).
"""
struct ProductRule
    action::PairAction
    sign::Int8
    r1_is_op::Bool
    r2_is_op::Bool
    c1::CNum
    r1::RawOp
    c2::CNum
    r2::RawOp
end

@inline swap_rule(sign::Int8) = ProductRule(
    PAIR_SWAP, sign, false, false, CNUM_ZERO, DUMMY_RAW_OP, CNUM_ZERO, DUMMY_RAW_OP,
)
@inline swap_rule(sign::Int8, c::Coefficient) = ProductRule(
    PAIR_SWAP, sign, false, false, to_cnum(c), DUMMY_RAW_OP, CNUM_ZERO, DUMMY_RAW_OP,
)
@inline swap_rule(sign::Int8, op::Op, c::Coefficient) = ProductRule(
    PAIR_SWAP, sign, true, false, to_cnum(c), raw_op(op), CNUM_ZERO, DUMMY_RAW_OP,
)
@inline swap_rule(sign::Int8, op1::Op, c1::Coefficient, op2::Op, c2::Coefficient) = ProductRule(
    PAIR_SWAP, sign, true, true, to_cnum(c1), raw_op(op1), to_cnum(c2), raw_op(op2),
)

"""
    keep() -> ProductRule

Leave the adjacent pair `a * b` in place. Default return value of [`product_rule`](@ref).
"""
@inline keep() = ProductRule(
    PAIR_KEEP, Int8(1), false, false, CNUM_ZERO, DUMMY_RAW_OP, CNUM_ZERO, DUMMY_RAW_OP,
)

"""
    contract(c) -> ProductRule
    contract(op::Op, c = 1) -> ProductRule

Contract the adjacent same-site pair `a * b` to the scalar `c` or to `c * op`.
"""
@inline contract(c::Coefficient) = ProductRule(
    PAIR_CONTRACT, Int8(1), false, false, to_cnum(c), DUMMY_RAW_OP, CNUM_ZERO, DUMMY_RAW_OP,
)
@inline contract(op::Op, c::Coefficient = CNUM_ONE) = ProductRule(
    PAIR_CONTRACT, Int8(1), true, false, to_cnum(c), raw_op(op), CNUM_ZERO, DUMMY_RAW_OP,
)

"""
    commute() -> ProductRule
    commute(c) -> ProductRule
    commute(op::Op, c = 1) -> ProductRule
    commute(op1::Op, c1, op2::Op, c2) -> ProductRule

Rewrite `a * b` as `b * a`, `b * a + c`, `b * a + c * op`, or `b * a + c1 * op1 + c2 * op2`.
"""
@inline commute() = swap_rule(Int8(1))
@inline commute(c::Coefficient) = swap_rule(Int8(1), c)
@inline commute(op::Op, c::Coefficient = CNUM_ONE) = swap_rule(Int8(1), op, c)
@inline commute(op1::Op, c1::Coefficient, op2::Op, c2::Coefficient) = swap_rule(Int8(1), op1, c1, op2, c2)

"""
    anticommute() -> ProductRule
    anticommute(c) -> ProductRule
    anticommute(op::Op, c = 1) -> ProductRule
    anticommute(op1::Op, c1, op2::Op, c2) -> ProductRule

Rewrite `a * b` as `-b * a`, `-b * a + c`, `-b * a + c * op`, or `-b * a + c1 * op1 + c2 * op2`.
"""
@inline anticommute() = swap_rule(Int8(-1))
@inline anticommute(c::Coefficient) = swap_rule(Int8(-1), c)
@inline anticommute(op::Op, c::Coefficient = CNUM_ONE) = swap_rule(Int8(-1), op, c)
@inline anticommute(op1::Op, c1::Coefficient, op2::Op, c2::Coefficient) = swap_rule(Int8(-1), op1, c1, op2, c2)

product_rule(::OpAlgebra, ::Op, ::Op) = keep()

can_contract(::OpAlgebra) = true
can_contract(::FockAlgebra) = false
can_contract(::SpinAlgebra) = false
can_contract(::PhaseSpaceAlgebra) = false
can_contract(::CollectiveAlgebra) = false

@inline same_name(alg::OpAlgebra, a::Op, b::Op) =
    !named_sites(alg) || a.name_id == b.name_id

@inline same_algebra_site(a::Op, b::Op) =
    kind_algebra(a.kind) === kind_algebra(b.kind) &&
    a.space_index == b.space_index && a.index == b.index

@inline function is_keep_pair(a::Op, b::Op)
    same_algebra_site(a, b) || return true
    return with_algebra(algebras(a), a.kind) do alg
        same_name(alg, a, b) ? product_rule(alg, a, b).action === PAIR_KEEP : true
    end
end

@inline function may_contract_pair(a::Op, b::Op)
    same_algebra_site(a, b) || return false
    return with_algebra(algebras(a), a.kind) do alg
        can_contract(alg) && same_name(alg, a, b)
    end
end

@inline function eval_contract_rule(a::Op, b::Op)
    return with_algebra(algebras(a), a.kind) do alg
        if can_contract(alg)
            rule = product_rule(alg, a, b)
            rule.action === PAIR_CONTRACT && return (true, rule.r1_is_op, rule.r1, rule.c1)
        end
        return (false, false, DUMMY_RAW_OP, CNUM_ZERO)
    end
end

@inline function eval_pair_rule(a::Op, b::Op)
    same_algebra_site(a, b) || return keep()
    return with_algebra(algebras(a), a.kind) do alg
        same_name(alg, a, b) ? product_rule(alg, a, b) : keep()
    end
end

named_sites(::PhaseSpaceAlgebra) = false

const levi_civita = ((0, 1, -1), (-1, 0, 1), (1, -1, 0))

@inline levi_civita_coeff(eps::Int) = eps == 1 ? CNUM_IM : (eps == -1 ? CNUM_NEG_IM : CNUM_ZERO)

@inline axis_product(a::Op, b::Op) =
    (with_levels(a, Int32(6) - a.l1 - b.l1, Int32(0)), levi_civita_coeff(levi_civita[a.l1][b.l1]))

product_rule(::FockAlgebra, a::Op, b::Op) =
    (a.kind === OP_DESTROY && b.kind === OP_CREATE) ? commute(CNUM_ONE) : keep()

function product_rule(::PhaseSpaceAlgebra, a::Op, b::Op)
    a.kind === OP_MOMENTUM && b.kind === OP_POSITION && return commute(CNUM_NEG_IM)
    a.kind === b.kind && name_rank(a.name_id) > name_rank(b.name_id) && return commute()
    return keep()
end

product_rule(::TransitionAlgebra, a::Op, b::Op) =
    a.l2 == b.l1 ? contract(with_levels(a, a.l1, b.l2), CNUM_ONE) : contract(CNUM_ZERO)

function product_rule(::PauliAlgebra, a::Op, b::Op)
    a.l1 == b.l1 && return contract(CNUM_ONE)
    product, c = axis_product(a, b)
    return contract(product, c)
end

function product_rule(::SpinAlgebra, a::Op, b::Op)
    a.l1 <= b.l1 && return keep()
    contracted, c = axis_product(a, b)
    return commute(contracted, c)
end

function product_rule(::CollectiveAlgebra, a::Op, b::Op)
    (a.l1 > b.l1 || (a.l1 == b.l1 && a.l2 >= b.l2)) && return keep()
    c1 = a.l2 == b.l1 ? CNUM_ONE : CNUM_ZERO
    c2 = b.l2 == a.l1 ? CNUM_NEG1 : CNUM_ZERO
    return commute(with_levels(a, a.l1, b.l2), c1, with_levels(a, b.l1, a.l2), c2)
end

function ground_state_expand(op::Op)
    op.kind === OP_TRANSITION || return (false, 0, 0, 0)
    (op.l1 == op.g && op.l2 == op.g) || return (false, 0, 0, 0)
    return (true, Int(op.g), Int(op.nlev), Int(op.space_index))
end
