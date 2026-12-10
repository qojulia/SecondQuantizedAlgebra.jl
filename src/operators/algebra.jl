"""
    OpAlgebra

Supertype of an operator algebra: a set of operator kinds that act on one site, with the rules
for reordering, multiplying and adjoining them.

An algebra is a singleton type with a one-byte [`algebra_id`](@ref); its kinds are the
[`OpKind`](@ref)s with that id in their high byte. Its rules are methods of
[`adjoint_rule`](@ref), [`is_ordered`](@ref), [`commute_rule`](@ref), [`reduce_rule`](@ref),
[`reduces`](@ref), [`is_odd`](@ref), [`named_sites`](@ref), [`show_rule`](@ref) and
[`latex_rule`](@ref); each has a default, so an algebra defines only the rules that differ.
Two operators interact through these rules only when they belong to the same algebra and
provably act on the same site. Operators on different sites commute, or anticommute when
both are odd.

The algebras of the bosonic, transition, Pauli, spin, phase-space and collective transition
operators are built in, together [`BuiltinAlgebras`](@ref).

See also [`OpKind`](@ref), [`algebra_id`](@ref).
"""
abstract type OpAlgebra end

"""
    algebra_id(alg::OpAlgebra) -> UInt8

Identifier of the algebra `alg`, the high byte of each of its [`OpKind`](@ref)s. Every
algebra must define it. The ids `0x00` to `0x0f` are reserved for the built-in algebras, and
the algebras that meet in one expression must have distinct ids. Ids are not checked: two
algebras with the same id silently follow each other's rules.

See also [`OpAlgebra`](@ref), [`OpKind`](@ref).
"""
function algebra_id end

"""
    adjoint_rule(alg::OpAlgebra, o::Op) -> Op

Adjoint of the operator `o` of the algebra `alg`. Defaults to `o`, a Hermitian operator.

See also [`with_kind`](@ref), [`OpAlgebra`](@ref).
"""
adjoint_rule(::OpAlgebra, o::Op) = o

"""
    is_ordered(alg::OpAlgebra, a::Op, b::Op) -> Bool

Whether the product `a * b` of two operators of the algebra `alg` on the same site is in
canonical order. When it is not, [`commute_rule`](@ref) gives the reordered form. Defaults
to `true`.

See also [`commute_rule`](@ref), [`OpAlgebra`](@ref).
"""
is_ordered(::OpAlgebra, ::Op, ::Op) = true

"""
    commute_rule(alg::OpAlgebra, a::Op, b::Op) -> (s, c1, r1, c2, r2, n)

Reordering of a product `a * b` of two operators of the algebra `alg` on the same site that
[`is_ordered`](@ref) rejects, as ``ab = s\\,ba + c_1 r_1 + c_2 r_2``. The sign `s` is `1` for
a commutator and `-1` for an anticommutator; `c1` and `c2` are [`Coeff`](@ref)s, and the
residuals `r1` and `r2` are operators when `n == 1` and the identity when `n == 0`.

See also [`is_ordered`](@ref), [`is_odd`](@ref).
"""
commute_rule(::OpAlgebra, a::Op, ::Op) = (1, CNUM_ZERO, a, CNUM_ZERO, a, 0)

"""
    reduce_rule(alg::OpAlgebra, a::Op, b::Op) -> (kind::ReduceKind, op::Op, factor)

Product `a * b` of two operators of the algebra `alg` on the same site as a single operator
`op * factor` (`OpReduction`) or a scalar `factor` (`ScalarReduction`), with `factor` a
[`Coeff`](@ref). Algebras whose products do not contract return `NoReduction`, the default.

See also [`reduces`](@ref), [`ReduceKind`](@ref).
"""
reduce_rule(::OpAlgebra, a::Op, ::Op) = (NoReduction, a, CNUM_ZERO)

"""
    reduces(alg::OpAlgebra) -> Bool

Whether products in the algebra `alg` contract, so that [`reduce_rule`](@ref) is consulted.
Defaults to `false`; an algebra that defines `reduce_rule` sets it to `true`.

See also [`reduce_rule`](@ref).
"""
reduces(::OpAlgebra) = false

"""
    is_odd(alg::OpAlgebra, o::Op) -> Bool

Whether `o` is odd under the grading of the algebra `alg`. Two odd operators on different sites
anticommute; fermionic operators are odd. Defaults to `false`.

See also [`commute_rule`](@ref).
"""
is_odd(::OpAlgebra, ::Op) = false

"""
    named_sites(alg::OpAlgebra) -> Bool

Whether the name of an operator of the algebra `alg` is part of its site. Defaults to `true`.
Quadratures are `false`: `x` and `p` of one subsystem act on the same site whatever their
names.

See also [`OpAlgebra`](@ref).
"""
named_sites(::OpAlgebra) = true

"""
    show_rule(alg::OpAlgebra, io::IO, o::Op)

Print the decoration of `o` after its name and index, such as `'` for a creation operator.
Defaults to nothing.

See also [`latex_rule`](@ref).
"""
show_rule(::OpAlgebra, ::IO, ::Op) = nothing

"""
    latex_rule(alg::OpAlgebra, o::Op, name::String, suffix::String) -> String

LaTeX of `o`, given its rendered `name` and index `suffix`. Defaults to a hat over the name.

See also [`show_rule`](@ref).
"""
latex_rule(::OpAlgebra, ::Op, name::String, suffix::String) = "\\hat{$(name)}$(suffix)"

algebra_members(::Type{T}) where {T} = T

@inline function owns(::Type{U}, k::OpKind) where {U}
    U isa Union && return owns(U.a, k) || owns(U.b, k)
    M = algebra_members(U)
    M === U || return owns(M, k)
    return kind_algebra(k) === algebra_id(U())
end

@inline function with_algebra(f::F, ::Type{U}, k::OpKind) where {F, U}
    if U isa Union
        owns(U.a, k) && return with_algebra(f, U.a, k)
        return with_algebra(f, U.b, k)
    end
    M = algebra_members(U)
    M === U || return with_algebra(f, M, k)
    return @inline f(U())
end

struct FockAlgebra <: OpAlgebra end
struct TransitionAlgebra <: OpAlgebra end
struct PauliAlgebra <: OpAlgebra end
struct SpinAlgebra <: OpAlgebra end
struct PhaseSpaceAlgebra <: OpAlgebra end
struct CollectiveAlgebra <: OpAlgebra end

algebra_id(::FockAlgebra) = 0x00
algebra_id(::TransitionAlgebra) = 0x01
algebra_id(::PauliAlgebra) = 0x02
algebra_id(::SpinAlgebra) = 0x03
algebra_id(::PhaseSpaceAlgebra) = 0x04
algebra_id(::CollectiveAlgebra) = 0x05

"""
    BuiltinAlgebras

The built-in [`OpAlgebra`](@ref)s as one type, the parameter of every built-in operator.
Every expression can hold their operators, so the parameter of an expression with an added
algebra `X` is `Union{BuiltinAlgebras, X}`.

See also [`OpAlgebra`](@ref), [`algebras`](@ref).
"""
struct BuiltinAlgebras end

algebra_members(::Type{BuiltinAlgebras}) = Union{
    FockAlgebra, TransitionAlgebra, PauliAlgebra, SpinAlgebra, PhaseSpaceAlgebra,
    CollectiveAlgebra,
}

Op(kind::OpKind, args...) = Op{BuiltinAlgebras}(kind, args...)

"""
    Op{A}(kind::OpKind, name::Symbol, subsystem::Int)

Operator of the kind `kind` named `name` on factor `subsystem`, for an algebra added by a
package. Throws an `ArgumentError` when no algebra in `A` owns `kind`.

See also [`space_algebras`](@ref), [`with_kind`](@ref).
"""
function Op{A}(kind::OpKind, name::Symbol, subsystem::Int) where {A}
    owns(A, kind) || foreign_kind_error(A, kind)
    return Op{A}(kind, name_id(name), Int32(subsystem), NO_INDEX, Int32(0), Int32(0), Int32(0), Int32(0))
end

@noinline foreign_kind_error(::Type{A}, kind::OpKind) where {A} =
    throw(ArgumentError("no algebra in $A owns the kind $kind"))

"""
    algebras(x) -> Type

Union of the [`OpAlgebra`](@ref)s an operator or expression `x` can hold, the parameter `A`
of `Op{A}`, `QAdd{A}` and the other expression types. Expressions with different unions
combine under the union of both.

See also [`space_algebras`](@ref), [`BuiltinAlgebras`](@ref).
"""
algebras(::Op{A}) where {A} = A
algebras(::Type{Op{A}}) where {A} = A

"""
    space_algebras(::Type{H}) -> Type

Union of the [`OpAlgebra`](@ref)s of the operators that act on a Hilbert space of type `H`,
always including [`BuiltinAlgebras`](@ref). A package that adds a Hilbert space for a new
algebra extends it.

See also [`algebras`](@ref).
"""
space_algebras(::Type{<:HilbertSpace}) = BuiltinAlgebras
space_algebras(::Type{ProductSpace{T}}) where {T} = product_algebras(T)

@inline product_algebras(::Type{Tuple{}}) = BuiltinAlgebras
@inline product_algebras(::Type{T}) where {T <: Tuple} =
    Union{space_algebras(Base.tuple_type_head(T)), product_algebras(Base.tuple_type_tail(T))}

retag(::Type{A}, o::Op{A}) where {A} = o

@noinline narrowing_error(::Type{A}, o::Op) where {A} =
    throw(ArgumentError("the operator $o of the algebras $(algebras(o)) does not fit the algebras $A"))

function Base.convert(::Type{Op{A}}, o::Op) where {A}
    algebras(o) <: A || narrowing_error(A, o)
    return retag(A, o)
end
retag(::Type{A}, o::Op) where {A} = Op{A}(o.kind, o.name_id, o.space_index, o.index, o.l1, o.l2, o.g, o.nlev)
retag(::Type{A}, ops::Vector{<:Op}) where {A} = Op{A}[retag(A, o) for o in ops]

no_ops(::Type{A}) where {A} = Op{A}[]
