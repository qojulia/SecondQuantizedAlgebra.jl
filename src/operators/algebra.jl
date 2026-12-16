"""
    OpAlgebra

Supertype of an operator algebra: a set of operator kinds that act on one site, with the rules
for multiplying and adjoining them.

An algebra is a singleton subtype of `OpAlgebra`; its kinds are built with
`OpKind(MyAlgebra, role)`. Its rules are methods of [`product_rule`](@ref),
[`adjoint_rule`](@ref), [`is_odd`](@ref), [`named_sites`](@ref), [`show_rule`](@ref),
[`latex_rule`](@ref) and [`generator_basis`](@ref). Each has a default, so an algebra defines
only the rules that differ.
Two operators interact through these rules only when they belong to the same algebra and
provably act on the same site. Operators on different sites commute, or anticommute when
both are odd.

The algebras of the bosonic, transition, Pauli, spin, phase-space and collective transition
operators are built in, together [`BuiltinAlgebras`](@ref).

See also [`OpKind`](@ref), [`space_algebra`](@ref), [`product_rule`](@ref).
"""
abstract type OpAlgebra end

@generated function default_algebra_id(::Type{T}) where {T <: OpAlgebra}
    mod = parentmodule(T)
    pkgid = Base.PkgId(mod)
    modpath = join(fullname(mod), ".")
    prefix = pkgid.uuid === nothing ? modpath : string(pkgid.uuid, ":", modpath)
    tparams = isempty(T.parameters) ? "" : string("{", join(T.parameters, ","), "}")
    s = string(prefix, ":", nameof(T), tparams)
    h = UInt32(0x811c9dc5)
    for b in codeunits(s)
        h = (h ⊻ UInt32(b)) * UInt32(0x01000193)
    end
    id = (h ⊻ (h >> 24)) & UInt32(0x00ffffff)
    id < UInt32(0x00000100) && (id += UInt32(0x00000100))
    return :($id)
end

"""
    algebra_id(alg::OpAlgebra) -> UInt32
    algebra_id(::Type{<:OpAlgebra}) -> UInt32

24-bit identifier of the algebra `alg`, stored in the high bits of each of its
[`OpKind`](@ref)s. By default it is derived deterministically from the package UUID, module
path, and type name, so an algebra normally does not need to define it.

The ids `0x000000` to `0x0000ff` are reserved for built-in algebras. If two algebras ever
collide, override the instance method `algebra_id(::MyAlgebra)` with a value in
`0x000100:0xffffff`; combining two algebras with the same id throws an `ArgumentError`.

See also [`OpAlgebra`](@ref), [`OpKind`](@ref).
"""
algebra_id(::T) where {T <: OpAlgebra} = default_algebra_id(T)
algebra_id(::Type{T}) where {T <: OpAlgebra} = algebra_id(T())

@noinline invalid_algebra_id_error(id) =
    throw(ArgumentError("`algebra_id` must fit in 24 bits (0x000000 to 0x00ffffff), got $(repr(id))"))

@inline function alg_id(alg::OpAlgebra)
    id = algebra_id(alg)
    (0 <= id <= 0x00ffffff) || invalid_algebra_id_error(id)
    return UInt32(id)
end

OpKind(::Type{T}, role::Integer) where {T <: OpAlgebra} = OpKind(T(), role)
OpKind(alg::OpAlgebra, role::Integer) = OpKind(alg_id(alg), role)

"""
    adjoint_rule(alg::OpAlgebra, o::Op) -> Op

Adjoint of the operator `o` of the algebra `alg`. Defaults to `o`, a Hermitian operator.

See also [`with_kind`](@ref), [`with_levels`](@ref), [`OpAlgebra`](@ref).
"""
adjoint_rule(::OpAlgebra, o::Op) = o

"""
    product_rule(alg::OpAlgebra, a::Op, b::Op) -> ProductRule

Action on an adjacent same-site product `a * b` of two operators of the algebra `alg`.

Return one of the [`ProductRule`](@ref) constructors:
- [`keep`](@ref)`()`: leave `a * b` in place (the default).
- [`contract`](@ref)`(c)` or `contract(op, c = 1)`: contract `a * b` to a scalar `c` or `c * op`.
- [`commute`](@ref)`(...)`: rewrite `a * b = b * a + residual`.
- [`anticommute`](@ref)`(...)`: rewrite `a * b = -b * a + residual`.

If `product_rule(alg, a, b)` returns `commute` or `anticommute`, then `product_rule(alg, b, a)`
must return `keep()` so that rewriting terminates.

See also [`ProductRule`](@ref), [`OpAlgebra`](@ref).
"""
function product_rule end

"""
    is_odd(alg::OpAlgebra, o::Op) -> Bool

Whether `o` is odd under the grading of the algebra `alg`. Two odd operators on different sites
anticommute; fermionic operators are odd. Defaults to `false`.

See also [`product_rule`](@ref).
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
Defaults to nothing; any return value is ignored.

See also [`latex_rule`](@ref).
"""
show_rule(::OpAlgebra, ::IO, ::Op) = nothing

"""
    latex_rule(alg::OpAlgebra, o::Op, name::String, suffix::String) -> String

LaTeX of `o`, given its rendered `name` and index `suffix`. Defaults to `"\$(name)\$(suffix)"`.

See also [`show_rule`](@ref).
"""
latex_rule(::OpAlgebra, ::Op, name::String, suffix::String) = "$(name)$(suffix)"

"""
    generator_basis(alg::OpAlgebra, o::Op) -> Vector{Op}

Closed set of elementary operators on the same site as `o` for exact [`UnitaryTransform`](@ref)
and [`RotatingFrame`](@ref) actions. Defaults to an empty vector.

Return the elementary operators on this site, for example `[c, c']` for a fermion mode.
For each basis operator `X`, the commutator `[G, X]` must be a linear combination of
the basis operators across the sites in `G`. The adjoint flow `i [G, ⋅]` must be
skew-Hermitian in this basis so its exponential is unitary.

See also [`OpAlgebra`](@ref), [`UnitaryTransform`](@ref).
"""
generator_basis(::OpAlgebra, o::Op) = Op{algebras(o)}[]

algebra_members(::Type{T}) where {T} = T

@inline function has_algebra_id(::Type{U}, id::UInt32) where {U}
    U isa Union && return has_algebra_id(U.a, id) || has_algebra_id(U.b, id)
    M = algebra_members(U)
    M === U || return has_algebra_id(M, id)
    return alg_id(U()) === id
end

@inline function disjoint_algebra_ids(::Type{U}, ::Type{V}) where {U, V}
    U isa Union && return disjoint_algebra_ids(U.a, V) && disjoint_algebra_ids(U.b, V)
    M = algebra_members(U)
    M === U || return disjoint_algebra_ids(M, V)
    return !has_algebra_id(V, alg_id(U()))
end

@inline function distinct_algebra_ids(::Type{U}) where {U}
    U isa Union && return distinct_algebra_ids(U.a) && distinct_algebra_ids(U.b) &&
        disjoint_algebra_ids(U.a, U.b)
    M = algebra_members(U)
    M === U || return distinct_algebra_ids(M)
    return true
end

@noinline duplicate_algebra_id_error(A::Type) =
    throw(ArgumentError("duplicate `algebra_id` among the algebras in $A"))

@inline function check_algebras(::Type{A}) where {A}
    distinct_algebra_ids(A) || duplicate_algebra_id_error(A)
    return nothing
end

@inline owns(::Type{U}, k::OpKind) where {U} = has_algebra_id(U, kind_algebra(k))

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

algebra_id(::FockAlgebra) = UInt32(0x00)
algebra_id(::TransitionAlgebra) = UInt32(0x01)
algebra_id(::PauliAlgebra) = UInt32(0x02)
algebra_id(::SpinAlgebra) = UInt32(0x03)
algebra_id(::PhaseSpaceAlgebra) = UInt32(0x04)
algebra_id(::CollectiveAlgebra) = UInt32(0x05)

"""
    BuiltinAlgebras

The built-in [`OpAlgebra`](@ref)s as one type, the parameter of every built-in operator.
Every expression can hold their operators, so the parameter of an expression with an added
algebra `X` is `Union{BuiltinAlgebras, X}`.

See also [`OpAlgebra`](@ref), [`algebras`](@ref).
"""
struct BuiltinAlgebras end

@inline check_algebras(::Type{BuiltinAlgebras}) = nothing

algebra_members(::Type{BuiltinAlgebras}) = Union{
    FockAlgebra, TransitionAlgebra, PauliAlgebra, SpinAlgebra, PhaseSpaceAlgebra,
    CollectiveAlgebra,
}

Op(kind::OpKind, args...) = Op{BuiltinAlgebras}(kind, args...)

function make_checked_op(
        ::Type{A}, kind::OpKind, name::Symbol, subsystem::Integer, l1::Integer = 0, l2::Integer = 0,
    ) where {A}
    check_algebras(A)
    owns(A, kind) || foreign_kind_error(A, kind)
    return Op{A}(kind, name_id(name), Int32(subsystem), NO_INDEX, Int32(l1), Int32(l2), Int32(0), Int32(0))
end

"""
    Op{A}(kind::OpKind, name::Symbol, subsystem::Integer, l1::Integer = 0, l2::Integer = 0)
    Op(::Type{S}, h::HilbertSpace, kind::OpKind, name::Symbol, subsystem::Integer = 0, l1::Integer = 0, l2::Integer = 0)

Construct an operator of kind `kind` named `name` for an added [`OpAlgebra`](@ref).

The `Op(SpaceType, h, kind, name, subsystem = 0, ...)` form accepts either a single
`SpaceType <: HilbertSpace` or a [`ProductSpace`](@ref) containing one. When `subsystem == 0`
on a `ProductSpace`, the unique factor of type `SpaceType` is chosen automatically.

Throws an `ArgumentError` when `h` does not contain a matching factor, when no algebra on `h`
owns `kind`, or when two algebras in the expression share an [`algebra_id`](@ref).

See also [`space_algebra`](@ref), [`OpKind`](@ref), [`with_kind`](@ref).
"""
Op{A}(kind::OpKind, name::Symbol, subsystem::Integer, l1::Integer = 0, l2::Integer = 0) where {A} =
    make_checked_op(A, kind, name, subsystem, l1, l2)

function Op(
        ::Type{S}, h::HilbertSpace, kind::OpKind, name::Symbol,
        subsystem::Integer = 0, l1::Integer = 0, l2::Integer = 0,
    ) where {S <: HilbertSpace}
    if h isa ProductSpace
        slot = subsystem == 0 ? unique_subspace_index(h, S) : Int(subsystem)
        subspace(h, slot, S)
        return make_checked_op(space_algebras(typeof(h)), kind, name, slot, l1, l2)
    elseif h isa S
        (subsystem == 0 || subsystem == 1) ||
            throw(ArgumentError("subsystem index must be 1 for a single space, got $subsystem"))
        return make_checked_op(space_algebras(typeof(h)), kind, name, 1, l1, l2)
    else
        throw(ArgumentError("expected a $(nameof(S)) or ProductSpace containing one, got $(nameof(typeof(h)))"))
    end
end
Op(::Type{<:HilbertSpace}, ::HilbertSpace, ::OpKind, name::AbstractString, args...) =
    name_must_be_symbol(name)

@noinline foreign_kind_error(::Type{A}, kind::OpKind) where {A} =
    throw(ArgumentError("no algebra in $A owns the kind $kind"))

"""
    algebras(x) -> Type

Union of the [`OpAlgebra`](@ref)s an operator or expression `x` can hold, the parameter `A`
of `Op{A}`, `QAdd{A}` and the other expression types. Expressions with different unions
combine under the union of both.

See also [`space_algebra`](@ref), [`BuiltinAlgebras`](@ref).
"""
algebras(::Op{A}) where {A} = A
algebras(::Type{Op{A}}) where {A} = A

"""
    space_algebra(::Type{H}) -> Type
    space_algebra(h::HilbertSpace) -> Type

[`OpAlgebra`](@ref) (or union of algebras) acting on a Hilbert space of type `H`. Defaults to
[`BuiltinAlgebras`](@ref); a package that adds a Hilbert space for a new algebra extends
`space_algebra(::Type{MySpace}) = MyAlgebra`.

See also [`algebras`](@ref), [`OpAlgebra`](@ref).
"""
space_algebra(::Type{<:HilbertSpace}) = BuiltinAlgebras
space_algebra(h::HilbertSpace) = space_algebra(typeof(h))

space_algebras(::Type{H}) where {H <: HilbertSpace} = Union{BuiltinAlgebras, space_algebra(H)}
space_algebras(::Type{ProductSpace{T}}) where {T} = product_algebras(T)

@inline product_algebras(::Type{Tuple{}}) = BuiltinAlgebras
@inline product_algebras(::Type{T}) where {T <: Tuple} =
    Union{space_algebras(Base.tuple_type_head(T)), product_algebras(Base.tuple_type_tail(T))}

@noinline narrowing_error(::Type{A}, o::Op) where {A} =
    throw(ArgumentError("the operator $o of the algebras $(algebras(o)) does not fit the algebras $A"))

function Base.convert(::Type{Op{A}}, o::Op) where {A}
    algebras(o) <: A || narrowing_error(A, o)
    check_algebras(A)
    return retag(A, o)
end

retag(::Type{A}, o::Op{A}) where {A} = o
retag(::Type{A}, o::Op) where {A} = Op{A}(o.kind, o.name_id, o.space_index, o.index, o.l1, o.l2, o.g, o.nlev)
retag(::Type{A}, ops::Vector{Op{A}}) where {A} = ops
retag(::Type{A}, ops::Vector{<:Op}) where {A} = Op{A}[retag(A, o) for o in ops]

no_ops(::Type{A}) where {A} = Op{A}[]
