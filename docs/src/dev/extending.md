```@meta
CurrentModule = SecondQuantizedAlgebra
```

# Building on the package

Packages such as QuantumCumulants.jl derive equations from the expressions of this package, and others add numeric backends. Both work through the public API: an expression is read term by term, and a backend implements a fixed set of conversion hooks.

```@contents
Pages = ["extending.md"]
Depth = 2:3
```

## Reading expressions

An operator expression is a [`QAdd`](@ref), and iterating it gives its terms as [`QTerm`](@ref) `=> coefficient` pairs. A term holds its operators in canonical order in `ops`, and the pairs of indices it requires to differ in `ne`. A coefficient becomes a Symbolics expression with [`to_num`](@ref).

```@example reading
using SecondQuantizedAlgebra
using SecondQuantizedAlgebra: to_num
h = FockSpace(:cavity) ⊗ NLevelSpace(:atom, 2)
a = Destroy(h, :a, 1)
σ(i, j) = Transition(h, :σ, i, j, 2)
@variables Δ g κ γ
H = Δ * a' * a + g * (a' * σ(1, 2) + a * σ(2, 1))
[(term.ops, to_num(c)) for (term, c) in H]
```

Every operator is an [`Op`](@ref), whatever its kind, so its name, its subsystems and its kind are read with functions.

```@example reading
using SecondQuantizedAlgebra: optype
operator_name(σ(1, 2)), acts_on(σ(1, 2)), optype(σ(1, 2))
```

Equations of motion often contain an expression and its adjoint as one unknown, ``\langle X \rangle`` and ``\langle X^\dagger \rangle = \langle X \rangle^*``. Keeping one of the two needs a choice that is the same in every session, which [`canonical_isless`](@ref) makes.

```@example reading
using SecondQuantizedAlgebra: canonical_isless
x = a' * σ(1, 2)
canonical_isless(x, x') ? x : x'
```

Indexed sums carry their summation indices, and the average of a sum its summand and excluded sites, read with the accessors shown under [Many emitters](@ref).

## Reading maps

A [`Lindbladian`](@ref) splits into its [`hamiltonian`](@ref) and its [`channels`](@ref) with their rates. A channel ``\sum \mathcal{D}[J, K]`` is read with [`jump`](@ref), [`partner`](@ref) and [`scope`](@ref).

```@example reading
using SecondQuantizedAlgebra: hamiltonian, channels, jump, partner
L = hamiltonian_action(H) + κ * dissipator(a) + γ * dissipator(σ(1, 2))
[(jump(ch), partner(ch), rate) for (ch, rate) in channels(L)]
```

Any [`SuperOperator`](@ref) iterates as sandwiches with their coefficients, and the two sides of a sandwich are read with [`left_operator`](@ref) and [`right_operator`](@ref).

```@example reading
using SecondQuantizedAlgebra: SuperOperator, left_operator, right_operator
[(left_operator(t), right_operator(t), c) for (t, c) in SuperOperator(dissipator(a))]
```

## Adding an operator algebra

An operator kind belongs to an [`OpAlgebra`](@ref), a singleton type whose rules are methods of a small set of hooks. The built-in kinds are written the same way, so a package adds an algebra without editing this one. Each [`OpKind`](@ref) stores its algebra's 24-bit [`algebra_id`](@ref) in its high bits (derived deterministically from the package UUID and type name) and a one-byte role in its low bits. Every `Op{A}` carries in `A` the union of algebras it may meet, computed from [`space_algebra`](@ref) of its Hilbert space. Rules are found by a switch over that union at compile time, so there is no registry and an algebra adds no cost to expressions that do not use it.

Fermions need two kinds, a Hilbert space, and the rules that differ from the defaults. An odd operator anticommutes with every odd operator on another site.

```@example algebra
using SecondQuantizedAlgebra
import SecondQuantizedAlgebra as SQA
using SecondQuantizedAlgebra: Op, OpKind, optype

struct FermionAlgebra <: SQA.OpAlgebra end
const F_DESTROY = OpKind(FermionAlgebra, 0)
const F_CREATE = OpKind(FermionAlgebra, 1)

struct FermionSpace <: SQA.HilbertSpace
    name::Symbol
end
SQA.space_algebra(::Type{FermionSpace}) = FermionAlgebra
FDestroy(h::SQA.HilbertSpace, name::Symbol, aon::Int = 0) =
    Op(FermionSpace, h, F_DESTROY, name, aon)

SQA.adjoint_rule(::FermionAlgebra, o::Op) =
    SQA.with_kind(o, optype(o) === F_DESTROY ? F_CREATE : F_DESTROY)
SQA.is_odd(::FermionAlgebra, ::Op) = true
function SQA.product_rule(::FermionAlgebra, a::Op, b::Op)
    optype(a) === optype(b) && return SQA.contract(0)
    optype(a) === F_DESTROY && return SQA.anticommute(1)
    return SQA.keep()
end
SQA.show_rule(::FermionAlgebra, io::IO, o::Op) = optype(o) === F_CREATE && write(io, "⁺")
SQA.latex_rule(::FermionAlgebra, o::Op, name::String, suffix::String) =
    optype(o) === F_CREATE ? "$(name)$(suffix)^{+}" : "$(name)$(suffix)"

c = FDestroy(FermionSpace(:f), :c)
d = FDestroy(FermionSpace(:f), :d)
c * c', d * c, c * c
```

`Op(FermionSpace, h, F_DESTROY, name, aon)` handles both a single `FermionSpace` and a [`ProductSpace`](@ref) (inferring the subsystem slot when `aon == 0` and only one `FermionSpace` factor is present), so `FDestroy` works with `@qnumbers` out of the box.

A built-in operator carries `BuiltinAlgebras`, which every union contains, so it combines with a fermion and the result carries the larger union. An average stores its operator without the type, so reading back an operator of an added algebra costs one runtime dispatch, and the first expression with a new union compiles the pipeline for it. Numeric conversion of odd operators needs a Jordan-Wigner string and is not provided; for even added algebras, specialize the 4-argument [`numeric_operator`](@ref)`(be, alg, op, subbasis)` for any backend and [`implicit_dimensions`](@ref) for finite-dimensional spaces.

!!! note "Algebra ids"
    The ids `0x000000` to `0x0000ff` are reserved for the built-in algebras. External algebras receive a deterministic 24-bit id automatically; combining two algebras with the same id in one expression throws an `ArgumentError`, and [`algebra_id`](@ref) may be overridden if a collision ever occurs.

```@docs
OpAlgebra
BuiltinAlgebras
algebra_id
algebras
space_algebra
ProductRule
product_rule
keep
contract
commute
anticommute
adjoint_rule
is_odd
named_sites
show_rule
latex_rule
with_kind
with_levels
op_levels
```

## Adding a numeric backend

The numeric core in `src/numeric/` converts an expression into a list of terms, each a `ComplexF64` coefficient with a list of operator factors, and hands them to a backend. A backend is a singleton subtype of [`NumericBackend`](@ref) with methods for the following functions:

| Function | Responsibility |
| :-- | :-- |
| [`numeric_basis`](@ref)`(be, h, dims)` | build the full basis from a Hilbert space and truncations |
| [`numeric_num_subsystems`](@ref)`(be, basis)` | number of tensor factors |
| [`numeric_subbasis`](@ref)`(be, basis, slot)` | one tensor factor |
| [`numeric_operator`](@ref)`(be, op, subbasis)` | the matrix of one operator |
| [`numeric_embed`](@ref)`(be, basis, slot, leaf)` | a factor placed in the full space |
| [`numeric_identity`](@ref)`(be, basis)` | the identity on the full space |
| [`numeric_assemble`](@ref)`(be, basis, terms)` | the sum of the terms, possibly lazy |
| [`numeric_materialize`](@ref)`(be, assembled, op_type)` | the representation returned to the user |

`numeric_materialize` gives `op_type` a fixed meaning: [`EagerOperator`](@ref)`()` returns the backend's ordinary operator, `identity` returns the assembled object unchanged, and any other function is applied to it. Materialization happens once, after assembly, so a single operator, a product and a sum come out in the same representation.

A minimal backend:

```julia
import SecondQuantizedAlgebra as SQA

struct MyBackend <: SQA.NumericBackend end

SQA.numeric_basis(::MyBackend, h::SQA.HilbertSpace, dims) = error("build the basis")
SQA.numeric_num_subsystems(::MyBackend, basis) = error("count subsystems")
SQA.numeric_subbasis(::MyBackend, basis, slot::Int) = error("select a subsystem")
SQA.numeric_operator(::MyBackend, op::SQA.Op, subbasis) = error("construct a leaf")
SQA.numeric_embed(::MyBackend, basis, slot::Int, leaf) = error("embed a leaf")
SQA.numeric_identity(::MyBackend, basis) = error("construct the identity")
SQA.numeric_assemble(::MyBackend, basis, terms) = error("assemble terms")
SQA.numeric_materialize(::MyBackend, assembled, ::SQA.EagerOperator) =
    error("make an eager operator")
SQA.numeric_materialize(::MyBackend, assembled, ::typeof(identity)) = assembled
```

It is used as `to_numeric(H, h, dims; backend = MyBackend())`; only the two bundled backends are found automatically. Further features need further methods:

| Feature | Additional methods |
| :-- | :-- |
| time-dependent parameters | [`numeric_assemble_td`](@ref) |
| eager indexed sums | [`numeric_zero`](@ref), [`numeric_add_term!`](@ref)`(be, basis, acc, c, factors)` (fresh storage and in-place scaled accumulation) |
| static formal operator functions | [`numeric_function`](@ref), with an `expim` specialization for `exp(im * op)` |
| conversion with a state or basis in place of `(h, dims)` | [`numeric_backend`](@ref)`(target)`, [`numeric_basis`](@ref)`(target)` |
| `numeric_average` and `expect` | the state methods and [`numeric_expect`](@ref) |
| finite-dimensional custom spaces without `dims` | [`implicit_dimensions`](@ref)`(h)` |
| superoperators and `to_numeric_master` | [`numeric_superoperator`](@ref), [`numeric_superoperator_td`](@ref), [`numeric_matrix`](@ref), and [`numeric_scaled_td`](@ref) for time-dependent collapse operators |

The type of the assembled object must not depend on the number of terms, so a vector-backed lazy sum is used rather than a tuple. And a time-dependent coefficient that reads the solver parameters is a two-argument function `(p, t) -> value`, recognized by its arity rather than by a wrapper type. The two bundled extensions under `ext/` are complete examples.

```@docs
NumericBackend
numeric_basis
implicit_dimensions
numeric_num_subsystems
numeric_subbasis
numeric_operator
numeric_embed
numeric_identity
numeric_zero
numeric_add_term!
numeric_assemble
numeric_assemble_td
numeric_materialize
numeric_function
EagerOperator
numeric_expect
numeric_backend
numeric_superoperator
numeric_superoperator_td
numeric_matrix
numeric_scaled_td
```

Eager indexed sums call `numeric_zero(backend, basis)` once, then
`numeric_add_term!(backend, basis, accumulator, coefficient, factors)` for each allowed
index assignment, where `factors` are already embedded on `basis` without retaining a cache
across summands. The accumulator must own its storage and add the scaled product in place
without mutating supplied replacements. Multiple bound indices are enumerated jointly,
including their inequality constraints. Lazy and time-dependent representations may retain
multiple operators; the eager streaming memory contract does not apply to them.
