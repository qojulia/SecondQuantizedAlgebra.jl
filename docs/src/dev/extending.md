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

A built-in operator carries `BuiltinAlgebras`, which every union contains, so it combines with a fermion and the result carries the larger union. An average stores its operator without the type, so reading back an operator of an added algebra costs one runtime dispatch, and the first expression with a new union compiles the pipeline for it.

To opt a custom `HilbertSpace` into [`fundamental_operators`](@ref) and [`find_operators`](@ref), define `fundamental_operators(h::MySpace; names::AbstractVector = Symbol[])` returning its single-space operators. `ProductSpace` assigns subsystem slots automatically and can pass a view of the names.

To support [`UnitaryTransform`](@ref) and [`RotatingFrame`](@ref), define [`generator_basis`](@ref)`(alg, o)` returning the closed set of site operators whose adjoint flow is skew-Hermitian. Each term in the generator must have even fermion parity.

Numeric conversion of odd operators needs a Jordan-Wigner string and is not provided; for even added algebras, specialize the backend-agnostic 3-argument [`numeric_operator`](@ref)`(alg, op, dim)` (which works automatically on every backend once a basis is built), [`numeric_basis`](@ref)`(be, ::MySpace, dims)` for each target backend when converting from a custom `HilbertSpace`, and [`implicit_dimensions`](@ref) for finite-dimensional spaces.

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
generator_basis
with_kind
with_levels
op_levels
```

## Adding a numeric backend

The numeric core owns canonical built-in single-site sparse matrices, local same-slot contraction, Kronecker embedding, sparse assembly, streaming eager indexed sums, formal matrix functions (`sin`, `cos`, `expim`), and sparse superoperator assembly. A backend is a singleton subtype of [`NumericBackend`](@ref) that maps Hilbert spaces to its basis representation and optionally wraps assembled `SparseMatrixCSC{ComplexF64, Int}` matrices into its own operator types.

| Function | Responsibility | Default |
| :-- | :-- | :-- |
| [`numeric_basis`](@ref)`(be, h, dims)` | build the full basis from a Hilbert space and truncations | required |
| [`numeric_subbases`](@ref)`(be, basis)` | indexable collection (prefer a `Tuple`) of subsystem bases | required |
| [`numeric_dim`](@ref)`(be, subbasis)` | Hilbert-space dimension of one subbasis | `Int(n)` for `Integer`, `length(b)` for `Basis` |

A minimal raw-matrix backend only needs `numeric_basis` and `numeric_subbases` (and inherits all 7 built-in single-site operator kinds, formal matrix functions, streaming indexed sums, superoperators, `to_numeric_master`, and the default raw-vector `numeric_expect`; add `numeric_backend` and `numeric_basis` on a state type to use `numeric_average`):

```@example rawbackend
using SecondQuantizedAlgebra
import SecondQuantizedAlgebra as SQA

struct RawMatrixBackend <: SQA.NumericBackend end

SQA.numeric_basis(::RawMatrixBackend, ::SQA.FockSpace, cutoff) = (Int(cutoff) + 1,)
SQA.numeric_basis(::RawMatrixBackend, h::SQA.NLevelSpace, _) = (Int(h.n),)
SQA.numeric_basis(::RawMatrixBackend, ::SQA.PauliSpace, _) = (2,)
SQA.numeric_basis(::RawMatrixBackend, ::SQA.SpinSpace, s) = (Int(2s + 1),)
SQA.numeric_basis(::RawMatrixBackend, ::SQA.PhaseSpace, cutoff) = (Int(cutoff) + 1,)
SQA.numeric_basis(be::RawMatrixBackend, h::SQA.ProductSpace, dims) =
    ntuple(i -> only(SQA.numeric_basis(be, h.spaces[i], dims[i])), length(h.spaces))
SQA.numeric_subbases(::RawMatrixBackend, dims::Tuple{Vararg{Int}}) = dims

h = FockSpace(:cavity) ⊗ PauliSpace(:qubit)
a = Destroy(h, :a, 1)
σx = Pauli(h, :σ, 1, 2)
size(to_numeric(a' * a + σx, h, (2, 2); backend = RawMatrixBackend()))
```

It is used as `to_numeric(H, h, dims; backend = RawMatrixBackend())`; only the two bundled backends are found automatically. Optional capabilities have defaults, so backends only define what they support:

| Feature | Additional methods |
| :-- | :-- |
| custom operator or superoperator wrapper type | [`numeric_wrap`](@ref), [`numeric_wrap_superoperator`](@ref), [`numeric_matrix`](@ref) |
| tensor-product ordering (defaults to [`ForwardKron`](@ref)`()`) | [`numeric_kron_order`](@ref)`(be) = ReverseKron()` |
| lazy representation for `op_type = identity` and `numeric_average` | [`numeric_lazy`](@ref)`(be, basis, terms)` (defaults to eager `numeric_wrap`) |
| native time-dependent operators and superoperators | [`numeric_time_dependent`](@ref)`(be, basis, coeffs, ops)` (throws an `ArgumentError` by default) |
| time-dependent collapse operators in `to_numeric_master` | [`numeric_scaled_td`](@ref)`(be, op, f)` (throws an `ArgumentError` by default) |
| special subbases (e.g. `ManyBodyBasis`, offset `FockBasis`) | 4-argument [`numeric_operator`](@ref)`(be, alg, op, subbasis)` |
| conversion with a state or basis in place of `(h, dims)` | [`numeric_backend`](@ref)`(target)`, [`numeric_basis`](@ref)`(target)` |
| custom state types in `numeric_average` and `expect` | [`numeric_expect`](@ref)`(be, numop, state)` |
| finite-dimensional custom spaces without `dims` | [`implicit_dimensions`](@ref)`(h)` |

The type of a lazy or time-dependent object must not depend on the number of terms, so vector-backed containers are used rather than tuples. A time-dependent coefficient that reads the solver parameters is a two-argument function `(p, t) -> value`, recognized by its arity rather than by a wrapper type. Eager indexed sums stream summands in core without caching across assignments and hand the final sparse matrix to `numeric_wrap`. The two bundled extensions under `ext/` are complete examples (they also call a few package-internal helpers for convenience).

```@docs
NumericBackend
ForwardKron
ReverseKron
numeric_kron_order
numeric_basis
implicit_dimensions
numeric_subbases
numeric_dim
numeric_wrap
numeric_wrap_superoperator
numeric_matrix
numeric_operator
numeric_lazy
numeric_time_dependent
numeric_scaled_td
numeric_backend
numeric_expect
```
