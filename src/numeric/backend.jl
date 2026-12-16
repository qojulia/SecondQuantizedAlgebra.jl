"""
    NumericBackend

Abstract supertype for numeric-conversion backends.

A backend is normally a concrete singleton whose methods implement the numeric hooks. See
[Adding a numeric backend](@ref) for the interface.

Bundled implementations are selected with [`QuantumOpticsBackend`](@ref) or
[`QuantumToolboxBackend`](@ref) after loading the corresponding package.
"""
abstract type NumericBackend end

"""
    QuantumOpticsBackend()

Numerical backend built on [QuantumOpticsBase.jl](https://github.com/qojulia/QuantumOpticsBase.jl).

Available after `using QuantumOpticsBase`. Operators become `Operator`s (`LazySum` of
`LazyTensor`s with `op_type = identity`, avoiding the full matrix on large product spaces),
superoperators become `SuperOperator`s, and time-dependent operators become
`TimeDependentSum`s (with `t -> value` callbacks only). Unresolved symbolic parameters,
time-dependent superoperators, and time-dependent collapse operators throw an
`ArgumentError`.

# Examples
```jldoctest
julia> using QuantumOpticsBase

julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> to_numeric(a' * a, h, 4; backend = QuantumOpticsBackend()) ≈ number(FockBasis(4))
true
```

See also [`QuantumToolboxBackend`](@ref), [`to_numeric`](@ref).
"""
struct QuantumOpticsBackend <: NumericBackend end

"""
    QuantumToolboxBackend()

Numerical backend built on [QuantumToolbox.jl](https://github.com/qutip/QuantumToolbox.jl).

Available after `using QuantumToolbox`. Operators and superoperators become
`QuantumObject`s, and time-dependent operators, superoperators, and collapse operators
become `QobjEvo`s (accepting both `t -> value` and differentiable `(p, t) -> value`
callbacks). Scalar parameters left unspecified by `parameter` or `time_parameter`
automatically become solver-parameter lookups in `p`: `p[x](t)` by default, or `p[x]` with
`default_time_dependence = false`.

Also accepts raw state-count dimensions (integers, tuples, or vectors) as a `to_numeric`
target, `to_numeric(op, QuantumToolboxBackend())` to infer finite N-level/Pauli dimensions
and bound index ranges directly from `op`, and `op_type = SciMLOperators.concretize` to
return the underlying sparse matrix.

# Examples
```jldoctest
julia> import QuantumToolbox

julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> to_numeric(a' * a, h, 4; backend = QuantumToolboxBackend()) ≈ QuantumToolbox.num(5)
true
```

See also [`QuantumOpticsBackend`](@ref), [`to_numeric`](@ref).
"""
struct QuantumToolboxBackend <: NumericBackend end

"""
    ForwardKron()

Tensor-product ordering trait for [`numeric_kron_order`](@ref): subsystem `1` sits on the
left (`kron(A₁, A₂)`). This is the default and matches [`QuantumToolboxBackend`](@ref).

See also [`ReverseKron`](@ref), [`numeric_kron_order`](@ref).
"""
struct ForwardKron end

"""
    ReverseKron()

Tensor-product ordering trait for [`numeric_kron_order`](@ref): subsystem `1` sits on the
right (`kron(A₂, A₁)`), matching [`QuantumOpticsBackend`](@ref).

See also [`ForwardKron`](@ref), [`numeric_kron_order`](@ref).
"""
struct ReverseKron end

"""
    numeric_kron_order(be::NumericBackend) -> Union{ForwardKron, ReverseKron}

Kronecker-product convention used by backend `be` when embedding subsystem matrices into a
composite space. Defaults to [`ForwardKron`](@ref)`()`.

See also [`ForwardKron`](@ref), [`ReverseKron`](@ref).
"""
numeric_kron_order(::NumericBackend) = ForwardKron()

"""
    numeric_basis(be::NumericBackend, h::HilbertSpace, dims)
    numeric_basis(target)

Build the numeric basis for Hilbert space `h` with dimensions `dims`, or extract the basis
from a backend `target`.

For `h`, `dims` is the photon cutoff `N` (`N + 1` states) for `FockSpace`/`PhaseSpace`, spin
length `s` (`2s + 1` states) for `SpinSpace`, ignored for spaces that carry their own level
count (`NLevelSpace`, `PauliSpace`), and an indexable collection matching `h.spaces` for
`ProductSpace`.

The 1-argument form is implemented together with [`numeric_backend`](@ref) for 2-argument
[`to_numeric`](@ref) and [`numeric_average`](@ref). Defaults to `QuantumInterface.basis(target)`
for `StateVector` and `AbstractOperator`; basis types (including `QuantumInterface.Basis`
subtypes) define `numeric_basis(b::MyBasis) = b`.

See also [`numeric_subbases`](@ref), [`numeric_backend`](@ref), [`implicit_dimensions`](@ref).
"""
function numeric_basis end
numeric_basis(s::Union{StateVector, AbstractOperator}) = basis(s)

"""
    implicit_dimensions(h::HilbertSpace)

Default truncation dimensions for finite-dimensional Hilbert spaces when `dims` is omitted
in `to_numeric(op, h; backend)`. Built-in finite spaces ([`NLevelSpace`](@ref),
[`PauliSpace`](@ref)) define it; external finite-dimensional spaces may extend it.

See also [`numeric_basis`](@ref), [`to_numeric`](@ref).
"""
implicit_dimensions(h::NLevelSpace) = h.n
implicit_dimensions(::PauliSpace) = 2
implicit_dimensions(h::ProductSpace) = map(implicit_dimensions, h.spaces)
implicit_dimensions(h::HilbertSpace) = throw(
    ArgumentError("$(typeof(h)) requires explicit dimensions; use `to_numeric(op, h, dims; backend, kwargs...)` with a bosonic cutoff or spin length"),
)

"""
    numeric_subbases(be::NumericBackend, basis)

Indexable collection (prefer a `Tuple` for type stability) of the subsystem bases that make
up `basis`. A simple basis returns a 1-element tuple `(basis,)`.

See also [`numeric_dim`](@ref), [`numeric_basis`](@ref).
"""
function numeric_subbases end

"""
    numeric_dim(be::NumericBackend, subbasis) -> Int

Hilbert-space dimension of a single subsystem `subbasis` returned by
[`numeric_subbases`](@ref). Defaults to `Int(subbasis)` for `Integer` and `length(subbasis)`
for `QuantumInterface.Basis`.

See also [`numeric_subbases`](@ref), [`numeric_operator`](@ref).
"""
numeric_dim(::NumericBackend, n::Integer) = Int(n)
numeric_dim(::NumericBackend, b::Basis) = length(b)

"""
    numeric_wrap(be::NumericBackend, basis, data::SparseMatrixCSC{ComplexF64, Int})

Wrap the assembled sparse operator matrix `data` on `basis` into the backend's eager operator
type. Defaults to returning `data` unchanged (raw sparse matrix).

See also [`numeric_matrix`](@ref), [`numeric_wrap_superoperator`](@ref).
"""
numeric_wrap(::NumericBackend, basis, data::SparseMatrixCSC{ComplexF64, Int}) = data

"""
    numeric_wrap_superoperator(be::NumericBackend, basis, data::SparseMatrixCSC{ComplexF64, Int})

Wrap the assembled sparse superoperator matrix `data` (size `n² × n²`, in column-stacking
order `vec(A * ρ * B) = (Bᵀ ⊗ A) * vec(ρ)`) on `basis` into the backend's superoperator
type. Defaults to returning `data` unchanged.

See also [`numeric_wrap`](@ref).
"""
numeric_wrap_superoperator(::NumericBackend, basis, data::SparseMatrixCSC{ComplexF64, Int}) = data

"""
    numeric_matrix(be::NumericBackend, op) -> AbstractMatrix

Extract the matrix of an eager backend operator `op` (used to extract matrices from
user-supplied `operators` substitutions). Defaults to `op` itself for `AbstractMatrix`.

See also [`numeric_wrap`](@ref).
"""
numeric_matrix(::NumericBackend, op::AbstractMatrix) = op

"""
    numeric_operator(alg::OpAlgebra, op::Op, dim::Int) -> AbstractMatrix
    numeric_operator(be::NumericBackend, alg::OpAlgebra, op::Op, subbasis) -> AbstractMatrix

Local matrix of a single-site operator `op` belonging to `alg`. Any `AbstractMatrix` is
accepted (prefer `SparseMatrixCSC{ComplexF64, Int}` to avoid conversion). Odd operators
(`is_odd(alg, op) == true`) are rejected with an `ArgumentError` before this hook is called.

Built-in algebras define the 3-argument form, which works automatically on every backend. An
external [`OpAlgebra`](@ref) normally implements only the 3-argument form; backends override
the 4-argument form only for special subbases (such as `QuantumOpticsBase.ManyBodyBasis` or
offset `FockBasis`) or basis-type checks. By default, the 4-argument form forwards to
`numeric_operator(alg, op, numeric_dim(be, subbasis))`.

See also [`numeric_dim`](@ref), [`numeric_subbases`](@ref), [`OpAlgebra`](@ref).
"""
function numeric_operator end
numeric_operator(be::NumericBackend, alg::OpAlgebra, op::Op, subbasis) =
    numeric_operator(alg, op, numeric_dim(be, subbasis))

"""
    numeric_lazy(be::NumericBackend, basis, terms)

Optional hook returning the backend's lazy representation for `op_type = identity` and
[`numeric_average`](@ref).

`terms` is a non-empty vector of `(c::ComplexF64, factors)` entries, where `factors` is in
left-to-right matrix-product order and each factor is
`(slot::Int, mat::SparseMatrixCSC{ComplexF64, Int})`: `slot > 0` is a local matrix on
subsystem `slot` (with same-slot factors between full-space replacements already
contracted) and `slot == 0` is a full-space replacement matrix on `basis`. An empty
`factors` vector represents the identity on `basis`. Defaults to the eager
[`numeric_wrap`](@ref) of the assembled sum.

See also [`numeric_wrap`](@ref), [`numeric_expect`](@ref).
"""
numeric_lazy(be::NumericBackend, basis, terms) =
    numeric_wrap(be, basis, assemble_sparse(be, basis, terms))

"""
    numeric_time_dependent(be::NumericBackend, basis, coeffs, ops)

Optional hook building a native time-dependent operator or superoperator `Σ coeffs[k] * ops[k]`
on `basis`. `coeffs` and `ops` are non-empty vectors of equal length; each entry of `coeffs`
is a `ComplexF64` or a closure, with all closures in a single call sharing one arity (either
`t -> value` or `(p, t) -> value`). Each entry of `ops` is already wrapped via
[`numeric_wrap`](@ref) or [`numeric_wrap_superoperator`](@ref); a backend supporting only
time-dependent operators can dispatch `ops` on its operator vector type so superoperators
fall back to the default.

Defaults to throwing an `ArgumentError`.

See also [`numeric_scaled_td`](@ref), [`numeric_wrap`](@ref), [`numeric_wrap_superoperator`](@ref).
"""
numeric_time_dependent(be::NumericBackend, basis, coeffs, ops) = td_unsupported_error(be)

@noinline td_unsupported_error(be::NumericBackend) = throw(
    ArgumentError(
        "these time-dependent operators or superoperators are not supported by $(typeof(be)); " *
            "implement `numeric_time_dependent` or use `QuantumToolboxBackend()`",
    ),
)

"""
    numeric_scaled_td(be::NumericBackend, op, f)

Optional hook wrapping a static backend operator `op` with a time-dependent collapse
amplitude `f`.

`op` is already wrapped via [`numeric_wrap`](@ref), and `f` returns the real amplitude `√γ`
(`t -> value` or `(p, t) -> value`) for time-dependent collapse operators in
[`to_numeric_master`](@ref). Defaults to throwing an `ArgumentError`.

See also [`numeric_time_dependent`](@ref), [`to_numeric_master`](@ref).
"""
numeric_scaled_td(be::NumericBackend, op, f) = td_collapse_unsupported_error(be)

@noinline td_collapse_unsupported_error(be::NumericBackend) = throw(
    ArgumentError(
        "time-dependent collapse operators are not supported by $(typeof(be)); " *
            "implement `numeric_scaled_td` or use `QuantumToolboxBackend()`",
    ),
)

"""
    numeric_backend(target) -> NumericBackend

Return the numeric backend owning a state or basis `target`. Third-party backends implement
this hook together with [`numeric_basis`](@ref)`(target)` for [`numeric_average`](@ref) and
2-argument [`to_numeric`](@ref)`(op, target)`. Throws an `ArgumentError` if no loaded
backend owns `target`.

See also [`numeric_basis`](@ref), [`NumericBackend`](@ref).
"""
numeric_backend(target) = unsupported_numeric_target_error(target)

@noinline unsupported_numeric_target_error(target) = throw(
    ArgumentError(
        "unsupported target of type $(typeof(target)) for `to_numeric` or `numeric_average`; " *
            "pass a basis or state of a loaded backend, or `(h::HilbertSpace, dims; backend)`",
    ),
)

"""
    numeric_expect(be::NumericBackend, numop, state)

Expectation value of `numop` in `state` (a `ComplexF64`), or a `Vector{ComplexF64}` when
`state` is a vector of states. `numop` is produced by [`numeric_lazy`](@ref) if implemented,
otherwise by [`numeric_wrap`](@ref).

Defaults to `QuantumInterface.expect` for `AbstractOperator`/`StateVector`, `dot(ψ, M, ψ)`
for raw matrix and numeric-vector pairs, and elementwise evaluation for vectors of states.

See also [`numeric_average`](@ref), [`numeric_lazy`](@ref), [`numeric_wrap`](@ref).
"""
numeric_expect(::NumericBackend, numop::AbstractOperator, state::Union{StateVector, AbstractOperator}) =
    ComplexF64(expect(numop, state))
numeric_expect(::NumericBackend, numop::AbstractMatrix, state::AbstractVector{<:Number}) =
    ComplexF64(dot(state, numop, state))
numeric_expect(be::NumericBackend, numop, states::AbstractVector) =
    ComplexF64[numeric_expect(be, numop, s) for s in states]

struct EagerOperator end

auto_time_parameters(::NumericBackend) = false
apply_op_type(::NumericBackend, op, ::EagerOperator) = op
apply_op_type(::NumericBackend, op, op_type) = op_type(op)

function check_product_dims(h::ProductSpace, dims)
    nspaces = length(h.spaces)
    ndims = try
        length(dims)
    catch
        throw(
            ArgumentError(
                "dims for a ProductSpace must be an indexable collection with $nspaces entries",
            ),
        )
    end
    ndims == nspaces || throw(
        ArgumentError(
            "dims has $ndims entries, but the ProductSpace has $nspaces subspaces",
        ),
    )
    return dims
end

"""
    default_backend()

The backend to use when none is given and no backend object pins one. Resolves to the sole
loaded backend extension, erroring helpfully when zero or both are loaded.
"""
function default_backend()
    m = @__MODULE__
    qob = Base.get_extension(m, :SecondQuantizedAlgebraQuantumOpticsBaseExt) isa Module
    qtb = Base.get_extension(m, :SecondQuantizedAlgebraQuantumToolboxExt) isa Module
    qob && !qtb && return QuantumOpticsBackend()
    qtb && !qob && return QuantumToolboxBackend()
    if qob && qtb
        throw(
            ArgumentError(
                "both numeric backends are loaded; pass `backend = QuantumOpticsBackend()` " *
                    "or `backend = QuantumToolboxBackend()` explicitly.",
            ),
        )
    end
    throw(
        ArgumentError(
            "no numeric backend loaded; run `using QuantumOpticsBase` or `using QuantumToolbox` " *
                "to enable `to_numeric`/`numeric_average`.",
        ),
    )
end

function numeric_expim(matrix::Matrix{ComplexF64})
    # Accept only round-off asymmetry (backward-error scale n·eps) and use the nearest
    # Hermitian matrix, so the dropped anti-Hermitian part never exceeds round-off.
    isapprox(matrix, matrix'; rtol = size(matrix, 1) * eps()) || return exp(im * matrix)
    return cis(LinearAlgebra.Hermitian((matrix + matrix') / 2))
end
