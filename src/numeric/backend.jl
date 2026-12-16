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

Available after `using QuantumOpticsBase`. Operators become `Operator`s on QuantumOptics
bases, and time-dependent ones `TimeDependentSum`s, ready for the solvers of QuantumOptics.jl.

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

Available after `using QuantumToolbox`. Operators become `QuantumObject`s, and
time-dependent ones `QobjEvo`s, ready for the solvers of QuantumToolbox.jl.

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
    numeric_operator(be, op::Op, subbasis)
    numeric_operator(be, alg::OpAlgebra, op::Op, subbasis)

Map a single-site operator `op` to its numeric matrix on `subbasis` (the subsystem basis
for `op`'s slot). Backends implement the 3-argument form for built-in kinds. An external
[`OpAlgebra`](@ref) can specialize the 4-argument form for any backend without modifying
either package; by default it forwards to the 3-argument form.
"""
function numeric_operator end
numeric_operator(be::NumericBackend, ::OpAlgebra, op::Op, subbasis) =
    numeric_operator(be, op, subbasis)

"""
    numeric_function(backend, f, op)

Apply the matrix function `f` to the complete materialized operator `op`.
The function tokens are `sin`, `cos`, and `expim`; the last means `exp(im * op)`.
Hermitian exponential arguments can use eigendecomposition; numeric replacements
that break Hermiticity must retain their general matrix-exponential semantics.
Return a backend operator preserving its basis/dimensions and supporting ordered arithmetic.
"""
function numeric_function end

"""
    numeric_basis(be, h::HilbertSpace, dims)

Build the full numeric basis for Hilbert space `h` with user dimensions `dims` (Fock
cutoff / spin number; ignored for spaces that carry their own level count). Returns a
`Basis` (QuantumOptics) or integer dims (QuantumToolbox).
"""
function numeric_basis end

"""
    implicit_dimensions(h::HilbertSpace)

Default truncation dimensions for finite-dimensional Hilbert spaces when `dims` is omitted
in `to_numeric(op, h; backend)`. Built-in finite spaces ([`NLevelSpace`](@ref),
[`PauliSpace`](@ref)) define it; external finite-dimensional spaces may extend it.
"""
implicit_dimensions(h::NLevelSpace) = h.n
implicit_dimensions(::PauliSpace) = 2
implicit_dimensions(h::ProductSpace) = map(implicit_dimensions, h.spaces)
implicit_dimensions(h::HilbertSpace) = throw(
    ArgumentError("$(typeof(h)) requires explicit dimensions; use `to_numeric(op, h, dims; backend, kwargs...)` with a bosonic cutoff or spin length"),
)

"""
    numeric_subbasis(be, basis, slot::Int)

The subsystem basis for `slot` of a composite `basis` (the basis itself for a simple one).
"""
function numeric_subbasis end

"""
    numeric_embed(be, basis, slot::Int, leaf)

Place the single-site numeric operator `leaf` at `slot` of `basis`, returning an operator
on the full space (the leaf unchanged for a simple basis, a lazy/concrete tensor for a
composite one).
"""
function numeric_embed end

"""
    numeric_identity(be, basis)

The identity operator on `basis` (lazy on a composite basis).
"""
function numeric_identity end

"""
    numeric_num_subsystems(be, basis) -> Int

Number of tensor-product subsystems represented by `basis`. Backends use this hook to
validate indexed-site layouts before emitting any numeric operators.
"""
function numeric_num_subsystems end

"""
    numeric_assemble(be, basis, terms)

Assemble a static lazy operator from a backend-neutral `terms` list. Each entry is
`(c::ComplexF64, factors::Vector{<leaf>})` with `factors` already embedded at their slots.
The result uses the backend's native lazy representation.
"""
function numeric_assemble end

"""
    numeric_assemble_td(be, basis, td_terms)

Time-dependent counterpart of [`numeric_assemble`](@ref).

Each coefficient is `Union{ComplexF64, Function}`: a constant, a `t -> ComplexF64`, or a
solver-parameter-aware `(p, t) -> ComplexF64`. The result is the backend's native
time-dependent operator.
"""
function numeric_assemble_td end

"""
    EagerOperator()

The default `op_type`: request the backend's ordinary eager operator.
"""
struct EagerOperator end

"""
    numeric_materialize(be, op, op_type)

Materialize a static lazily assembled operator `op` according to `op_type`, applied exactly
once at the public boundary. Implementations must treat [`EagerOperator`](@ref) as a request
for their ordinary eager operator and `identity` as a request for `op` unchanged. Other callables are
backend-defined. The eager representation need not be sparse, although both bundled
backends choose sparse storage.

This hook is not used by [`numeric_average`](@ref), which consumes the lazy assembly, or by
time-dependent conversion, which returns the backend's native time-dependent operator.
"""
function numeric_materialize end

"""
    numeric_expect(be, numop, state)

Expectation value `⟨state| numop |state⟩` (a `ComplexF64`), or a `Vector{ComplexF64}` when
`state` is a vector of states.
"""
function numeric_expect end

"""
    numeric_backend(target) -> Union{NumericBackend, Nothing}

Return the numeric backend owning a state or basis `target`, or `nothing` if `target` does
not belong to any loaded backend. Third-party backends implement this hook for their state
and basis types to support [`numeric_average`](@ref) and 2-argument [`to_numeric`](@ref)`(op, target)`.
"""
numeric_backend(::Any) = nothing

"""
    numeric_basis(target)

Return the backend basis or dimensions carried by a state or basis `target`. Third-party
backends implement this together with [`numeric_backend`](@ref) for state- and basis-based
numeric conversion.
"""
numeric_basis(s::Union{StateVector, AbstractOperator}) = basis(s)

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

"""Create a fresh eager zero operator for streaming indexed assembly."""
function numeric_zero end

"""
    numeric_add_term!(be::NumericBackend, basis, accumulator, coefficient::ComplexF64, factors)

Accumulate `coefficient * prod(factors)` into `accumulator` in place during eager indexed-sum
conversion, where `factors` are already embedded on `basis` and not retained across summands.
"""
numeric_add_term!(be::NumericBackend, basis, accumulator, coefficient::ComplexF64, factors) = throw(
    ArgumentError(
        "eager indexed sums are not implemented for $(typeof(be)); " *
            "define `numeric_zero` and `numeric_add_term!(be, basis, acc, coeff, factors)`",
    ),
)

function numeric_expim(matrix::Matrix{ComplexF64})
    # Accept only round-off asymmetry (backward-error scale n·eps) and use the nearest
    # Hermitian matrix, so the dropped anti-Hermitian part never exceeds round-off.
    isapprox(matrix, matrix'; rtol = size(matrix, 1) * eps()) || return exp(im * matrix)
    return cis(LinearAlgebra.Hermitian((matrix + matrix') / 2))
end
