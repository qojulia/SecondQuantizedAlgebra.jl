const QuantumState = Union{StateVector, AbstractOperator}

"""
    to_numeric(op, h::HilbertSpace, dims; backend, parameter, time_parameter, operators, adjoint_ops, op_type, default_time_dependence, sites)
    to_numeric(op, h::HilbertSpace; backend, kwargs...)
    to_numeric(op, basis; kwargs...)
    to_numeric(op, state; kwargs...)
    to_numeric(op, basis_or_state, operators)
    to_numeric(ops::AbstractVector, args...; kwargs...)

Matrix of an operator expression on a truncated basis, for a numerical backend.

The first form builds the basis from the symbolic space `h` and works with every backend.
`dims` holds one entry per factor: the photon cutoff for a mode, so `5` gives six states,
and the spin length for a spin. The backend is `QuantumOpticsBackend()` or
`QuantumToolboxBackend()`, and may be left out when only one of the two packages is loaded.
The other forms take a basis of the backend, or a state whose basis is used; QuantumToolbox
also accepts its own dimension tuple, which counts states rather than photons. The third
argument `operators` replaces operators by given matrices, as the keyword does with
`adjoint_ops = false`. A vector of expressions gives a vector of matrices.

With either `QuantumOpticsBackend()` or `QuantumToolboxBackend()`, omit `dims` when
`h` is an `NLevelSpace`, a `PauliSpace`, or a product of these spaces. N-level counts
come from the space, and Pauli spaces have two states.
The complete supplied space determines the layout, including factors absent from `op`.
Fock and phase spaces require an explicit cutoff, and spin spaces a spin length.

For a bound sum over a single symbolic subsystem, a range of `N` sites is mapped
onto all `N` factors of the numeric basis. Ambiguous layouts require an explicit
`sites` mapping. Eager static sums accumulate one summand at a time; lazy and
native time-dependent results may retain multiple operators.

Keywords:

- `default_time_dependence = true`: with QuantumToolbox, unspecified scalar parameters
  become callbacks `p[x](t)`. Set to `false` for numeric dictionary entries `p[x]`.
  Explicit `parameter` and `time_parameter` mappings take precedence. This keyword
  is accepted by both Hilbert-space forms and has no effect with QuantumOptics.
- `parameter`: values of the symbolic parameters. A coefficient that does not reduce to a
  number throws an `ArgumentError` with QuantumOptics. QuantumToolbox automatically
  looks up unspecified scalar parameters in `p`, following `default_time_dependence`.
- `time_parameter`: values that depend on time, as functions `t -> value` or numbers; the
  time variable itself is given as `t => identity`. A non-empty `time_parameter` makes the
  result time dependent, a `TimeDependentSum` for QuantumOptics and a `QobjEvo` for
  QuantumToolbox. With QuantumToolbox, a function `(p, t) -> value` of the solver parameters
  `p` makes the `QobjEvo` differentiable in `p`, for optimal control, and may be mixed with
  the other entries.
- `operators`: matrices on the full basis to use for given operators in place of the
  standard ones.
- `adjoint_ops = true`: also replace the adjoint of each operator in `operators` by the
  adjoint matrix.
- `op_type`: the default gives a sparse matrix. `identity` keeps the backend's lazy
  representation, which saves memory on large product spaces, and another function, such as
  `dense` or `QuantumToolbox.to_dense`, is applied to the result. A time-dependent result is
  always the backend's time-dependent operator, so only the default and `identity` are
  accepted.
- `sites`: dictionary mapping a symbolic subsystem slot (`Int`) to the numeric basis slots
  (`Vector{Int}`) used when unrolling bound [`Σ`](@ref) sums.

Static formal operator functions are evaluated directly on the chosen finite basis.
Their complete arguments are materialized before the matrix function is applied.
Parameters inside matrix-function arguments must be replaced by static values via
`parameter` before evaluation. Scalar coefficients outside matrix functions may use
`time_parameter`, as in `x * cos(A)`: `cos(A)` is evaluated once and its coefficient
is updated during the solve. Outer sums, ordered products, scalar prefactors,
and nested functions are preserved without an implicit symbolic Taylor expansion.
The finite basis is a numerical truncation; increasing a bosonic cutoff can change
the result. Use [`taylor`](@ref) for a symbolic polynomial approximation.
Polynomial sums inside formal arguments are accumulated before applying the function.
Positional operator dictionaries also support formal expressions, with
`adjoint_ops = false` as for polynomial expressions. [`average`](@ref), [`numeric_average`](@ref), `expect`, and
formal superoperator conversion still require explicit polynomial lowering.

# Examples

Finite spaces support the same shorthand with both backends:

```julia
import QuantumOpticsBase
import QuantumToolbox

atom = NLevelSpace(:atom, 2)
P = Transition(atom, :P, 2, 2)
for backend in (QuantumOpticsBackend(), QuantumToolboxBackend())
    @assert to_numeric(P, atom; backend) ≈ to_numeric(P, atom, 2; backend)
end

@variables λ
Hp = to_numeric(λ * cos(P), atom;
    backend = QuantumToolboxBackend(), default_time_dependence = false)
Hp(Dict(λ => 0.5), 0.7) # numeric p[λ]; the default instead uses p[λ](t)
```

Spaces needing a truncation use explicit dimensions:

```jldoctest
julia> using QuantumOpticsBase

julia> h = FockSpace(:cavity) ⊗ NLevelSpace(:atom, 2);

julia> @qnumbers a::Destroy(h, 1) σ::Transition(h, 1, 2, 2);

julia> @variables g;

julia> Hn = to_numeric(g * (a' * σ + σ' * a), h, (5, 2); backend = QuantumOpticsBackend(), parameter = Dict(g => 0.1));

julia> size(Hn)
(12, 12)
```

See also [`numeric_average`](@ref), [`QuantumOpticsBackend`](@ref), [`QuantumToolboxBackend`](@ref).
"""
function to_numeric end

to_numeric(op, h::HilbertSpace; backend::NumericBackend = default_backend(), kwargs...) =
    to_numeric(op, h, implicit_dimensions(h); backend, kwargs...)

to_numeric(ops::AbstractVector, h::HilbertSpace; backend::NumericBackend = default_backend(), kwargs...) =
    to_numeric(ops, h, implicit_dimensions(h); backend, kwargs...)

to_numeric(op::Op, b::Basis, d::AbstractDict{<:QSym} = NO_SUBS) =
    numeric_materialize(QuantumOpticsBackend(), numeric_leaf(op, NumericContext(QuantumOpticsBackend(), b, d)), EagerOperator())
to_numeric(op::Op, b::CompositeBasis, d::AbstractDict{<:QSym} = NO_SUBS) =
    static_operator(to_qadd(op), NumericContext(QuantumOpticsBackend(), b, d), EagerOperator())

to_numeric(q::QAdd, b::Basis, d::AbstractDict{<:QSym} = NO_SUBS) =
    static_operator(q, NumericContext(QuantumOpticsBackend(), b, d), EagerOperator())

to_numeric(x::Number, b::Basis, ::AbstractDict{<:QSym} = NO_SUBS) =
    numeric_materialize(QuantumOpticsBackend(), to_complex(x) * numeric_identity(QuantumOpticsBackend(), b), EagerOperator())

function to_numeric(
        op::QField, b::Basis;
        parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        sites::AbstractDict = EMPTY_SITES,
    )
    return to_numeric_kw(QuantumOpticsBackend(), op, b; parameter, time_parameter, operators, adjoint_ops, op_type, sites)
end

function to_numeric(
        x::Union{Number, SymbolicUtils.BasicSymbolic}, b::Basis;
        parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        sites::AbstractDict = EMPTY_SITES,
    )
    return to_numeric_kw(QuantumOpticsBackend(), x, b; parameter, time_parameter, operators, adjoint_ops, op_type, sites)
end

function to_numeric(
        op, h::H, dims;
        backend::B = default_backend(),
        parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        default_time_dependence::Bool = true,
        sites::AbstractDict = EMPTY_SITES,
    ) where {H <: HilbertSpace, B <: NumericBackend}
    b = numeric_basis(backend, h, dims)
    return to_numeric_kw(
        backend, op, b; parameter, time_parameter, operators, adjoint_ops, op_type,
        default_time_dependence, sites,
    )
end

to_numeric(ops::AbstractVector{T}, h::H, dims; backend::B = default_backend(), kwargs...) where {T, H <: HilbertSpace, B <: NumericBackend} =
    [to_numeric(op, h, dims; backend, kwargs...) for op in ops]

@noinline unsupported_numeric_target_error(fn::Symbol, target) = throw(
    ArgumentError(
        "$fn: unsupported target of type $(typeof(target)); " *
            "pass a loaded backend basis or state, or `(h::HilbertSpace, dims; backend)`",
    ),
)

function to_numeric(
        op, target;
        parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        default_time_dependence::Bool = true,
        sites::AbstractDict = EMPTY_SITES,
    )
    be = numeric_backend(target)
    be === nothing && unsupported_numeric_target_error(:to_numeric, target)
    b = numeric_basis(target)
    return to_numeric_kw(
        be, op, b; parameter, time_parameter, operators, adjoint_ops, op_type,
        default_time_dependence, sites,
    )
end
to_numeric(ops::AbstractVector, target; kwargs...) = [to_numeric(op, target; kwargs...) for op in ops]

to_numeric(op::QField, state::QuantumState, d::AbstractDict{<:QSym}) =
    to_numeric(op, numeric_basis(state), d)

"""
    numeric_average(x, state[, operators])
    numeric_average(x, states::AbstractVector[, operators])

Expectation value of an operator expression or of an expression of averages in a numerical state.

`x` is either an operator expression or a result of [`average`](@ref), with every parameter
already replaced by a number. The state is a ket or a density matrix of the backend, and its
basis fixes the truncation; a vector of states gives a vector of values. `operators` maps
operators to the matrices to use in place of the standard ones.

# Examples
```jldoctest
julia> using QuantumOpticsBase

julia> a = Destroy(FockSpace(:cavity), :a);

julia> ψ = coherentstate(FockBasis(20), 0.5);

julia> numeric_average(a' * a, ψ) ≈ 0.25
true

julia> numeric_average(average(a) + average(a'), ψ) ≈ 1
true
```

See also [`expect`](@ref expect(::QField, ::Any)), [`to_numeric`](@ref), [`average`](@ref).
"""
function numeric_average end

numeric_average(op, state, d::AbstractDict{<:QSym} = NO_SUBS) =
    numeric_average_impl(op, state, d)
function numeric_average(op, states::AbstractVector, d::AbstractDict{<:QSym} = NO_SUBS)
    isempty(states) && throw(ArgumentError("numeric_average: states vector is empty"))
    return numeric_average_vec(op, states, d)
end

function state_context(state, d::AbstractDict{<:QSym})
    be = numeric_backend(state)
    be === nothing && unsupported_numeric_target_error(:numeric_average, state)
    return NumericContext(be, numeric_basis(state), d)
end

function numeric_average_impl(op::QField, state, d::AbstractDict{<:QSym})
    ctx = state_context(state, d)
    return numeric_expect(ctx.backend, to_numeric_lazy(op, ctx), state)
end
numeric_average_impl(x::Number, ::Any, ::AbstractDict{<:QSym}) = to_complex(x)
numeric_average_impl(x::Num, state, d::AbstractDict{<:QSym}) =
    numeric_average_impl(SymbolicUtils.unwrap(x), state, d)

function numeric_average_impl(avg::RawExpression, state, d::AbstractDict{<:QSym})
    if SymbolicUtils.hasmetadata(avg, AverageOperator) ||
            (SymbolicUtils.iscall(avg) && SymbolicUtils.operation(avg) isa AvgFunc) ||
            is_indexed_sum(avg)
        return with_operand(q -> to_complex(numeric_average_impl(q, state, d)), undo_average(avg))::Union{Float64, ComplexF64}
    end
    avg === Symbolics.IM && return ComplexF64(im)
    if SymbolicUtils.isconst(avg)
        v = avg.val
        v isa Union{Op, QAdd} &&
            return with_operand(q -> to_complex(numeric_average_impl(q, state, d)), v)::Union{Float64, ComplexF64}
        return to_complex(avg)
    end
    SymbolicUtils.iscall(avg) || throw(ArgumentError("numeric_average not implemented for $(typeof(avg))"))
    f, args = SymbolicUtils.operation(avg), SymbolicUtils.arguments(avg)
    f === (^) && return to_complex(numeric_average_impl(args[1], state, d))^to_complex(args[2])
    f === (+) && return fold_averages(+, zero(ComplexF64), args, state, d)
    f === (*) && return fold_averages(*, one(ComplexF64), args, state, d)
    f === expim && return exp(im * to_complex(numeric_average_impl(only(args), state, d)))
    throw(ArgumentError("numeric_average not implemented for operation $f"))
end

function fold_averages(op::F, r::ComplexF64, args, state, d::AbstractDict{<:QSym}) where {F}
    for a in args
        r = op(r, to_complex(numeric_average_impl(a, state, d)))
    end
    return r
end

function numeric_average_vec(op::QField, states, d::AbstractDict{<:QSym})
    ctx = state_context(first(states), d)
    return numeric_expect(ctx.backend, to_numeric_lazy(op, ctx), states)
end
numeric_average_vec(op, states, d::AbstractDict{<:QSym}) =
    [numeric_average(op, ψ, d) for ψ in states]

"""
    expect(op, state[, operators])

Expectation value of an operator expression, the same as [`numeric_average`](@ref).

The name matches `expect` of QuantumOptics.jl and QuantumToolbox.jl. Unlike
`numeric_average`, it does not accept expressions of averages.

# Examples
```jldoctest
julia> using QuantumOpticsBase

julia> a = Destroy(FockSpace(:cavity), :a);

julia> expect(a' * a, fockstate(FockBasis(5), 2)) ≈ 2
true
```

See also [`numeric_average`](@ref).
"""
expect(op::QField, state, d::AbstractDict{<:QSym} = NO_SUBS) = numeric_average(op, state, d)
