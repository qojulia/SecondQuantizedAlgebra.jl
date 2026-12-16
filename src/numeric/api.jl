"""
    to_numeric(op, h::HilbertSpace, dims; backend, parameter, time_parameter, operators, adjoint_ops, op_type, default_time_dependence, sites)
    to_numeric(op, h::HilbertSpace; backend, kwargs...)
    to_numeric(op::QField, backend::QuantumToolboxBackend; kwargs...)
    to_numeric(op, basis_or_state; kwargs...)
    to_numeric(op, basis_or_state, operators)
    to_numeric(ops::AbstractVector, h_or_target[, dims]; kwargs...)

Convert an operator expression or superoperator map to a numerical backend operator.

`h` and `dims` build the basis on any backend (photon cutoff `N` for `FockSpace`/`PhaseSpace`,
spin length `s` for `SpinSpace`; omit `dims` for `NLevelSpace`, `PauliSpace`, and their
products). Passing a backend basis or state selects the backend automatically; the positional
`operators` form uses `adjoint_ops = false`. Formal operator functions (`sin`, `cos`, `expim`)
are evaluated directly as matrix functions on static arguments, with optional time-dependent
outer prefactors. [`SuperOperator`](@ref) and [`Lindbladian`](@ref) maps convert to
superoperators (indexed maps require explicit `sites` and must be static).

Keywords:

- `backend`: [`QuantumOpticsBackend`](@ref)`()`, [`QuantumToolboxBackend`](@ref)`()`, or a
  custom [`NumericBackend`](@ref) (optional when one bundled backend is loaded).
- `parameter`: static scalar or operator substitutions.
- `time_parameter`: time-dependent coefficients (`t -> value`, `(p, t) -> value` where
  supported, or numbers; pass `t => identity` for time itself).
- `default_time_dependence = true`: controls automatic solver-parameter callbacks on
  [`QuantumToolboxBackend`](@ref) (ignored elsewhere).
- `operators`: dictionary mapping operators to full-basis replacement matrices.
- `adjoint_ops = true`: also substitute the adjoint of each key in `operators`.
- `op_type`: sparse eager operator by default, `identity` for the backend's lazy form, or a
  conversion function (such as `dense`) applied to the eager result.
- `sites`: maps each symbolic subsystem slot (`Int`) to its numeric slots (`Vector{Int}`)
  for bound [`Σ`](@ref) sums (inferred automatically for unambiguous single-space sums).

# Examples
```jldoctest
julia> using QuantumOpticsBase

julia> h = FockSpace(:cavity) ⊗ NLevelSpace(:atom, 2);

julia> @qnumbers a::Destroy(h, 1) σ::Transition(h, 1, 2, 2);

julia> @variables g;

julia> Hn = to_numeric(g * (a' * σ + σ' * a), h, (5, 2); backend = QuantumOpticsBackend(), parameter = Dict(g => 0.1));

julia> size(Hn)
(12, 12)
```

See also [`to_numeric_master`](@ref), [`numeric_average`](@ref), [`QuantumOpticsBackend`](@ref), [`QuantumToolboxBackend`](@ref).
"""
function to_numeric end

to_numeric(op, h::HilbertSpace; backend::NumericBackend = default_backend(), kwargs...) =
    to_numeric(op, h, implicit_dimensions(h); backend, kwargs...)

function to_numeric(
        op, h::H, dims;
        backend::B = default_backend(),
        parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        default_time_dependence::Bool = true,
        sites::AbstractDict = EMPTY_SITES,
    ) where {H <: HilbertSpace, B <: NumericBackend}
    if op isa AbstractVector
        return [
            to_numeric(
                x, h, dims; backend, parameter, time_parameter, operators, adjoint_ops, op_type,
                default_time_dependence, sites,
            ) for x in op
        ]
    end
    h isa ProductSpace && check_product_dims(h, dims)
    b = numeric_basis(backend, h, dims)
    return to_numeric_kw(
        backend, op, b; parameter, time_parameter, operators, adjoint_ops, op_type,
        default_time_dependence, sites,
    )
end

# Zero-kwarg fast paths for QuantumInterface bases (resolves backend via `numeric_backend`).
function to_numeric(op::Op, b::Basis)
    be = numeric_backend(b)
    return numeric_wrap(be, b, single_op_sparse(op, NumericContext(be, b, NO_SUBS)))
end
function to_numeric(q::QAdd, b::Basis)
    be = numeric_backend(b)
    auto_time_parameters(be) && return to_numeric_kw(
        be, q, b; parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
    )
    return static_operator(q, NumericContext(be, b, NO_SUBS), EagerOperator())
end

function to_numeric(
        op, target;
        parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        default_time_dependence::Bool = true,
        sites::AbstractDict = EMPTY_SITES,
    )
    if op isa AbstractVector
        return [
            to_numeric(
                x, target; parameter, time_parameter, operators, adjoint_ops, op_type,
                default_time_dependence, sites,
            ) for x in op
        ]
    end
    be = numeric_backend(target)
    b = numeric_basis(target)
    return to_numeric_kw(
        be, op, b; parameter, time_parameter, operators, adjoint_ops, op_type,
        default_time_dependence, sites,
    )
end

function to_numeric(op, target, d::AbstractDict{<:QSym})
    be = numeric_backend(target)
    b = numeric_basis(target)
    return to_numeric_kw(
        be, op, b; parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = d, adjoint_ops = false, op_type = EagerOperator(),
    )
end

"""
    to_numeric(expr, target, sites::AbstractDict{Int, Vector{Int}}; parameter, time_parameter, operators, op_type, default_time_dependence)
    to_numeric(expr, target, sites::AbstractDict{Int, Vector{Int}}[, operators[, parameter]]; kwargs...)

Matrix of an expression or map with sums over indices, on a basis with one factor per site.

Each sum is written out over the sites. `sites` maps the position of each subsystem in the
symbolic space to the positions of its copies in `target`; a subsystem without an index has a
single copy. Pairs of indices that must differ skip their coinciding sites. `parameter`
gives the values of all parameters. A site-dependent parameter ``g_i`` is keyed by site, with
the value of ``g_1`` under `substitute(g, Dict(index_sym(i) => 1))`. `operators` maps
operators to full-basis matrices with `adjoint_ops = false` (adjoints are not inferred
automatically). Pass `sites` as a keyword argument (`to_numeric(expr, h, dims; sites)`) when
converting from a `HilbertSpace`.

# Examples
```jldoctest
julia> using QuantumOpticsBase

julia> h = FockSpace(:cavity) ⊗ NLevelSpace(:atom, 2);

julia> a = Destroy(h, :a, 1); i = Index(h, :i, 2, 2);

julia> σ(k, l) = IndexedOperator(Transition(h, :σ, k, l, 2), i);

julia> g = IndexedVariable(:g, i); H = Σ(g * (a' * σ(1, 2) + a * σ(2, 1)), i);

julia> b = FockBasis(3) ⊗ NLevelBasis(2) ⊗ NLevelBasis(2);

julia> gs = Dict(substitute(g, Dict(index_sym(i) => k)) => 0.1k for k in 1:2);

julia> size(to_numeric(H, b, Dict(1 => [1], 2 => [2, 3]); parameter = gs))
(16, 16)
```

See also [`Σ`](@ref), [`index_sym`](@ref).
"""
function to_numeric(
        op, target,
        sites::AbstractDict{Int, Vector{Int}},
        d::AbstractDict{<:QSym} = NO_SUBS,
        scalar_subs::AbstractDict = NO_SCALAR_SUBS;
        operators::AbstractDict{<:QSym} = d,
        parameter::AbstractDict = scalar_subs,
        time_parameter = NO_TIME_PARAMETER, op_type = EagerOperator(),
        default_time_dependence::Bool = true,
    )
    be = numeric_backend(target)
    b = numeric_basis(target)
    return to_numeric_kw(
        be, op, b; parameter, time_parameter, operators, adjoint_ops = false, op_type,
        default_time_dependence, sites,
    )
end

# Disambiguate `(Any, HilbertSpace, Any)` against positional operator/sites dicts.
to_numeric(op, ::HilbertSpace, ::AbstractDict{<:QSym}; kwargs...) = throw(
    ArgumentError("pass dimensions before `operators`, or use `to_numeric(op, h, dims; operators = ...)`"),
)
to_numeric(op, ::HilbertSpace, ::AbstractDict{Int, Vector{Int}}; kwargs...) = throw(
    ArgumentError("pass dimensions before `sites`, or use `to_numeric(op, h, dims; sites = ...)`"),
)

function inferred_site_count(index::Index, rules::SubstitutionRules)
    value = try
        to_complex(apply_parameter(index_range(index), rules))
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("dimension inference needs static integer index ranges; supply `parameter` or explicit dimensions"))
    end
    if !iszero(imag(value)) || !isinteger(real(value)) || !(0 < real(value) <= typemax(Int))
        throw(ArgumentError("dimension inference needs positive integer index ranges; supply explicit dimensions"))
    end
    return Int(real(value))
end

function inferred_layout!(
        dimensions::Dict{Int, Int}, counts::Dict{Int, Int}, unindexed::Set{Int},
        q::QAdd, rules::SubstitutionRules,
    )
    for index in q.indices
        slot = Int(index.space_index)
        count = inferred_site_count(index, rules)
        get(counts, slot, count) == count || throw(ArgumentError("conflicting indexed ranges; supply explicit dimensions and sites"))
        counts[slot] = count
    end
    for op in get_operators(q)
        slot = Int(op.space_index)
        dimension = if is_transition(op)
            Int(op.nlev)
        elseif is_pauli(op)
            2
        else
            throw(ArgumentError("cannot infer the dimension of `$op`; supply an explicit basis, bosonic cutoff, or spin length"))
        end
        get(dimensions, slot, dimension) == dimension || throw(ArgumentError("conflicting subsystem dimensions; supply an explicit basis"))
        dimensions[slot] = dimension
        if has_index(op.index)
            if iszero(index_slot(op.index)) && !(op.index in q.indices)
                throw(ArgumentError("cannot infer a layout for a free index; bind it with Σ or supply explicit dimensions and sites"))
            end
            count = inferred_site_count(op.index, rules)
            get(counts, slot, count) == count || throw(ArgumentError("conflicting indexed ranges; supply explicit dimensions and sites"))
            counts[slot] = count
            index_slot(op.index) <= count || throw(ArgumentError("indexed site exceeds its range"))
        else
            push!(unindexed, slot)
        end
    end
    return nothing
end

function inferred_layout!(
        dimensions::Dict{Int, Int}, counts::Dict{Int, Int}, unindexed::Set{Int},
        q::QExpr, rules::SubstitutionRules,
    )
    for arg in q.args
        inferred_layout!(dimensions, counts, unindexed, arg, rules)
    end
    return nothing
end

function inferred_layout(op::QField, rules::SubstitutionRules)
    dimensions, counts, unindexed = Dict{Int, Int}(), Dict{Int, Int}(), Set{Int}()
    q = op isa QSym ? to_qadd(op) : op
    inferred_layout!(dimensions, counts, unindexed, q, rules)
    isempty(dimensions) && throw(ArgumentError("no operator dimensions remain to infer; supply an explicit basis"))
    slots = sort!(collect(keys(dimensions)))
    slots == collect(1:last(slots)) || throw(ArgumentError("missing subsystem dimensions; supply an explicit basis"))
    dims, sites = Int[], Dict{Int, Vector{Int}}()
    for slot in slots
        count = get(counts, slot, 1)
        slot in unindexed && count > 1 && throw(ArgumentError("ambiguous indexed and unindexed subsystem; supply explicit dimensions and sites"))
        sites[slot] = collect((length(dims) + 1):(length(dims) + count))
        append!(dims, fill(dimensions[slot], count))
    end
    return (length(dims) == 1 ? only(dims) : Tuple(dims)), sites
end

function to_numeric(
        op::QField, backend::QuantumToolboxBackend;
        parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        default_time_dependence::Bool = true,
    )
    rules = expand_parameter(parameter)
    dims, sites = inferred_layout(op, rules)
    return to_numeric_kw(
        backend, op, dims; parameter, time_parameter, operators, adjoint_ops, op_type,
        default_time_dependence, sites,
    )
end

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
numeric_average(op, state::AbstractVector{<:Number}, d::AbstractDict{<:QSym} = NO_SUBS) =
    numeric_average_impl(op, state, d)
function numeric_average(op, states::AbstractVector, d::AbstractDict{<:QSym} = NO_SUBS)
    isempty(states) && throw(ArgumentError("numeric_average: states vector is empty"))
    return numeric_average_vec(op, states, d)
end

function state_context(state, d::AbstractDict{<:QSym})
    be = numeric_backend(state)
    b = numeric_basis(state)
    return NumericContext(be, b, numeric_operator_dict(be, b, d, false))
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
