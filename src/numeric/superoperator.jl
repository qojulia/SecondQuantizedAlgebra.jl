const SandwichTerm{A} = Tuple{ComplexF64, Vector{Op{A}}, Vector{Op{A}}}

const NumericMap = Union{SuperOperator, Lindbladian{<:QAdd}}
const FormalMap = Union{SuperExpr, Lindbladian{<:QExpr}}

@noinline formal_map_numeric_error() = throw(
    ArgumentError(
        "direct numeric conversion of maps with formal operator functions is not " *
            "implemented; call `taylor(X, 0:n)` first",
    ),
)

@noinline indexed_map_error() = throw(
    ArgumentError(
        "the map carries bound summation indices; convert it with the indexed form " *
            "`to_numeric(S, basis_or_dims, sites)`",
    ),
)

@noinline map_average_error() = throw(
    ArgumentError(
        "a superoperator has no expectation value; average the Heisenberg drift " *
            "`transpose(L)(A)` instead",
    ),
)

const SideKey{A} = Tuple{Vector{Op{A}}, Vector{Int}}
const EMPTY_SLOTS = Int[]
side_key(ops::Vector{Op{A}}, ctx::NumericContext) where {A} =
    isempty(ctx.sites) ? (ops, EMPTY_SLOTS) : (ops, Int[resolve_slot(o, ctx.sites) for o in ops])

function side_matrix(
        ops::Vector{Op{A}}, ctx::NumericContext, dims,
        cache::Dict{SideKey{A}, SparseMat},
        leaf_cache::Dict{Tuple{Op{A}, Int}, SparseMat},
    ) where {A}
    return get!(cache, side_key(ops, ctx)) do
        op_product_matrix(ops, ctx, dims, leaf_cache)
    end
end

function sandwich_matrix(
        left::Vector{Op{A}}, right::Vector{Op{A}}, ctx::NumericContext, dims,
        cache::Dict{SideKey{A}, SparseMat},
        leaf_cache::Dict{Tuple{Op{A}, Int}, SparseMat},
    ) where {A}
    l = side_matrix(left, ctx, dims, cache, leaf_cache)
    r = side_matrix(right, ctx, dims, cache, leaf_cache)
    return kron(transpose(r), l)
end

function append_scaled_sandwich!(
        rows::Vector{Int}, cols::Vector{Int}, vals::Vector{ComplexF64},
        c::ComplexF64, left::SparseMat, right::SparseMat,
    )
    n = size(left, 1)
    rvl, nzl = rowvals(left), nonzeros(left)
    rvr, nzr = rowvals(right), nonzeros(right)
    for jr in axes(right, 2), kr in nzrange(right, jr)
        row0, col0, cr = (jr - 1) * n, (rvr[kr] - 1) * n, c * nzr[kr]
        for jl in axes(left, 2), kl in nzrange(left, jl)
            push!(rows, row0 + rvl[kl])
            push!(cols, col0 + jl)
            push!(vals, cr * nzl[kl])
        end
    end
    return rows
end

"""
    eager_superoperator(terms, ctx)

Superoperator `Σ c * (Rᵀ ⊗ L)`. A single term is a plain Kronecker product; several are written
straight into the triplets, without building each product.
"""
function eager_superoperator(terms::Vector{SandwichTerm{A}}, ctx::NumericContext) where {A}
    dims = subbasis_dims(ctx.backend, ctx.basis)
    n = prod(dims)^2
    cache = Dict{SideKey{A}, SparseMat}()
    leaf_cache = Dict{Tuple{Op{A}, Int}, SparseMat}()
    if length(terms) == 1
        m = weighted_sum(terms, n) do (_, left, right)
            sandwich_matrix(left, right, ctx, dims, cache, leaf_cache)
        end
        return numeric_wrap_superoperator(ctx.backend, ctx.basis, m)
    end
    rows, cols, vals = Int[], Int[], ComplexF64[]
    for (c, left, right) in terms
        iszero(c) && continue
        l = side_matrix(left, ctx, dims, cache, leaf_cache)
        r = side_matrix(right, ctx, dims, cache, leaf_cache)
        append_scaled_sandwich!(rows, cols, vals, c, l, r)
    end
    return numeric_wrap_superoperator(ctx.backend, ctx.basis, sparse(rows, cols, vals, n, n))
end

sandwich_terms(S::SuperOperator{A}) where {A} =
    SandwichTerm{A}[(to_complex(c), t.left, t.right) for (t, c) in S.arguments]

apply_parameter(S::SuperOperator, r::SubstitutionRules) = substitute_with(S, r)
apply_parameter(L::Lindbladian{<:QAdd}, r::SubstitutionRules) = apply_parameter(SuperOperator(L), r)
apply_parameter(X::FormalMap, ::SubstitutionRules) = X

function unrolled_sandwiches(S::SuperOperator{A}, sites::Dict{Int, Vector{Int}}, scalar_subs::Union{AbstractDict, ScalarSubstitutionRules}) where {A}
    terms = SandwichTerm{A}[]
    foreach_unrolled(S, sites, split_scalar_subs(scalar_subs)) do t, c, sub_op
        push!(terms, (to_complex(c), relabel(t.left, sub_op), relabel(t.right, sub_op)))
    end
    return terms
end

function to_numeric_translated(S::SuperOperator, ctx::NumericContext, parameter, time_parameter, op_type)
    isempty(ctx.sites) || validate_sites(ctx.backend, ctx.basis, ctx.sites)
    if !isempty(S.indices)
        isempty(ctx.sites) && indexed_map_error()
        isempty(time_parameter) || throw(
            ArgumentError("time-dependent indexed superoperators are not supported"),
        )
        terms = unrolled_sandwiches(S, ctx.sites, parameter.scalars)
        return apply_op_type(ctx.backend, eager_superoperator(terms, ctx), op_type)
    end
    if isempty(time_parameter)
        return apply_op_type(ctx.backend, eager_superoperator(sandwich_terms(S), ctx), op_type)
    end
    check_td_op_type(op_type)
    return to_numeric_td(S, ctx, time_parameter)
end

to_numeric_translated(::FormalMap, ::NumericContext, parameter, time_parameter, op_type) =
    formal_map_numeric_error()

function to_numeric_td(S::SuperOperator{A}, ctx::NumericContext, time_parameter) where {A}
    dims = subbasis_dims(ctx.backend, ctx.basis)
    cache = Dict{SideKey{A}, SparseMat}()
    leaf_cache = Dict{Tuple{Op{A}, Int}, SparseMat}()
    basevars, valuefuncs, p_aware = time_basis(time_parameter)
    coeffs = TDCoeff[]
    mats = SparseMat[]
    sizehint!(coeffs, length(S.arguments))
    sizehint!(mats, length(S.arguments))
    for (t, c) in S.arguments
        push!(coeffs, td_coeff(to_num(c), basevars, valuefuncs, p_aware))
        push!(mats, sandwich_matrix(t.left, t.right, ctx, dims, cache, leaf_cache))
    end
    if isempty(coeffs)
        push!(coeffs, 0.0im)
        push!(mats, sparse_identity(prod(dims)^2))
    end
    ops = [numeric_wrap_superoperator(ctx.backend, ctx.basis, m) for m in mats]
    return numeric_time_dependent(ctx.backend, ctx.basis, coeffs, ops)
end

numeric_average_impl(::Union{NumericMap, FormalMap}, ::Any, ::AbstractDict{<:QSym}) = map_average_error()
numeric_average_vec(::Union{NumericMap, FormalMap}, ::Any, ::AbstractDict{<:QSym}) = map_average_error()
expect(::Union{NumericMap, FormalMap}, state, d::AbstractDict{<:QSym} = NO_SUBS) = map_average_error()

"""
    to_numeric_master(L::Lindbladian, h, dims; backend, parameter, time_parameter, sites, scalar_subs, tol)

The numerical Hamiltonian and collapse operators of a Lindbladian, as inputs for a
master-equation solver.

Returns `(hamiltonian = H, collapse_operators = c_ops)`, which feed QuantumOptics
`timeevolution.master` and QuantumToolbox `mesolve` without separate rates. `backend`,
`parameter`, `time_parameter` and `sites` work as for [`to_numeric`](@ref), except that
bound sums always require an explicit `sites` mapping and formal operator functions must be
lowered with [`taylor`](@ref) first. `scalar_subs` resolves coefficients of unrolled
indices, such as `g(k)`. A single channel `γ 𝒟[J]` gives `√γ J`. The rate matrix of every
block of correlated channels is diagonalized, `c_k = √λ_k Σ_m U[m, k] M_m`, where `M_m` are
the operator monomials of the jumps.

The generator must be physical: the rate matrices must be Hermitian and positive
semidefinite and `H` Hermitian, or the conversion throws. Eigenvalues with
`|λ| ≤ tol * max|λ|` are set to zero, with `tol = √eps` by default. A time-dependent `H` is
checked at sample times (or symbolically when coefficients take `(p, t)`).

With a `time_parameter`, `H` becomes the backend's time-dependent operator (a
`TimeDependentSum` for QuantumOptics or a `QobjEvo` for QuantumToolbox). A single channel
with a time-dependent rate `γ(t)` gives the collapse operator `√γ(t) J` (supported by
backends implementing [`numeric_scaled_td`](@ref), such as `QuantumToolboxBackend()`); the
rate must stay real and nonnegative during the solve. A correlated block with time-dependent
rates throws, since the eigenvectors of `Γ(t)` move with `t`;
`to_numeric(L, h, dims; time_parameter)` gives the full generator instead (on backends
supporting time-dependent superoperators, such as `QuantumToolboxBackend()`).

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: to_numeric_master

julia> import QuantumToolbox

julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> L = hamiltonian_action(a' * a) + 4 * dissipator(a);

julia> H, c_ops = to_numeric_master(L, h, 4; backend = QuantumToolboxBackend());

julia> only(c_ops) ≈ 2 * to_numeric(a, h, 4; backend = QuantumToolboxBackend())
true
```

See also [`to_numeric`](@ref), [`Lindbladian`](@ref).
"""
function to_numeric_master(
        L::Lindbladian{<:QAdd}, h::HilbertSpace, dims;
        backend::NumericBackend = default_backend(), parameter = NO_PARAMETER,
        time_parameter = NO_TIME_PARAMETER, sites::AbstractDict = EMPTY_SITES,
        scalar_subs::Union{AbstractDict, ScalarSubstitutionRules} = NO_SCALAR_SUBS, tol::Real = sqrt(eps()),
    )
    h isa ProductSpace && check_product_dims(h, dims)
    basis = numeric_basis(backend, h, dims)
    site_map = numeric_sites(sites)
    isempty(site_map) || validate_sites(backend, basis, site_map)
    rules = expand_parameter(parameter)
    tp = normalize_time_parameter(time_parameter)
    ctx = NumericContext(backend, basis, NO_SUBS, site_map)
    coeffs = CoefficientRules(rules, split_scalar_subs(scalar_subs))
    H = master_hamiltonian(L.hamiltonian, ctx, coeffs, tp)
    c_ops = master_collapse_operators(L, ctx, coeffs, tp, tol)
    return (hamiltonian = H, collapse_operators = c_ops)
end

to_numeric_master(::Lindbladian{<:QExpr}, h::HilbertSpace, dims; kwargs...) = formal_map_numeric_error()

struct CoefficientRules{A}
    parameter::SubstitutionRules{A}
    scalars::SplitScalarRules
end

resolve_coefficient(c::CNum, sub_coef::Dict{Index, Index}, r::CoefficientRules) =
    apply_scalar_subs(change_index(c, sub_coef), r.scalars)

@noinline non_hermitian_error() = throw(
    ArgumentError("`to_numeric_master` requires a Hermitian Hamiltonian"),
)

function master_hamiltonian(H::QAdd{A}, ctx::NumericContext, r::CoefficientRules{B}, tp) where {A, B}
    C = Union{A, B}
    H_ = apply_parameter(H, r.parameter)
    terms = unrolled_terms(H_, ctx.sites, r.scalars)
    if !isempty(tp)
        coeffs, mats, p_aware = time_coefficients(sparse_coeff_terms(terms, ctx), tp)
        check_td_hermitian(H_, coeffs, mats, p_aware)
        return time_dependent_operator(coeffs, mats, ctx)
    end
    mat = assemble_op_terms_sparse(OpTerm{C}[(to_complex(c), ops) for (c, ops) in terms], ctx)
    hermitian_matrix(mat) || non_hermitian_error()
    return numeric_wrap(ctx.backend, ctx.basis, mat)
end

const HERMITIAN_SAMPLE_TIMES = (0.0, 0.5772156649, 1.4142135624, 3.1415926536, 7.3890560989)

coefficient_at(c::ComplexF64, ::Float64) = c
coefficient_at(f, t::Float64) = ComplexF64(f(t))

max_magnitude(m::SparseMat) = maximum(abs, nonzeros(m); init = 0.0)
max_magnitude(m::Matrix{ComplexF64}) = maximum(abs, m; init = 0.0)

hermitian_matrix(m, scale::Real) = max_magnitude(m - m') <= sqrt(eps()) * scale
hermitian_matrix(m) = hermitian_matrix(m, max(1.0, max_magnitude(m)))

function check_td_hermitian(H::QAdd, coeffs::Vector{TDCoeff}, mats::Vector{SparseMat}, p_aware::Bool)
    if p_aware
        iszero(simplify(H - adjoint(H))) || non_hermitian_error()
        return nothing
    end
    for t in HERMITIAN_SAMPLE_TIMES
        m = sum(coefficient_at(coeffs[k], t) * mats[k] for k in eachindex(mats))
        hermitian_matrix(m) || non_hermitian_error()
    end
    return nothing
end

const MonomialKey = Vector{NTuple{8, Int}}

monomial_op_key(o::Op, slot::Int) = (
    Int(o.kind.code), Int(o.name_id), Int(o.space_index), slot, Int(o.l1), Int(o.l2), Int(o.g),
    Int(o.nlev),
)

struct MonomialBasis{A}
    index::Dict{MonomialKey, Int}
    ops::Vector{Vector{Op{A}}}
end
MonomialBasis(::Type{A}) where {A} = MonomialBasis(Dict{MonomialKey, Int}(), Vector{Op{A}}[])

function monomial!(basis::MonomialBasis{A}, ops::Vector{Op{A}}, ctx::NumericContext) where {A}
    slots = Int[resolve_slot(o, ctx.sites) for o in ops]
    issorted(slots) && return monomial_index!(basis, ops, slots)
    perm = sortperm(slots)
    return monomial_index!(basis, ops[perm], slots[perm])
end

function monomial_index!(basis::MonomialBasis{A}, ops::Vector{Op{A}}, slots::Vector{Int}) where {A}
    key = MonomialKey([monomial_op_key(o, slot) for (o, slot) in zip(ops, slots)])
    return get!(basis.index, key) do
        push!(basis.ops, ops)
        length(basis.ops)
    end
end

const JumpVector = Dict{Int, ComplexF64}

function unrolled_jump(
        J::QAdd{A}, sub_op::Dict{Index, Index}, sub_coef::Dict{Index, Index}, r::CoefficientRules,
        basis::MonomialBasis{A}, ctx::NumericContext,
    ) where {A}
    u = JumpVector()
    for (t, c) in J.arguments
        m = monomial!(basis, relabel(t.ops, sub_op), ctx)
        u[m] = get(u, m, 0.0im) + to_complex(resolve_coefficient(c, sub_coef, r))
    end
    return u
end

jump_terms(u::JumpVector, basis::MonomialBasis{A}) where {A} =
    OpTerm{A}[(c, basis.ops[m]) for (m, c) in u if !iszero(c)]

@noinline not_psd_error(λ) = throw(
    ArgumentError(
        "`to_numeric_master`: the rate matrix is not positive semidefinite " *
            "(eigenvalue $λ); a solver needs a GKSL generator",
    ),
)

@noinline symbolic_rate_error() = throw(
    ArgumentError(
        "`to_numeric_master`: a rate is symbolic; supply its value via `parameter` " *
            "or `time_parameter`",
    ),
)

@noinline non_hermitian_rates_error() = throw(
    ArgumentError("`to_numeric_master`: the rate matrix is not Hermitian"),
)

@noinline td_block_error() = throw(
    ArgumentError(
        "`to_numeric_master`: correlated channels with time-dependent rates are not " *
            "supported, because the eigenvectors of Γ(t) move with t; convert the generator " *
            "with `to_numeric(L, ...; time_parameter)` and pass the superoperator to `mesolve`",
    ),
)

function master_collapse_operators(
        L::Lindbladian{QAdd{A}}, ctx::NumericContext, r::CoefficientRules{B}, tp, tol::Real,
    ) where {A, B}
    C = Union{A, B}
    check_algebras(C)
    basis = MonomialBasis(C)
    Γ = Dict{Tuple{Int, Int}, ComplexF64}()
    td = Tuple{JumpVector, Complex{Num}}[]
    for (ch, γ) in channels(L)
        jump = apply_parameter(ch.jump, r.parameter)
        partner = is_diagonal(ch) ? jump : apply_parameter(ch.partner, r.parameter)
        for_each_assignment(ch.scope, ch.ne, ctx.sites) do sub_op, sub_coef
            rate = apply_parameter(to_num(change_index(γ, sub_coef)), r.parameter)
            rate = to_num(apply_scalar_subs(to_cnum(rate), r.scalars))
            u = unrolled_jump(jump, sub_op, sub_coef, r, basis, ctx)
            if !coeff_is_const(rate)
                isempty(tp) && symbolic_rate_error()
                is_diagonal(ch) || td_block_error()
                push!(td, (u, rate))
                return nothing
            end
            v = is_diagonal(ch) ? u : unrolled_jump(partner, sub_op, sub_coef, r, basis, ctx)
            γn = to_complex(rate)
            for (m, cu) in u, (n, cv) in v
                Γ[(m, n)] = get(Γ, (m, n), 0.0im) + γn * cu * conj(cv)
            end
            return nothing
        end
    end
    static_terms = Vector{OpTerm{C}}[]
    for block in rate_blocks(length(basis.ops), Γ)
        append_block_terms!(static_terms, block, Γ, basis, tol)
    end
    static_ops = [static_operator(terms, ctx, EagerOperator()) for terms in static_terms]
    td_ops = [td_collapse(jump_terms(u, basis), rate, ctx, tp) for (u, rate) in td]
    return vcat(static_ops, td_ops)
end

function block_root(parent::Vector{Int}, x::Int)
    while parent[x] != x
        x = parent[x]
    end
    return x
end

function rate_blocks(n::Int, Γ::Dict{Tuple{Int, Int}, ComplexF64})
    parent = collect(1:n)
    for ((a, b), γ) in Γ
        iszero(γ) && continue
        ra, rb = block_root(parent, a), block_root(parent, b)
        ra == rb || (parent[ra] = rb)
    end
    groups = Dict{Int, Vector{Int}}()
    for k in 1:n
        push!(get!(groups, block_root(parent, k), Int[]), k)
    end
    blocks = collect(values(groups))
    sort!(blocks; by = first)
    return blocks
end

function append_block_terms!(
        out::Vector{Vector{OpTerm{A}}}, block::Vector{Int}, Γ::Dict{Tuple{Int, Int}, ComplexF64},
        basis::MonomialBasis{A}, tol::Real,
    ) where {A}
    G = ComplexF64[get(Γ, (a, b), 0.0im) for a in block, b in block]
    scale_ = maximum(abs, G; init = 0.0)
    iszero(scale_) && return out
    hermitian_matrix(G, scale_) || non_hermitian_rates_error()
    F = LinearAlgebra.eigen(LinearAlgebra.Hermitian((G + G') / 2))
    cutoff = tol * maximum(abs, F.values)
    for k in eachindex(F.values)
        λ = F.values[k]
        λ < -cutoff && not_psd_error(λ)
        λ <= cutoff && continue
        terms = OpTerm{A}[]
        for (row, m) in enumerate(block)
            w = sqrt(λ) * F.vectors[row, k]
            iszero(w) || push!(terms, (w, basis.ops[m]))
        end
        push!(out, terms)
    end
    return out
end

@noinline td_rate_error(t, r) = throw(
    ArgumentError(
        "`to_numeric_master`: the time-dependent rate is $r at t = $t; a collapse operator " *
            "√γ(t) J needs a real, nonnegative rate",
    ),
)

function collapse_amplitude(r::Number, t)
    tol = sqrt(eps()) * max(1.0, abs(r))
    (abs(imag(r)) <= tol && real(r) >= -tol) || td_rate_error(t, r)
    return sqrt(max(real(r), 0.0))
end

td_collapse(::Vector{<:OpTerm}, ::Complex{Num}, ::NumericContext, ::Tuple{}) = symbolic_rate_error()

function td_collapse(terms::Vector{<:OpTerm}, rate::Complex{Num}, ctx::NumericContext, tp::AbstractDict)
    op = static_operator(terms, ctx, EagerOperator())
    basevars, valuefuncs, p_aware = time_basis(tp)
    check_time_variables(rate, basevars)
    f = compile_coeff(rate, basevars...)
    g = at_time((t, vals) -> collapse_amplitude(f(vals...), t), valuefuncs, p_aware)
    p_aware || foreach(g, HERMITIAN_SAMPLE_TIMES)
    return numeric_scaled_td(ctx.backend, op, g)
end
