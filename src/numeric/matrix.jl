# Built-in single-site sparse leaf matrices and backend-neutral sparse assembly.

const SparseMat = SparseMatrixCSC{ComplexF64, Int}
const NumericFactor = Tuple{Int, SparseMat}
const LazyTerm = Tuple{ComplexF64, Vector{NumericFactor}}

@inline to_sparse_complex(m::SparseMat) = m
@inline to_sparse_complex(m::AbstractMatrix) = SparseMat(sparse(m))

function sparse_identity(n::Int, val::ComplexF64 = 1.0 + 0.0im)
    iszero(val) && return spzeros(ComplexF64, n, n)
    colptr = Vector{Int}(undef, n + 1)
    rowval = Vector{Int}(undef, n)
    nzval = fill(val, n)
    @inbounds for j in 1:n
        colptr[j] = j
        rowval[j] = j
    end
    @inbounds colptr[n + 1] = n + 1
    return SparseMatrixCSC(n, n, colptr, rowval, nzval)
end

function append_scaled!(
        rows::Vector{Int}, cols::Vector{Int}, vals::Vector{ComplexF64},
        c::ComplexF64, m::SparseMat,
    )
    iszero(c) && return rows
    if isempty(rows)
        n = nnz(m)
        sizehint!(rows, n)
        sizehint!(cols, n)
        sizehint!(vals, n)
    end
    rv, nz = rowvals(m), nonzeros(m)
    for j in axes(m, 2), k in nzrange(m, j)
        push!(rows, rv[k])
        push!(cols, j)
        push!(vals, c * nz[k])
    end
    return rows
end

@noinline dim_error(label::String, dim::Int) = throw(ArgumentError("$label dimension must be >= 1, got $dim"))
@noinline transition_range_error(i::Int, j::Int, dim::Int) = throw(
    ArgumentError("transition levels ($i, $j) out of range for dimension $dim"),
)
@noinline pauli_dim_error(dim::Int) = throw(ArgumentError("Pauli operators require dim 2, got $dim"))
@noinline collective_dim_error(dim::Int) = throw(
    ArgumentError(
        "CollectiveTransition requires a many-body basis (such as QuantumOpticsBase.ManyBodyBasis); " *
            "got single-site dimension $dim",
    ),
)
@noinline missing_numeric_op_error(alg::OpAlgebra, op::Op) = throw(
    ArgumentError("no `numeric_operator` method defined for $(typeof(alg)) and kind $(op.kind)"),
)

function sparse_offdiag(dim::Int, up_fn::F1, dn_fn::F2) where {F1, F2}
    dim == 1 && return spzeros(ComplexF64, 1, 1)
    m = 2 * (dim - 1)
    colptr = Vector{Int}(undef, dim + 1)
    rowval = Vector{Int}(undef, m)
    nzval = Vector{ComplexF64}(undef, m)
    @inbounds begin
        colptr[1] = 1
        rowval[1] = 2
        nzval[1] = dn_fn(1)
        pos = 2
        for j in 2:(dim - 1)
            colptr[j] = pos
            rowval[pos] = j - 1
            nzval[pos] = up_fn(j - 1)
            rowval[pos + 1] = j + 1
            nzval[pos + 1] = dn_fn(j)
            pos += 2
        end
        colptr[dim] = pos
        rowval[pos] = dim - 1
        nzval[pos] = up_fn(dim - 1)
        colptr[dim + 1] = pos + 1
    end
    return SparseMatrixCSC(dim, dim, colptr, rowval, nzval)
end

# Canonical 3-arg `numeric_operator(alg, op, dim)` for all built-in algebras.

function numeric_operator(::FockAlgebra, op::Op, dim::Int)
    dim >= 1 || dim_error("Fock", dim)
    dim == 1 && return spzeros(ComplexF64, 1, 1)
    colptr = Vector{Int}(undef, dim + 1)
    rowval = Vector{Int}(undef, dim - 1)
    nzval = Vector{ComplexF64}(undef, dim - 1)
    if op.kind === OP_DESTROY
        @inbounds begin
            colptr[1] = 1
            colptr[2] = 1
            for k in 1:(dim - 1)
                colptr[k + 2] = k + 1
                rowval[k] = k
                nzval[k] = ComplexF64(sqrt(Float64(k)))
            end
        end
        return SparseMatrixCSC(dim, dim, colptr, rowval, nzval)
    end
    @inbounds begin
        for k in 1:(dim - 1)
            colptr[k] = k
            rowval[k] = k + 1
            nzval[k] = ComplexF64(sqrt(Float64(k)))
        end
        colptr[dim] = dim
        colptr[dim + 1] = dim
    end
    return SparseMatrixCSC(dim, dim, colptr, rowval, nzval)
end

function numeric_operator(::PhaseSpaceAlgebra, op::Op, dim::Int)
    dim >= 1 || dim_error("PhaseSpace", dim)
    s = Float64(1 / sqrt(2))
    if op.kind === OP_POSITION
        return sparse_offdiag(dim, k -> ComplexF64(s * sqrt(Float64(k))), k -> ComplexF64(s * sqrt(Float64(k))))
    end
    return sparse_offdiag(dim, k -> ComplexF64(0.0, -s * sqrt(Float64(k))), k -> ComplexF64(0.0, s * sqrt(Float64(k))))
end

function numeric_operator(::TransitionAlgebra, op::Op, dim::Int)
    i, j = Int(op.l1), Int(op.l2)
    (1 <= i <= dim && 1 <= j <= dim) || transition_range_error(i, j, dim)
    colptr = Vector{Int}(undef, dim + 1)
    @inbounds begin
        for k in 1:j
            colptr[k] = 1
        end
        for k in (j + 1):(dim + 1)
            colptr[k] = 2
        end
    end
    return SparseMatrixCSC(dim, dim, colptr, Int[i], ComplexF64[1.0 + 0.0im])
end

function numeric_operator(::PauliAlgebra, op::Op, dim::Int)
    dim == 2 || pauli_dim_error(dim)
    op.l1 == 1 && return SparseMatrixCSC(2, 2, Int[1, 2, 3], Int[2, 1], ComplexF64[1.0, 1.0])
    op.l1 == 2 && return SparseMatrixCSC(2, 2, Int[1, 2, 3], Int[2, 1], ComplexF64[im, -im])
    return SparseMatrixCSC(2, 2, Int[1, 2, 3], Int[1, 2], ComplexF64[1.0, -1.0])
end

function numeric_operator(::SpinAlgebra, op::Op, dim::Int)
    dim >= 1 || dim_error("Spin", dim)
    if op.l1 == 3
        j = (dim - 1) / 2
        colptr = Vector{Int}(undef, dim + 1)
        rowval = Int[]
        nzval = ComplexF64[]
        sizehint!(rowval, dim)
        sizehint!(nzval, dim)
        pos = 1
        @inbounds for k in 1:dim
            colptr[k] = pos
            v = j - (k - 1)
            if !iszero(v)
                push!(rowval, k)
                push!(nzval, ComplexF64(v))
                pos += 1
            end
        end
        @inbounds colptr[dim + 1] = pos
        return SparseMatrixCSC(dim, dim, colptr, rowval, nzval)
    end
    if op.l1 == 1
        return sparse_offdiag(
            dim,
            k -> ComplexF64(0.5 * sqrt(Float64(k * (dim - k)))),
            k -> ComplexF64(0.5 * sqrt(Float64(k * (dim - k)))),
        )
    end
    return sparse_offdiag(
        dim,
        k -> ComplexF64(0.0, -0.5 * sqrt(Float64(k * (dim - k)))),
        k -> ComplexF64(0.0, 0.5 * sqrt(Float64(k * (dim - k)))),
    )
end

numeric_operator(::CollectiveAlgebra, ::Op, dim::Int) = collective_dim_error(dim)
numeric_operator(alg::OpAlgebra, op::Op, ::Int) = missing_numeric_op_error(alg, op)

# Type-stable subbasis access (unrolls heterogeneous tuples like `CompositeBasis.bases`).

@inline subbasis_count(be::NumericBackend, basis) = length(numeric_subbases(be, basis))

@inline subbasis_dims(be::NumericBackend, basis) = extract_subbasis_dims(be, numeric_subbases(be, basis))
@inline extract_subbasis_dims(be::NumericBackend, subs::Tuple) = map(s -> numeric_dim(be, s), subs)
@inline extract_subbasis_dims(be::NumericBackend, subs) = Int[numeric_dim(be, s) for s in subs]

@inline total_dim(be::NumericBackend, basis) = total_dim_subs(be, numeric_subbases(be, basis))
@inline total_dim_subs(be::NumericBackend, subs::Tuple) = prod_range(extract_subbasis_dims(be, subs), 1, length(subs))
@inline function total_dim_subs(be::NumericBackend, subs)
    n = 1
    for s in subs
        n *= numeric_dim(be, s)
    end
    return n
end

@noinline invalid_slot_error(n::Int, slot::Int) = throw(
    ArgumentError("numeric basis has $n subsystem$(n == 1 ? "" : "s"), not slot $slot"),
)

@inline function with_subbasis(f::F, be::NumericBackend, basis, slot::Int) where {F}
    subs = numeric_subbases(be, basis)
    return with_subbasis_elem(f, subs, slot, 1, length(subs))
end

@inline with_subbasis_elem(f::F, ::Tuple{}, slot::Int, k::Int, n::Int) where {F} =
    invalid_slot_error(n, slot)
@inline function with_subbasis_elem(f::F, subs::Tuple, slot::Int, k::Int, n::Int) where {F}
    k == slot && return f(first(subs))
    return with_subbasis_elem(f, Base.tail(subs), slot, k + 1, n)
end
@inline function with_subbasis_elem(f::F, subs, slot::Int, ::Int, n::Int) where {F}
    1 <= slot <= n || invalid_slot_error(n, slot)
    return f(subs[slot])
end

# Direct CSC embedding of `kron(I_left, kron(m, I_right))`.

function prod_range(dims, lo::Int, hi::Int)
    p = 1
    for k in lo:hi
        p *= dims[k]
    end
    return p
end

function embed_identity(left::Int, m::SparseMat, right::Int)
    (left == 1 && right == 1) && return m
    dm = size(m, 1)
    d_inner = dm * right
    N = left * d_inner
    mnnz = nnz(m)
    mnnz == 0 && return spzeros(ComplexF64, N, N)
    tot = left * right * mnnz
    colptr = Vector{Int}(undef, N + 1)
    rowval = Vector{Int}(undef, tot)
    nzval = Vector{ComplexF64}(undef, tot)
    rv, nz = rowvals(m), nonzeros(m)
    pos = 1
    col = 1
    @inbounds for bl in 0:(left - 1)
        row_block = bl * d_inner
        for j in 1:dm
            rng = nzrange(m, j)
            for br in 0:(right - 1)
                colptr[col] = pos
                col += 1
                for k in rng
                    rowval[pos] = row_block + (rv[k] - 1) * right + br + 1
                    nzval[pos] = nz[k]
                    pos += 1
                end
            end
        end
    end
    @inbounds colptr[N + 1] = pos
    return SparseMatrixCSC(N, N, colptr, rowval, nzval)
end

function embed_sparse(::ForwardKron, dims, slot::Int, m::SparseMat)
    n = length(dims)
    n == 1 && return m
    return embed_identity(prod_range(dims, 1, slot - 1), m, prod_range(dims, slot + 1, n))
end

function embed_sparse(::ReverseKron, dims, slot::Int, m::SparseMat)
    n = length(dims)
    n == 1 && return m
    return embed_identity(prod_range(dims, slot + 1, n), m, prod_range(dims, 1, slot - 1))
end

function find_slot_matrix(factors::Vector{NumericFactor}, slot::Int)
    for (s, m) in factors
        s == slot && return m
    end
    return nothing
end

@inline kron_slots(::ForwardKron, n::Int) = 1:n
@inline kron_slots(::ReverseKron, n::Int) = n:-1:1

# Direct Kronecker product when a term has purely local factors on distinct slots,
# collapsing contiguous identity runs into `embed_identity`.
function kron_distinct_slots(order::O, dims, factors::Vector{NumericFactor}) where {O <: Union{ForwardKron, ReverseKron}}
    acc = nothing
    id_run = 1
    for s in kron_slots(order, length(dims))
        m = find_slot_matrix(factors, s)
        if m === nothing
            id_run *= dims[s]
        else
            piece = id_run == 1 ? m : embed_identity(id_run, m, 1)
            acc = acc === nothing ? piece : kron(acc, piece)
            id_run = 1
        end
    end
    acc === nothing && return sparse_identity(id_run)
    return id_run == 1 ? acc : embed_identity(1, acc, id_run)
end

function all_distinct_local(factors::Vector{NumericFactor})
    for i in eachindex(factors)
        si = factors[i][1]
        si > 0 || return false
        for j in 1:(i - 1)
            factors[j][1] == si && return false
        end
    end
    return true
end

function term_sparse_matrix(factors::Vector{NumericFactor}, be::NumericBackend, dims)
    isempty(factors) && return sparse_identity(prod_range(dims, 1, length(dims)))
    if length(factors) == 1
        slot, m = factors[1]
        return slot == 0 ? m : embed_sparse(numeric_kron_order(be), dims, slot, m)
    end
    order = numeric_kron_order(be)
    if all_distinct_local(factors)
        return kron_distinct_slots(order, dims, factors)
    end
    slot1, m1 = factors[1]
    acc = slot1 == 0 ? m1 : embed_sparse(order, dims, slot1, m1)
    for k in 2:length(factors)
        sk, mk = factors[k]
        acc = acc * (sk == 0 ? mk : embed_sparse(order, dims, sk, mk))
    end
    return acc
end

function assemble_sparse(be::NumericBackend, basis, terms::Vector{LazyTerm})
    dims = subbasis_dims(be, basis)
    N = prod_range(dims, 1, length(dims))
    isempty(terms) && return spzeros(ComplexF64, N, N)
    if length(terms) == 1
        c, factors = terms[1]
        iszero(c) && return spzeros(ComplexF64, N, N)
        isempty(factors) && return sparse_identity(N, c)
        m = term_sparse_matrix(factors, be, dims)
        return isone(c) ? m : c * m
    end
    rows, cols, vals = Int[], Int[], ComplexF64[]
    for (c, factors) in terms
        iszero(c) && continue
        append_scaled!(rows, cols, vals, c, term_sparse_matrix(factors, be, dims))
    end
    return sparse(rows, cols, vals, N, N)
end
