# Exact symbolic linear algebra over `ExactScalar`:
# - O(n^3) fraction-free Bareiss elimination (`det`, `lu`, `\`, `inv`)
# - O(n^4) division-free Samuelson-Berkowitz (`charpoly` and non-Bareiss `det` fallback)
# - Exact `rref`, `rank`, `nullspace`
# - Exact Hermitian `ldlt` with 1x1 / 2x2 Bunch-Kaufman pivoting (zero `sqrt`)

"""
    ExactLU

Exact symbolic LU factorization `A[p, :] == L * U` returned by `LinearAlgebra.lu(A)`.

Fields hold the row permutation `p`, unit lower-triangular `L`, upper-triangular `U`, exact
determinant `det`, and `assumed_nonzero` listing any non-constant symbolic pivots assumed
nonzero during elimination. Solve linear systems with `F \\ b` or `F \\ B`.

See also [`ExactLDLT`](@ref), [`rref`](@ref), [`charpoly`](@ref).
"""
struct ExactLU
    L::Matrix{ExactScalar}
    U::Matrix{ExactScalar}
    p::Vector{Int}
    det::ExactScalar
    assumed_nonzero::Vector{ExactScalar}
end

"""
    ExactLDLT

Exact square-root-free Hermitian factorization `A[p, p] == L * D * L'` from `LinearAlgebra.ldlt(A)`.

Fields hold unit lower-triangular `L`, block-diagonal `D` with 1x1 real pivots and 2x2
Hermitian indefinite blocks, permutation `p`, `block_sizes` (`1` or `2`), and
`assumed_nonzero` listing any non-constant symbolic pivots assumed nonzero.

See also [`ExactLU`](@ref), [`charpoly`](@ref).
"""
struct ExactLDLT
    L::Matrix{ExactScalar}
    D::Matrix{ExactScalar}
    p::Vector{Int}
    block_sizes::Vector{Int}
    assumed_nonzero::Vector{ExactScalar}
end

@inline function is_bareiss_entry(c::ExactScalar)::Bool
    t = c.tail
    return (t isa Native && !holds_float(c.slot)) || (t isa Poly && csr_is_ufd_poly(t))
end

@inline function coeff_divexact(a::ExactScalar, b::ExactScalar)::ExactScalar
    iszero(a) && return CNUM_ZERO
    isone(b) && return a
    is_native(b) && return a / b
    ta, tb = a.tail, b.tail
    if ta isa Poly && tb isa Poly
        q = poly_divexact_by_ufd(ta, tb)
        poly_is_empty(q) || return from_csr_poly(q)
    end
    return a / b
end

@inline function pivot_score(c::ExactScalar)::Int
    t = coeff_tail(c)
    t isa Native && return 0
    t isa Poly && return poly_nterms(t)
    t isa RatFunc && return 1000 + poly_nterms(t.num) + length(t.den)
    return 10000
end

function record_pivot!(assumed::Vector{ExactScalar}, pivot::ExactScalar)
    is_native(pivot) && return assumed
    any(x -> isequal(x, pivot), assumed) || push!(assumed, pivot)
    return assumed
end

function find_pivot_row(M::Matrix{ExactScalar}, start_row::Int, col::Int, use_float::Bool = false)::Int
    nrows = size(M, 1)
    if use_float
        best_row, best_mag = 0, -1.0
        @inbounds for r in start_row:nrows
            v = M[r, col]
            (!iszero(v) && is_native(v)) || continue
            mag = abs(evaluate(ComplexF64, v))
            if isfinite(mag) && mag > best_mag
                best_mag, best_row = mag, r
            end
        end
        best_row != 0 && return best_row
    end
    best_row, best_score = 0, typemax(Int)
    @inbounds for r in start_row:nrows
        v = M[r, col]
        iszero(v) && continue
        t = coeff_tail(v)
        if (t isa Poly && csr_has_trig_factor(t)) || t isa RawSymbolicCoeff
            v = M[r, col] = simplify_prefactor(v)
            iszero(v) && continue
        end
        sc = pivot_score(v)
        if sc < best_score
            best_score, best_row = sc, r
            sc == 0 && return r
        end
    end
    return best_row
end

function swap_matrix_rows!(M::Matrix{ExactScalar}, r1::Int, r2::Int, ncols::Int = size(M, 2))
    r1 == r2 && return M
    @inbounds for j in 1:ncols
        M[r1, j], M[r2, j] = M[r2, j], M[r1, j]
    end
    return M
end

function coeff_identity(n::Int)::Matrix{ExactScalar}
    I_mat = fill(CNUM_ZERO, n, n)
    @inbounds for i in 1:n
        I_mat[i, i] = CNUM_ONE
    end
    return I_mat
end

struct NoFactor end
const NO_FACTOR = NoFactor()
@inline set_l!(::NoFactor, ::Int, ::Int, ::ExactScalar) = nothing
@inline set_l!(L::Matrix{ExactScalar}, i::Int, k::Int, val::ExactScalar) = (@inbounds L[i, k] = val; nothing)

function bareiss_eliminate_step!(
        M::Matrix{ExactScalar}, k::Int, nrows::Int, ncols::Int, prev_pivot::ExactScalar,
        L::LT = NO_FACTOR,
    )::ExactScalar where {LT <: Union{NoFactor, Matrix{ExactScalar}}}
    piv = M[k, k]
    inv_piv = L isa Matrix{ExactScalar} ? inv(piv) : CNUM_ONE
    @inbounds for i in (k + 1):nrows
        mik = M[i, k]
        if iszero(mik)
            set_l!(L, i, k, CNUM_ZERO)
            for j in (k + 1):ncols
                M[i, j] = coeff_divexact(piv * M[i, j], prev_pivot)
            end
        else
            L isa Matrix{ExactScalar} && set_l!(L, i, k, mik * inv_piv)
            for j in (k + 1):ncols
                M[i, j] = coeff_divexact(piv * M[i, j] - mik * M[k, j], prev_pivot)
            end
        end
    end
    return piv
end

function gaussian_eliminate_step!(
        M::Matrix{ExactScalar}, k::Int, nrows::Int, ncols::Int,
        L::LT = NO_FACTOR,
    ) where {LT <: Union{NoFactor, Matrix{ExactScalar}}}
    inv_piv = inv(M[k, k])
    @inbounds for i in (k + 1):nrows
        mik = M[i, k]
        if iszero(mik)
            set_l!(L, i, k, CNUM_ZERO)
            continue
        end
        factor = mik * inv_piv
        set_l!(L, i, k, factor)
        for j in (k + 1):ncols
            mkj = M[k, j]
            iszero(mkj) || (M[i, j] = M[i, j] - factor * mkj)
        end
    end
    return nothing
end

#########################
#  Determinant: O(n^3) Bareiss + O(n^4) Samuelson-Berkowitz Fallback
#########################

function bareiss_det!(M::Matrix{ExactScalar})::ExactScalar
    n = size(M, 1)
    prev_pivot, sign_flip = CNUM_ONE, false
    for k in 1:(n - 1)
        piv_row = find_pivot_row(M, k, k)
        iszero(piv_row) && return CNUM_ZERO
        if piv_row != k
            swap_matrix_rows!(M, k, piv_row)
            sign_flip = !sign_flip
        end
        prev_pivot = bareiss_eliminate_step!(M, k, n, n, prev_pivot)
    end
    return sign_flip ? -M[n, n] : M[n, n]
end

function LinearAlgebra.det(A::AbstractMatrix{ExactScalar})
    LinearAlgebra.checksquare(A)
    rows, cols = axes(A)
    n = length(rows)
    n == 0 && return CNUM_ONE
    n == 1 && return A[first(rows), first(cols)]
    if istriu(A) || istril(A)
        return foldl((acc, ij) -> acc * A[ij[1], ij[2]], zip(rows, cols); init = CNUM_ONE)
    end
    if n == 2
        r1, r2, c1, c2 = rows[1], rows[2], cols[1], cols[2]
        return A[r1, c1] * A[r2, c2] - A[r1, c2] * A[r2, c1]
    elseif n == 3
        r1, r2, r3, c1, c2, c3 = rows[1], rows[2], rows[3], cols[1], cols[2], cols[3]
        return A[r1, c1] * (A[r2, c2] * A[r3, c3] - A[r2, c3] * A[r3, c2]) -
            A[r1, c2] * (A[r2, c1] * A[r3, c3] - A[r2, c3] * A[r3, c1]) +
            A[r1, c3] * (A[r2, c1] * A[r3, c2] - A[r2, c2] * A[r3, c1])
    end
    mat = Matrix{ExactScalar}(A)
    all(is_bareiss_entry, mat) && return bareiss_det!(mat)
    c0 = first(charpoly_matrix(mat))
    return iseven(n) ? c0 : -c0
end

#########################
#  Exact Fraction-Free LU, Solve, and Inverse
#########################

function LinearAlgebra.lu(A::Matrix{ExactScalar})::ExactLU
    n = LinearAlgebra.checksquare(A)
    M = copy(A)
    bareiss = all(is_bareiss_entry, M)
    use_float = !bareiss && any(has_float, M)
    p, L, U, assumed = collect(1:n), coeff_identity(n), fill(CNUM_ZERO, n, n), ExactScalar[]
    prev_pivot, det_acc, sign_flip, singular = CNUM_ONE, CNUM_ONE, false, false
    for k in 1:n
        piv_row = find_pivot_row(M, k, k, use_float)
        if iszero(piv_row)
            singular = true
            inv_prev = isone(prev_pivot) ? CNUM_ONE : inv(prev_pivot)
            @inbounds for j in k:n
                U[k, j] = isone(prev_pivot) ? M[k, j] : M[k, j] * inv_prev
            end
            continue
        end
        if piv_row != k
            swap_matrix_rows!(M, k, piv_row)
            p[k], p[piv_row] = p[piv_row], p[k]
            swap_matrix_rows!(L, k, piv_row, k - 1)
            sign_flip = !sign_flip
        end
        piv = M[k, k]
        record_pivot!(assumed, piv)
        inv_prev = isone(prev_pivot) ? CNUM_ONE : inv(prev_pivot)
        @inbounds for j in k:n
            U[k, j] = isone(prev_pivot) ? M[k, j] : M[k, j] * inv_prev
        end
        if bareiss
            k < n && bareiss_eliminate_step!(M, k, n, n, prev_pivot, L)
            prev_pivot = piv
        else
            det_acc = det_acc * piv
            k < n && gaussian_eliminate_step!(M, k, n, n, L)
        end
    end
    raw_det = bareiss ? prev_pivot : det_acc
    det_val = if singular
        CNUM_ZERO
    elseif sign_flip
        -raw_det
    else
        raw_det
    end
    return ExactLU(L, U, p, det_val, assumed)
end

function back_substitute!(U::Matrix{ExactScalar}, X::Matrix{ExactScalar}, n::Int)::Matrix{ExactScalar}
    nrhs = size(X, 2)
    @inbounds for i in n:-1:1
        uii = U[i, i]
        iszero(uii) && throw(LinearAlgebra.SingularException(i))
        for j in (i + 1):n
            uij = U[i, j]
            iszero(uij) && continue
            for col in 1:nrhs
                xjc = X[j, col]
                iszero(xjc) || (X[i, col] = X[i, col] - uij * xjc)
            end
        end
        if !isone(uii)
            inv_uii = inv(uii)
            for col in 1:nrhs
                x = X[i, col]
                iszero(x) || (X[i, col] = x * inv_uii)
            end
        end
    end
    return X
end

function exact_solve_matrix(
        A::AbstractMatrix{ExactScalar}, B::AbstractMatrix{ExactScalar},
    )::Matrix{ExactScalar}
    n = LinearAlgebra.checksquare(A)
    size(B, 1) == n || throw(DimensionMismatch("row count of A ($n) does not match B ($(size(B, 1)))"))
    nrhs = size(B, 2)
    n == 0 && return fill(CNUM_ZERO, 0, nrhs)
    bareiss = all(is_bareiss_entry, A) && all(is_bareiss_entry, B)
    ncols = n + nrhs
    aug = Matrix{ExactScalar}(undef, n, ncols)
    @inbounds for j in 1:n, i in 1:n
        aug[i, j] = A[i, j]
    end
    @inbounds for j in 1:nrhs, i in 1:n
        aug[i, n + j] = B[i, j]
    end
    use_float = !bareiss && any(has_float, aug)
    prev_pivot = CNUM_ONE
    for k in 1:n
        piv_row = find_pivot_row(aug, k, k, use_float)
        iszero(piv_row) && throw(LinearAlgebra.SingularException(k))
        piv_row != k && swap_matrix_rows!(aug, k, piv_row)
        if k < n
            if bareiss
                prev_pivot = bareiss_eliminate_step!(aug, k, n, ncols, prev_pivot)
            else
                gaussian_eliminate_step!(aug, k, n, ncols)
            end
        end
    end
    if !bareiss
        X = Matrix{ExactScalar}(undef, n, nrhs)
        @inbounds for col in 1:nrhs, i in 1:n
            X[i, col] = aug[i, n + col]
        end
        return back_substitute!(aug, X, n)
    end
    X = Matrix{ExactScalar}(undef, n, nrhs)
    # In Bareiss mode, X[i, col] = d_n * true_X[i, col] during back-substitution, then divided by d_n.
    dn = aug[n, n]
    @inbounds for col in 1:nrhs
        X[n, col] = aug[n, n + col]
        for i in (n - 1):-1:1
            acc = dn * aug[i, n + col]
            for j in (i + 1):n
                aij, xjc = aug[i, j], X[j, col]
                (iszero(aij) || iszero(xjc)) || (acc = acc - aij * xjc)
            end
            X[i, col] = coeff_divexact(acc, aug[i, i])
        end
    end
    if !isone(dn)
        inv_dn = inv(dn)
        @inbounds for idx in eachindex(X)
            x = X[idx]
            iszero(x) || (X[idx] = x * inv_dn)
        end
    end
    return X
end

function exact_lu_solve(F::ExactLU, B::AbstractMatrix{ExactScalar})::Matrix{ExactScalar}
    n = LinearAlgebra.checksquare(F.L)
    size(B, 1) == n || throw(DimensionMismatch("row count of LU factor ($n) does not match RHS ($(size(B, 1)))"))
    nrhs = size(B, 2)
    n == 0 && return fill(CNUM_ZERO, 0, nrhs)
    Y = Matrix{ExactScalar}(undef, n, nrhs)
    @inbounds for col in 1:nrhs, i in 1:n
        Y[i, col] = B[F.p[i], col]
    end
    @inbounds for i in 2:n, j in 1:(i - 1)
        lij = F.L[i, j]
        iszero(lij) && continue
        for col in 1:nrhs
            yjc = Y[j, col]
            iszero(yjc) || (Y[i, col] = Y[i, col] - lij * yjc)
        end
    end
    return back_substitute!(F.U, Y, n)
end

Base.:\(A::Matrix{ExactScalar}, b::Vector{ExactScalar})::Vector{ExactScalar} =
    vec(exact_solve_matrix(A, reshape(b, length(b), 1)))
Base.:\(A::Matrix{ExactScalar}, B::Matrix{ExactScalar})::Matrix{ExactScalar} =
    exact_solve_matrix(A, B)
Base.:\(F::ExactLU, b::AbstractVector{ExactScalar})::Vector{ExactScalar} =
    vec(exact_lu_solve(F, reshape(b, length(b), 1)))
Base.:\(F::ExactLU, B::AbstractMatrix{ExactScalar})::Matrix{ExactScalar} =
    exact_lu_solve(F, B)
Base.inv(A::Matrix{ExactScalar})::Matrix{ExactScalar} =
    exact_solve_matrix(A, coeff_identity(LinearAlgebra.checksquare(A)))

#########################
#  RREF, Rank, and Nullspace
#########################

"""
    rref(A::AbstractMatrix{ExactScalar}) -> (R::Matrix{ExactScalar}, pivot_cols::Vector{Int}, assumed_nonzero::Vector{ExactScalar})

Compute the exact reduced row echelon form of `A`, together with the pivot column indices
and any non-constant symbolic pivots assumed nonzero.

# Examples

```jldoctest
julia> using ExactScalars: rref

julia> R, pivots, _ = rref(ExactScalar[1 2 3; 2 4 6]);

julia> pivots
1-element Vector{Int64}:
 1
```

See also [`ExactLU`](@ref), [`charpoly`](@ref).
"""
function rref(A::AbstractMatrix{ExactScalar})::Tuple{Matrix{ExactScalar}, Vector{Int}, Vector{ExactScalar}}
    M = Matrix{ExactScalar}(A)
    nrows, ncols = size(M)
    use_float = any(has_float, M)
    pivot_cols, assumed, row = Int[], ExactScalar[], 1
    for col in 1:ncols
        row > nrows && break
        piv_row = find_pivot_row(M, row, col, use_float)
        iszero(piv_row) && continue
        swap_matrix_rows!(M, row, piv_row)
        piv = M[row, col]
        record_pivot!(assumed, piv)
        if !isone(piv)
            inv_piv = inv(piv)
            M[row, col] = CNUM_ONE
            @inbounds for j in (col + 1):ncols
                M[row, j] = M[row, j] * inv_piv
            end
        end
        @inbounds for r in 1:nrows
            (r == row || iszero(M[r, col])) && continue
            factor = M[r, col]
            M[r, col] = CNUM_ZERO
            for j in (col + 1):ncols
                mrj = M[row, j]
                iszero(mrj) || (M[r, j] = M[r, j] - factor * mrj)
            end
        end
        push!(pivot_cols, col)
        row += 1
    end
    return (M, pivot_cols, assumed)
end

LinearAlgebra.rank(A::Matrix{ExactScalar})::Int = length(rref(A)[2])

function LinearAlgebra.nullspace(A::Matrix{ExactScalar})::Matrix{ExactScalar}
    R, pivot_cols, _ = rref(A)
    ncols, npiv = size(A, 2), length(pivot_cols)
    N = fill(CNUM_ZERO, ncols, ncols - npiv)
    piv_idx, k = 1, 0
    @inbounds for col in 1:ncols
        if piv_idx <= npiv && pivot_cols[piv_idx] == col
            piv_idx += 1
            continue
        end
        k += 1
        N[col, k] = CNUM_ONE
        for row in 1:npiv
            v = R[row, col]
            iszero(v) || (N[pivot_cols[row], k] = -v)
        end
    end
    return N
end

#########################
#  Division-Free O(n^4) Samuelson-Berkowitz Characteristic Polynomial
#########################

function charpoly_matrix(mat::Matrix{ExactScalar})::Vector{ExactScalar}
    n = LinearAlgebra.checksquare(mat)
    n == 0 && return ExactScalar[CNUM_ONE]
    # Maintain coefficients in descending degree order [c_m, c_{m-1}, ..., c_0].
    p = Vector{ExactScalar}(undef, n + 1)
    new_p = Vector{ExactScalar}(undef, n + 1)
    tcol = Vector{ExactScalar}(undef, n + 1)
    v = Vector{ExactScalar}(undef, n - 1)
    next_v = Vector{ExactScalar}(undef, n - 1)
    p[1], p[2], tcol[1] = CNUM_ONE, -mat[n, n], CNUM_ONE
    for k in (n - 1):-1:1
        m = n - k
        tcol[2] = -mat[k, k]
        @inbounds for i in 1:m
            v[i] = mat[k + i, k]
        end
        for s in 1:m
            dot_rv = CNUM_ZERO
            @inbounds for i in 1:m
                r_i, vi = mat[k, k + i], v[i]
                (iszero(r_i) || iszero(vi)) || (dot_rv = dot_rv + r_i * vi)
            end
            tcol[s + 2] = -dot_rv
            if s < m
                @inbounds for i in 1:m
                    next_v[i] = CNUM_ZERO
                end
                @inbounds for j in 1:m
                    vj = v[j]
                    iszero(vj) && continue
                    for i in 1:m
                        m_ij = mat[k + i, k + j]
                        iszero(m_ij) || (next_v[i] = next_v[i] + m_ij * vj)
                    end
                end
                v, next_v = next_v, v
            end
        end
        @inbounds for i in 1:(m + 2)
            acc = CNUM_ZERO
            for j in 1:min(i, m + 1)
                tij, pj = tcol[i - j + 1], p[j]
                (iszero(tij) || iszero(pj)) || (acc = acc + tij * pj)
            end
            new_p[i] = acc
        end
        p, new_p = new_p, p
    end
    return reverse!(p)
end

"""
    charpoly(A::AbstractMatrix{ExactScalar}) -> Vector{ExactScalar}
    charpoly(A::AbstractMatrix{ExactScalar}, var) -> ExactScalar

Compute the exact characteristic polynomial ``\\det(\\lambda I - A) = \\sum_{k=0}^n c_{k+1} \\lambda^k``
via the ``O(n^4)`` division-free Samuelson-Berkowitz algorithm. Works over any commutative
ring without pivot assumptions. The two-argument form evaluates the polynomial at `var`.

# Examples

```jldoctest
julia> using ExactScalars: charpoly

julia> @variables Δ g λ;

julia> H = ExactScalar[Δ g; g -Δ];

julia> charpoly(H, λ) == ExactScalar(λ^2 - Δ^2 - g^2)
true
```

See also [`ExactLU`](@ref), [`ExactLDLT`](@ref).
"""
charpoly(A::Matrix{ExactScalar})::Vector{ExactScalar} = charpoly_matrix(A)
charpoly(A::AbstractMatrix{ExactScalar})::Vector{ExactScalar} = charpoly_matrix(Matrix{ExactScalar}(A))
charpoly(A::AbstractMatrix{ExactScalar}, var)::ExactScalar = coeff_uni_to_coeff(charpoly(A), to_cnum(var))

#########################
#  Exact Hermitian LDL' Factorization (1x1 & 2x2 Bunch-Kaufman, Zero sqrt)
#########################

function check_hermitian_matrix(A::Matrix{ExactScalar})::Int
    n = LinearAlgebra.checksquare(A)
    @inbounds for j in 1:n, i in 1:j
        isequal(A[i, j], conj(A[j, i])) && continue
        msg = i == j ? "diagonal entry ($i, $i) is not real" :
            "entries ($i, $j) and ($j, $i) are not conjugates"
        throw(ArgumentError("ldlt requires a Hermitian matrix; $msg"))
    end
    return n
end

@inline function set_hermitian!(W::Matrix{ExactScalar}, i::Int, j::Int, val::ExactScalar)
    if i == j
        @inbounds W[i, i] = if !has_float(val)
            val
        elseif is_native(val)
            real(val)
        else
            (val + conj(val)) * CNUM_HALF
        end
    else
        @inbounds W[i, j] = val
        @inbounds W[j, i] = conj(val)
    end
    return nothing
end

function swap_symmetric!(W::Matrix{ExactScalar}, L::Matrix{ExactScalar}, p::Vector{Int}, i::Int, j::Int, k_done::Int)
    i == j && return
    swap_matrix_rows!(W, i, j)
    @inbounds for r in axes(W, 1)
        W[r, i], W[r, j] = W[r, j], W[r, i]
    end
    p[i], p[j] = p[j], p[i]
    swap_matrix_rows!(L, i, j, k_done)
    return
end

function ldlt_work!(W::Matrix{ExactScalar})::ExactLDLT
    n = check_hermitian_matrix(W)
    L, D, p = coeff_identity(n), fill(CNUM_ZERO, n, n), collect(1:n)
    block_sizes, assumed, k = Int[], ExactScalar[], 1
    while k <= n
        # 1. Search for best nonzero diagonal pivot W[r, r] (r >= k).
        best_r, best_score = 0, typemax(Int)
        @inbounds for r in k:n
            v = W[r, r]
            iszero(v) && continue
            sc = pivot_score(v)
            if sc < best_score
                best_score, best_r = sc, r
                sc == 0 && break
            end
        end
        if !iszero(best_r)
            swap_symmetric!(W, L, p, k, best_r, k - 1)
            d = W[k, k]
            record_pivot!(assumed, d)
            D[k, k] = d
            inv_d = inv(d)
            @inbounds for i in (k + 1):n
                wik = W[i, k]
                iszero(wik) || (L[i, k] = wik * inv_d)
            end
            @inbounds for j in (k + 1):n
                wkj = W[k, j]
                iszero(wkj) && continue
                for i in j:n
                    l_ik = L[i, k]
                    iszero(l_ik) || set_hermitian!(W, i, j, W[i, j] - l_ik * wkj)
                end
            end
            push!(block_sizes, 1)
            k += 1
            continue
        end
        # 2. All remaining diagonal entries are zero: search for best off-diagonal 2x2 pivot.
        best_i, best_j, best_off = 0, 0, typemax(Int)
        @inbounds for j in (k + 1):n, i in k:(j - 1)
            v = W[i, j]
            iszero(v) && continue
            sc = pivot_score(v)
            if sc < best_off
                best_off, best_i, best_j = sc, i, j
                sc == 0 && break
            end
        end
        if iszero(best_i)
            append!(block_sizes, Iterators.repeated(1, n - k + 1))
            break
        end
        swap_symmetric!(W, L, p, k, best_i, k - 1)
        best_j == k && (best_j = best_i)
        swap_symmetric!(W, L, p, k + 1, best_j, k - 1)
        b = W[k, k + 1]
        bc = conj(b)
        record_pivot!(assumed, b)
        D[k, k + 1], D[k + 1, k] = b, bc
        inv_b, inv_bc = inv(b), inv(bc)
        @inbounds for i in (k + 2):n
            wik1, wik = W[i, k + 1], W[i, k]
            iszero(wik1) || (L[i, k] = wik1 * inv_b)
            iszero(wik) || (L[i, k + 1] = wik * inv_bc)
        end
        @inbounds for j in (k + 2):n
            wkj, wk1j = W[k, j], W[k + 1, j]
            (iszero(wkj) && iszero(wk1j)) && continue
            for i in j:n
                val = W[i, j]
                (!iszero(wkj) && !iszero(L[i, k])) && (val = val - L[i, k] * wkj)
                (!iszero(wk1j) && !iszero(L[i, k + 1])) && (val = val - L[i, k + 1] * wk1j)
                set_hermitian!(W, i, j, val)
            end
        end
        push!(block_sizes, 2)
        k += 2
    end
    return ExactLDLT(L, D, p, block_sizes, assumed)
end

LinearAlgebra.ldlt(A::Matrix{ExactScalar})::ExactLDLT = ldlt_work!(copy(A))
LinearAlgebra.ldlt(A::LinearAlgebra.Hermitian{ExactScalar, Matrix{ExactScalar}})::ExactLDLT =
    ldlt_work!(Matrix{ExactScalar}(A))
