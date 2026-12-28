# Exact symbolic linear algebra over `Coeff`:
# - O(n^3) fraction-free Bareiss elimination (`det`, `exact_lu`, `exact_solve`, `inv`, `\`)
# - O(n^4) division-free Bird (`det` fallback) & Samuelson-Berkowitz (`charpoly`)
# - Exact `rref`, `rank`, `nullspace`
# - Exact Hermitian `hermitian_ldlt` with 1x1 / 2x2 Bunch-Kaufman pivoting (zero `sqrt`)

"""
    ExactLU

Exact symbolic LU factorization `A[p, :] == L * U` returned by [`exact_lu`](@ref).

Fields hold the row permutation `p`, unit lower-triangular `L`, upper-triangular `U`, exact
determinant `det`, and `assumed_nonzero` listing any non-constant symbolic pivots assumed
nonzero during elimination.

See also [`exact_lu`](@ref), [`exact_solve`](@ref), [`rref`](@ref).
"""
struct ExactLU
    L::Matrix{Coeff}
    U::Matrix{Coeff}
    p::Vector{Int}
    det::Coeff
    assumed_nonzero::Vector{Coeff}
end

"""
    ExactHermitianLDLT

Exact square-root-free Hermitian factorization `A[p, p] == L * D * L'` from [`hermitian_ldlt`](@ref).

Fields hold unit lower-triangular `L`, block-diagonal `D` with 1x1 real pivots and 2x2
Hermitian indefinite blocks, permutation `p`, `block_sizes` (`1` or `2`), and
`assumed_nonzero` listing any non-constant symbolic pivots assumed nonzero.

See also [`hermitian_ldlt`](@ref), [`exact_lu`](@ref).
"""
struct ExactHermitianLDLT
    L::Matrix{Coeff}
    D::Matrix{Coeff}
    p::Vector{Int}
    block_sizes::Vector{Int}
    assumed_nonzero::Vector{Coeff}
end

@inline function is_bareiss_entry(c::Coeff)::Bool
    t = c.tail
    t isa Native && return !holds_float(c.slot)
    t isa Poly && return csr_is_ufd_poly(t)
    return false
end

@inline function coeff_has_float(c::Coeff)::Bool
    t = coeff_tail(c)
    t isa Native && return holds_float(c.slot)
    t isa Poly && return csr_has_float(t)
    t isa RatFunc && return csr_has_float(t.num)
    return false
end

matrix_has_float(M::Matrix{Coeff})::Bool = any(coeff_has_float, M)

@inline function coeff_divexact(a::Coeff, b::Coeff)::Coeff
    iszero(a) && return CNUM_ZERO
    isone(b) && return a
    is_native(b) && return a / b
    ta, tb = a.tail, b.tail
    if ta isa Poly && tb isa Poly
        q = poly_divexact_by_ufd(ta, tb)
        q !== nothing && return from_csr_poly(q)
    end
    return a / b
end

@inline function pivot_score(c::Coeff)::Int
    t = coeff_tail(c)
    t isa Native && return 0
    t isa Poly && return poly_nterms(t)
    t isa RatFunc && return 1000 + poly_nterms(t.num) + length(t.den)
    return 10000
end

@inline function maybe_simplify_pivot(v::Coeff)::Coeff
    t = coeff_tail(v)
    if (t isa Poly && csr_has_trig_factor(t)) || t isa RawSymbolicCoeff
        return simplify_prefactor(v)
    end
    return v
end

function record_pivot!(assumed::Vector{Coeff}, pivot::Coeff)
    is_native(pivot) && return assumed
    any(x -> isequal(x, pivot), assumed) || push!(assumed, pivot)
    return assumed
end

function find_best_pivot_row(M::Matrix{Coeff}, start_row::Int, col::Int)::Int
    best_row = 0
    best_score = typemax(Int)
    nrows = size(M, 1)
    @inbounds for r in start_row:nrows
        v = M[r, col]
        iszero(v) && continue
        v2 = maybe_simplify_pivot(v)
        if v2 !== v
            M[r, col] = v2
            v = v2
            iszero(v) && continue
        end
        sc = pivot_score(v)
        if sc < best_score
            best_score = sc
            best_row = r
            sc == 0 && return r
        end
    end
    return best_row
end

function find_best_float_pivot_row(M::Matrix{Coeff}, start_row::Int, col::Int)::Int
    best_row = 0
    best_mag = -1.0
    nrows = size(M, 1)
    @inbounds for r in start_row:nrows
        v = M[r, col]
        iszero(v) && continue
        if is_native(v)
            mag = abs(evaluate(ComplexF64, v))
            if isfinite(mag) && mag > best_mag
                best_mag = mag
                best_row = r
            end
        end
    end
    best_row != 0 && return best_row
    return find_best_pivot_row(M, start_row, col)
end

function swap_matrix_rows!(M::Matrix{Coeff}, r1::Int, r2::Int)
    r1 == r2 && return M
    @inbounds for j in axes(M, 2)
        M[r1, j], M[r2, j] = M[r2, j], M[r1, j]
    end
    return M
end

function swap_matrix_cols!(M::Matrix{Coeff}, c1::Int, c2::Int)
    c1 == c2 && return M
    @inbounds for i in axes(M, 1)
        M[i, c1], M[i, c2] = M[i, c2], M[i, c1]
    end
    return M
end

function coeff_identity(n::Int)::Matrix{Coeff}
    I_mat = fill(CNUM_ZERO, n, n)
    @inbounds for i in 1:n
        I_mat[i, i] = CNUM_ONE
    end
    return I_mat
end

#########################
#  Determinant: O(n^3) Bareiss + O(n^4) Bird Fallback
#########################

function bareiss_det(A::Matrix{Coeff})::Coeff
    n = size(A, 1)
    M = copy(A)
    prev_pivot = CNUM_ONE
    sign_flip = false
    for k in 1:(n - 1)
        piv_row = find_best_pivot_row(M, k, k)
        iszero(piv_row) && return CNUM_ZERO
        if piv_row != k
            swap_matrix_rows!(M, k, piv_row)
            sign_flip = !sign_flip
        end
        piv = M[k, k]
        @inbounds for i in (k + 1):n
            mik = M[i, k]
            for j in (k + 1):n
                num = piv * M[i, j] - mik * M[k, j]
                M[i, j] = coeff_divexact(num, prev_pivot)
            end
        end
        prev_pivot = piv
    end
    d = M[n, n]
    return sign_flip ? -d : d
end

function bird_det(A::Matrix{Coeff})::Coeff
    n = size(A, 1)
    X = copy(A)
    M = Matrix{Coeff}(undef, n, n)
    next_X = Matrix{Coeff}(undef, n, n)
    for _ in 1:(n - 1)
        @inbounds for i in 1:n
            s = CNUM_ZERO
            for k in (i + 1):n
                s = s + X[k, k]
            end
            M[i, i] = -s
            for j in (i + 1):n
                M[i, j] = X[i, j]
            end
        end
        @inbounds for j in 1:n, i in 1:n
            acc = CNUM_ZERO
            for k in i:n
                m_ik = M[i, k]
                iszero(m_ik) && continue
                a_kj = A[k, j]
                iszero(a_kj) && continue
                acc = acc + m_ik * a_kj
            end
            next_X[i, j] = acc
        end
        X, next_X = next_X, X
    end
    return iseven(n) ? -X[1, 1] : X[1, 1]
end

function LinearAlgebra.det(A::AbstractMatrix{Coeff})
    LinearAlgebra.checksquare(A)
    rows, cols = axes(A)
    n = length(rows)
    n == 0 && return CNUM_ONE
    n == 1 && return A[first(rows), first(cols)]
    if istriu(A) || istril(A)
        return foldl((acc, ij) -> acc * A[ij[1], ij[2]], zip(rows, cols); init = CNUM_ONE)
    end
    if n == 2
        r1, r2 = rows[1], rows[2]
        c1, c2 = cols[1], cols[2]
        return A[r1, c1] * A[r2, c2] - A[r1, c2] * A[r2, c1]
    elseif n == 3
        r1, r2, r3 = rows[1], rows[2], rows[3]
        c1, c2, c3 = cols[1], cols[2], cols[3]
        return A[r1, c1] * (A[r2, c2] * A[r3, c3] - A[r2, c3] * A[r3, c2]) -
            A[r1, c2] * (A[r2, c1] * A[r3, c3] - A[r2, c3] * A[r3, c1]) +
            A[r1, c3] * (A[r2, c1] * A[r3, c2] - A[r2, c2] * A[r3, c1])
    end
    mat = Matrix{Coeff}(A)
    return all(is_bareiss_entry, mat) ? bareiss_det(mat) : bird_det(mat)
end

#########################
#  Exact Fraction-Free LU, Solve, and Inverse
#########################

function gaussian_lu(M::Matrix{Coeff})::ExactLU
    n = size(M, 1)
    has_float = matrix_has_float(M)
    p = collect(1:n)
    L = coeff_identity(n)
    U = fill(CNUM_ZERO, n, n)
    assumed = Coeff[]
    sign_flip = false
    singular = false
    det_acc = CNUM_ONE
    for k in 1:n
        piv_row = has_float ? find_best_float_pivot_row(M, k, k) : find_best_pivot_row(M, k, k)
        if iszero(piv_row)
            singular = true
            @inbounds for j in k:n
                U[k, j] = M[k, j]
            end
            continue
        end
        if piv_row != k
            swap_matrix_rows!(M, k, piv_row)
            p[k], p[piv_row] = p[piv_row], p[k]
            @inbounds for j in 1:(k - 1)
                L[k, j], L[piv_row, j] = L[piv_row, j], L[k, j]
            end
            sign_flip = !sign_flip
        end
        piv = M[k, k]
        record_pivot!(assumed, piv)
        det_acc = det_acc * piv
        @inbounds for j in k:n
            U[k, j] = M[k, j]
        end
        if k < n
            inv_piv = inv(piv)
            @inbounds for i in (k + 1):n
                mik = M[i, k]
                if iszero(mik)
                    L[i, k] = CNUM_ZERO
                    continue
                end
                factor = mik * inv_piv
                L[i, k] = factor
                M[i, k] = CNUM_ZERO
                for j in (k + 1):n
                    mkj = M[k, j]
                    iszero(mkj) && continue
                    M[i, j] = M[i, j] - factor * mkj
                end
            end
        end
    end
    d = singular ? CNUM_ZERO : (n == 0 ? CNUM_ONE : (sign_flip ? -det_acc : det_acc))
    return ExactLU(L, U, p, d, assumed)
end

"""
    exact_lu(A::AbstractMatrix{Coeff}) -> ExactLU

Compute an exact LU factorization `A[F.p, :] == F.L * F.U` using fraction-free Bareiss
elimination with minimum-complexity partial pivoting. Non-constant symbolic pivots are
recorded in `F.assumed_nonzero`.

# Examples

```jldoctest
julia> using ExactCoefficients: exact_lu

julia> @variables a b;

julia> A = Coeff[a 1; 1 b];

julia> F = exact_lu(A);

julia> F.L * F.U == A[F.p, :]
true
```

See also [`ExactLU`](@ref), [`exact_solve`](@ref), [`rref`](@ref).
"""
function exact_lu(A::AbstractMatrix{Coeff})::ExactLU
    n = LinearAlgebra.checksquare(A)
    M = Matrix{Coeff}(A)
    all(is_bareiss_entry, M) || return gaussian_lu(M)
    p = collect(1:n)
    L = coeff_identity(n)
    U = fill(CNUM_ZERO, n, n)
    assumed = Coeff[]
    prev_pivot = CNUM_ONE
    sign_flip = false
    singular = false
    for k in 1:n
        piv_row = find_best_pivot_row(M, k, k)
        if iszero(piv_row)
            singular = true
            @inbounds for j in k:n
                U[k, j] = coeff_divexact(M[k, j], prev_pivot)
            end
            continue
        end
        if piv_row != k
            swap_matrix_rows!(M, k, piv_row)
            p[k], p[piv_row] = p[piv_row], p[k]
            @inbounds for j in 1:(k - 1)
                L[k, j], L[piv_row, j] = L[piv_row, j], L[k, j]
            end
            sign_flip = !sign_flip
        end
        piv = M[k, k]
        record_pivot!(assumed, piv)
        @inbounds for j in k:n
            U[k, j] = isone(prev_pivot) ? M[k, j] : M[k, j] / prev_pivot
        end
        if k < n
            @inbounds for i in (k + 1):n
                mik = M[i, k]
                L[i, k] = iszero(mik) ? CNUM_ZERO : mik / piv
                for j in (k + 1):n
                    num = piv * M[i, j] - mik * M[k, j]
                    M[i, j] = coeff_divexact(num, prev_pivot)
                end
                M[i, k] = CNUM_ZERO
            end
        end
        prev_pivot = piv
    end
    d = singular ? CNUM_ZERO : (n == 0 ? CNUM_ONE : (sign_flip ? -M[n, n] : M[n, n]))
    return ExactLU(L, U, p, d, assumed)
end

function gaussian_solve_matrix(A::Matrix{Coeff}, B::Matrix{Coeff})::Matrix{Coeff}
    n = size(A, 1)
    nrhs = size(B, 2)
    has_float = matrix_has_float(A) || matrix_has_float(B)
    aug = Matrix{Coeff}(undef, n, n + nrhs)
    @inbounds for j in 1:n, i in 1:n
        aug[i, j] = A[i, j]
    end
    @inbounds for j in 1:nrhs, i in 1:n
        aug[i, n + j] = B[i, j]
    end
    for k in 1:n
        piv_row = has_float ? find_best_float_pivot_row(aug, k, k) : find_best_pivot_row(aug, k, k)
        iszero(piv_row) && throw(LinearAlgebra.SingularException(k))
        piv_row != k && swap_matrix_rows!(aug, k, piv_row)
        piv = aug[k, k]
        inv_piv = inv(piv)
        if k < n
            @inbounds for i in (k + 1):n
                mik = aug[i, k]
                iszero(mik) && continue
                factor = mik * inv_piv
                aug[i, k] = CNUM_ZERO
                for j in (k + 1):(n + nrhs)
                    akj = aug[k, j]
                    iszero(akj) && continue
                    aug[i, j] = aug[i, j] - factor * akj
                end
            end
        end
    end
    X = Matrix{Coeff}(undef, n, nrhs)
    @inbounds for col in 1:nrhs
        for i in n:-1:1
            acc = aug[i, n + col]
            for j in (i + 1):n
                aij = aug[i, j]
                iszero(aij) && continue
                xjc = X[j, col]
                iszero(xjc) && continue
                acc = acc - aij * xjc
            end
            X[i, col] = acc / aug[i, i]
        end
    end
    return X
end

function bareiss_solve_matrix(A::Matrix{Coeff}, B::Matrix{Coeff})::Matrix{Coeff}
    n = LinearAlgebra.checksquare(A)
    size(B, 1) == n || throw(DimensionMismatch("row count of A ($n) does not match B ($(size(B, 1)))"))
    nrhs = size(B, 2)
    n == 0 && return fill(CNUM_ZERO, 0, nrhs)
    (all(is_bareiss_entry, A) && all(is_bareiss_entry, B)) || return gaussian_solve_matrix(A, B)
    # Build augmented matrix [A | B] and eliminate fraction-free.
    aug = Matrix{Coeff}(undef, n, n + nrhs)
    @inbounds for j in 1:n, i in 1:n
        aug[i, j] = A[i, j]
    end
    @inbounds for j in 1:nrhs, i in 1:n
        aug[i, n + j] = B[i, j]
    end
    prev_pivot = CNUM_ONE
    for k in 1:n
        piv_row = find_best_pivot_row(aug, k, k)
        iszero(piv_row) && throw(LinearAlgebra.SingularException(k))
        piv_row != k && swap_matrix_rows!(aug, k, piv_row)
        piv = aug[k, k]
        if k < n
            @inbounds for i in (k + 1):n
                mik = aug[i, k]
                for j in (k + 1):(n + nrhs)
                    num = piv * aug[i, j] - mik * aug[k, j]
                    aug[i, j] = coeff_divexact(num, prev_pivot)
                end
                aug[i, k] = CNUM_ZERO
            end
        end
        prev_pivot = piv
    end
    # Fraction-free back-substitution: Y[i, col] = d_n * X[i, col].
    dn = aug[n, n]
    iszero(dn) && throw(LinearAlgebra.SingularException(n))
    Y = Matrix{Coeff}(undef, n, nrhs)
    @inbounds for col in 1:nrhs
        Y[n, col] = aug[n, n + col]
        for i in (n - 1):-1:1
            acc = dn * aug[i, n + col]
            for j in (i + 1):n
                aij = aug[i, j]
                iszero(aij) && continue
                yjc = Y[j, col]
                iszero(yjc) && continue
                acc = acc - aij * yjc
            end
            Y[i, col] = coeff_divexact(acc, aug[i, i])
        end
    end
    X = Matrix{Coeff}(undef, n, nrhs)
    @inbounds for col in 1:nrhs, i in 1:n
        X[i, col] = Y[i, col] / dn
    end
    return X
end

"""
    exact_solve(A::AbstractMatrix{Coeff}, b::AbstractVector{Coeff}) -> Vector{Coeff}
    exact_solve(A::AbstractMatrix{Coeff}, B::AbstractMatrix{Coeff}) -> Matrix{Coeff}

Solve the exact linear system `A * x == b` (or `A * X == B`) using ``O(n^3)`` fraction-free
Bareiss elimination and back-substitution. Throws `LinearAlgebra.SingularException` when
`A` is singular.

# Examples

```jldoctest
julia> using ExactCoefficients: exact_solve

julia> @variables Δ g;

julia> A = Coeff[Δ g; g -Δ];

julia> x = exact_solve(A, Coeff[1, 0]);

julia> A * x == Coeff[1, 0]
true
```

See also [`exact_lu`](@ref), [`rref`](@ref).
"""
function exact_solve(A::AbstractMatrix{Coeff}, b::AbstractVector{Coeff})::Vector{Coeff}
    B = reshape(Vector{Coeff}(b), length(b), 1)
    return vec(bareiss_solve_matrix(Matrix{Coeff}(A), B))
end

function exact_solve(A::AbstractMatrix{Coeff}, B::AbstractMatrix{Coeff})::Matrix{Coeff}
    return bareiss_solve_matrix(Matrix{Coeff}(A), Matrix{Coeff}(B))
end

Base.:\(A::Matrix{Coeff}, b::Vector{Coeff}) = exact_solve(A, b)
Base.:\(A::Matrix{Coeff}, B::Matrix{Coeff}) = exact_solve(A, B)

function Base.inv(A::Matrix{Coeff})::Matrix{Coeff}
    n = LinearAlgebra.checksquare(A)
    return bareiss_solve_matrix(A, coeff_identity(n))
end

#########################
#  RREF, Rank, and Nullspace
#########################

"""
    rref(A::AbstractMatrix{Coeff}) -> (R::Matrix{Coeff}, pivot_cols::Vector{Int}, assumed_nonzero::Vector{Coeff})

Compute the exact reduced row echelon form of `A`, together with the pivot column indices
and any non-constant symbolic pivots assumed nonzero.

# Examples

```jldoctest
julia> using ExactCoefficients: rref

julia> R, pivots, _ = rref(Coeff[1 2 3; 2 4 6]);

julia> pivots
1-element Vector{Int64}:
 1
```

See also [`exact_lu`](@ref), [`exact_solve`](@ref).
"""
function rref(A::AbstractMatrix{Coeff})::Tuple{Matrix{Coeff}, Vector{Int}, Vector{Coeff}}
    M = Matrix{Coeff}(A)
    nrows, ncols = size(M)
    has_float = matrix_has_float(M)
    pivot_cols = Int[]
    assumed = Coeff[]
    row = 1
    for col in 1:ncols
        row > nrows && break
        piv_row = has_float ? find_best_float_pivot_row(M, row, col) : find_best_pivot_row(M, row, col)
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
            r == row && continue
            factor = M[r, col]
            iszero(factor) && continue
            M[r, col] = CNUM_ZERO
            for j in (col + 1):ncols
                mrj = M[row, j]
                iszero(mrj) && continue
                M[r, j] = M[r, j] - factor * mrj
            end
        end
        push!(pivot_cols, col)
        row += 1
    end
    return (M, pivot_cols, assumed)
end

function LinearAlgebra.rank(A::Matrix{Coeff})::Int
    _, pivots, _ = rref(A)
    return length(pivots)
end

function LinearAlgebra.nullspace(A::Matrix{Coeff})::Matrix{Coeff}
    R, pivot_cols, _ = rref(A)
    ncols = size(A, 2)
    is_pivot = falses(ncols)
    @inbounds for c in pivot_cols
        is_pivot[c] = true
    end
    free_cols = Int[c for c in 1:ncols if !is_pivot[c]]
    nfree = length(free_cols)
    N = fill(CNUM_ZERO, ncols, nfree)
    @inbounds for (k, fc) in enumerate(free_cols)
        N[fc, k] = CNUM_ONE
        for (row, pc) in enumerate(pivot_cols)
            v = R[row, fc]
            iszero(v) || (N[pc, k] = -v)
        end
    end
    return N
end

#########################
#  Division-Free O(n^4) Samuelson-Berkowitz Characteristic Polynomial
#########################

"""
    charpoly(A::AbstractMatrix{Coeff}) -> Vector{Coeff}
    charpoly(A::AbstractMatrix{Coeff}, var) -> Coeff

Compute the exact characteristic polynomial ``\\det(\\lambda I - A) = \\sum_{k=0}^n c_{k+1} \\lambda^k``
via the ``O(n^4)`` division-free Samuelson–Berkowitz algorithm. Works over any commutative
ring without pivot assumptions. The two-argument form evaluates the polynomial at `var`.

# Examples

```jldoctest
julia> using ExactCoefficients: charpoly

julia> @variables Δ g λ;

julia> H = Coeff[Δ g; g -Δ];

julia> charpoly(H, λ) == Coeff(λ^2 - Δ^2 - g^2)
true
```

See also [`exact_lu`](@ref), [`hermitian_ldlt`](@ref).
"""
function charpoly(A::AbstractMatrix{Coeff})::Vector{Coeff}
    n = LinearAlgebra.checksquare(A)
    n == 0 && return Coeff[CNUM_ONE]
    mat = Matrix{Coeff}(A)
    # Maintain coefficients in descending degree order [c_m, c_{m-1}, ..., c_0].
    p = Coeff[CNUM_ONE, -mat[n, n]]
    for k in (n - 1):-1:1
        a = mat[k, k]
        m = n - k
        # First column of the (m + 2) x (m + 1) Toeplitz matrix T_k:
        # [1, -a, -R*C, -R*M*C, ..., -R*M^(m-1)*C].
        tcol = Vector{Coeff}(undef, m + 2)
        tcol[1] = CNUM_ONE
        tcol[2] = -a
        # v holds M^s * C of length m.
        v = Vector{Coeff}(undef, m)
        @inbounds for i in 1:m
            v[i] = mat[k + i, k]
        end
        for s in 1:m
            dot_rv = CNUM_ZERO
            @inbounds for i in 1:m
                r_i = mat[k, k + i]
                (iszero(r_i) || iszero(v[i])) && continue
                dot_rv = dot_rv + r_i * v[i]
            end
            tcol[s + 2] = -dot_rv
            if s < m
                next_v = fill(CNUM_ZERO, m)
                @inbounds for j in 1:m
                    vj = v[j]
                    iszero(vj) && continue
                    for i in 1:m
                        m_ij = mat[k + i, k + j]
                        iszero(m_ij) && continue
                        next_v[i] = next_v[i] + m_ij * vj
                    end
                end
                v = next_v
            end
        end
        # Multiply Toeplitz matrix T_k by p (length m + 1) -> length m + 2.
        new_p = fill(CNUM_ZERO, m + 2)
        @inbounds for i in 1:(m + 2)
            acc = CNUM_ZERO
            jmax = min(i, m + 1)
            for j in 1:jmax
                tij = tcol[i - j + 1]
                pj = p[j]
                (iszero(tij) || iszero(pj)) && continue
                acc = acc + tij * pj
            end
            new_p[i] = acc
        end
        p = new_p
    end
    return reverse!(p)
end

function charpoly(A::AbstractMatrix{Coeff}, var)::Coeff
    coeffs = charpoly(A)
    v = to_cnum(var)
    acc = CoeffAccumulator(length(coeffs))
    vpow = CNUM_ONE
    for c in coeffs
        iszero(c) || accumulate!(acc, c * vpow)
        vpow = vpow * v
    end
    return build(acc)
end

#########################
#  Exact Hermitian LDL' Factorization (1x1 & 2x2 Bunch-Kaufman, Zero sqrt)
#########################

function check_hermitian_matrix(A::Matrix{Coeff})
    n = LinearAlgebra.checksquare(A)
    @inbounds for j in 1:n, i in 1:j
        if i == j
            isequal(A[i, i], conj(A[i, i])) || throw(
                ArgumentError("hermitian_ldlt requires a Hermitian matrix; diagonal entry ($i, $i) is not real"),
            )
        else
            isequal(A[i, j], conj(A[j, i])) || throw(
                ArgumentError("hermitian_ldlt requires a Hermitian matrix; entries ($i, $j) and ($j, $i) are not conjugates"),
            )
        end
    end
    return n
end

function swap_symmetric!(W::Matrix{Coeff}, L::Matrix{Coeff}, p::Vector{Int}, i::Int, j::Int, k_done::Int)
    i == j && return
    swap_matrix_rows!(W, i, j)
    swap_matrix_cols!(W, i, j)
    p[i], p[j] = p[j], p[i]
    @inbounds for col in 1:k_done
        L[i, col], L[j, col] = L[j, col], L[i, col]
    end
    return
end

"""
    hermitian_ldlt(A::AbstractMatrix{Coeff}) -> ExactHermitianLDLT

Compute an exact Hermitian factorization `A[F.p, F.p] == F.L * F.D * F.L'` using
symmetric 1x1 and 2x2 Bunch–Kaufman pivoting with zero square roots. Throws
`ArgumentError` if `A` is not Hermitian.

For positive-semidefinite matrices (such as GKSL Kossakowski matrices), every nonzero block
is 1x1 and the diagonal entries `F.D[k, k]` give exact symbolic Schur-complement positivity
conditions.

# Examples

```jldoctest
julia> using ExactCoefficients: hermitian_ldlt

julia> @variables γ η;

julia> K = Coeff[γ im*η; -im*η γ];

julia> F = hermitian_ldlt(K);

julia> F.L * F.D * F.L' == K[F.p, F.p]
true
```

See also [`ExactHermitianLDLT`](@ref), [`charpoly`](@ref).
"""
function hermitian_ldlt(A::AbstractMatrix{Coeff})::ExactHermitianLDLT
    W = Matrix{Coeff}(A)
    n = check_hermitian_matrix(W)
    L = coeff_identity(n)
    D = fill(CNUM_ZERO, n, n)
    p = collect(1:n)
    block_sizes = Int[]
    assumed = Coeff[]
    k = 1
    while k <= n
        # 1. Search for best nonzero diagonal pivot W[r, r] (r >= k).
        best_r = 0
        best_score = typemax(Int)
        @inbounds for r in k:n
            v = W[r, r]
            iszero(v) && continue
            sc = pivot_score(v)
            if sc < best_score
                best_score = sc
                best_r = r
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
                l_ik = W[i, k] * inv_d
                L[i, k] = l_ik
            end
            @inbounds for j in (k + 1):n
                wkj = W[k, j]
                iszero(wkj) && continue
                for i in j:n
                    l_ik = L[i, k]
                    iszero(l_ik) && continue
                    val = W[i, j] - l_ik * wkj
                    if i == j
                        W[i, i] = real_part(val)
                    else
                        W[i, j] = val
                        W[j, i] = conj(val)
                    end
                end
            end
            push!(block_sizes, 1)
            k += 1
            continue
        end
        # 2. All remaining diagonal entries are zero: search for best off-diagonal 2x2 pivot.
        best_i, best_j = 0, 0
        best_off_score = typemax(Int)
        @inbounds for j in (k + 1):n, i in k:(j - 1)
            v = W[i, j]
            iszero(v) && continue
            sc = pivot_score(v)
            if sc < best_off_score
                best_off_score = sc
                best_i, best_j = i, j
                sc == 0 && break
            end
        end
        if iszero(best_i)
            # Remaining trailing submatrix is identically zero.
            while k <= n
                push!(block_sizes, 1)
                k += 1
            end
            break
        end
        # Move (best_i, best_j) to (k, k + 1).
        swap_symmetric!(W, L, p, k, best_i, k - 1)
        if best_j == k
            best_j = best_i
        end
        swap_symmetric!(W, L, p, k + 1, best_j, k - 1)
        # 2x2 pivot block B = [0 b; conj(b) 0], inv(B) = [0 inv(conj(b)); inv(b) 0].
        b = W[k, k + 1]
        bc = conj(b)
        record_pivot!(assumed, b)
        D[k, k + 1] = b
        D[k + 1, k] = bc
        inv_b = inv(b)
        inv_bc = inv(bc)
        @inbounds for i in (k + 2):n
            # [L[i, k], L[i, k+1]] = [W[i, k], W[i, k+1]] * inv(B)
            L[i, k] = W[i, k + 1] * inv_b
            L[i, k + 1] = W[i, k] * inv_bc
        end
        @inbounds for j in (k + 2):n
            wkj = W[k, j]
            wk1j = W[k + 1, j]
            for i in j:n
                val = W[i, j] - L[i, k] * wkj - L[i, k + 1] * wk1j
                W[i, j] = val
                if i != j
                    W[j, i] = conj(val)
                end
            end
        end
        push!(block_sizes, 2)
        k += 2
    end
    return ExactHermitianLDLT(L, D, p, block_sizes, assumed)
end
