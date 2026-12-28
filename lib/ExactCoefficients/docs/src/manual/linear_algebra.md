```@meta
CurrentModule = ExactCoefficients
```

# Exact linear algebra

Symbolic matrix operations over `Matrix{Coeff}` avoid intermediate rational-function swell by using fraction-free elimination, division-free determinant recurrences, and square-root-free Hermitian factorizations.

```@contents
Pages = ["linear_algebra.md"]
Depth = 2:3
```

## Fraction-free LU, linear solves, and RREF

For polynomial matrices, [`exact_lu`](@ref) and [`exact_solve`](@ref) use ``O(n^3)`` fraction-free Bareiss elimination with minimum-complexity partial pivoting, falling back automatically to pivoted Gaussian elimination when entries are already rational functions or floats. Non-constant symbolic pivots assumed nonzero are returned in `F.assumed_nonzero` (and as the third return value of [`rref`](@ref)) so degeneracy conditions remain explicit.

```@example linalg
using ExactCoefficients
using ExactCoefficients: exact_lu, exact_solve, rref
using Symbolics: @variables

@variables Δ g
H = Coeff[Δ g; g -Δ]
F = exact_lu(H)
F.det, F.assumed_nonzero
```

```@example linalg
x = exact_solve(H, Coeff[1, 0])
```

```@docs
exact_lu
ExactLU
exact_solve
rref
```

## Characteristic polynomials and Hermitian LDL'

[`charpoly`](@ref) computes ``\det(\lambda I - A)`` via the ``O(n^4)`` division-free Samuelson–Berkowitz algorithm, so it introduces no pivot assumptions and works over any commutative ring.

For Hermitian matrices such as GKSL Kossakowski rate matrices, [`hermitian_ldlt`](@ref) computes a symmetric Bunch–Kaufman factorization ``P A P^\top = L D L^\dagger`` with 1x1 real pivots and 2x2 Hermitian indefinite blocks and zero square roots. When the matrix is positive semidefinite, every nonzero block is 1x1 and the diagonal entries of `D` are the exact symbolic Schur complements governing positivity.

```@example linalg
using ExactCoefficients: charpoly, hermitian_ldlt

@variables λ γ η
charpoly(H, λ)
```

```@example linalg
K = Coeff[γ im * η; -im * η γ]
ldlt = hermitian_ldlt(K)
[ldlt.D[i, i] for i in 1:2]
```

```@docs
charpoly
hermitian_ldlt
ExactHermitianLDLT
```
