```@meta
CurrentModule = ExactScalars
```

# Exact linear algebra

Symbolic matrix operations over `Matrix{ExactScalar}` extend `LinearAlgebra` (`lu`, `ldlt`, `det`, `inv`, `rank`, `nullspace`, `norm`, `\`) without intermediate rational-function swell by using fraction-free elimination, division-free determinant recurrences, and square-root-free Hermitian factorizations.

```@contents
Pages = ["linear_algebra.md"]
Depth = 2:3
```

## Fraction-free LU, linear solves, and RREF

For polynomial matrices, `LinearAlgebra.lu(A)` (returning [`ExactLU`](@ref)) and `A \ b` use ``O(n^3)`` fraction-free Bareiss elimination with minimum-complexity partial pivoting, falling back automatically to pivoted Gaussian elimination when entries are already rational functions or floats. Reuse an existing factorization with `F \ b` (or `F \ B` for matrix right-hand sides). Non-constant symbolic pivots assumed nonzero are recorded in `F.assumed_nonzero` (and as the third return value of [`rref`](@ref)) so degeneracy conditions remain explicit.

```@example linalg
using ExactScalars
using ExactScalars: rref
using LinearAlgebra: lu
using Symbolics: @variables

@variables Δ g
H = ExactScalar[Δ g; g -Δ]
F = lu(H)
F.det, F.assumed_nonzero
```

```@example linalg
x = F \ ExactScalar[1, 0]
```

```@docs
ExactLU
rref
```

## Characteristic polynomials and Hermitian LDL'

[`charpoly`](@ref) computes ``\det(\lambda I - A)`` via the ``O(n^4)`` division-free Samuelson–Berkowitz algorithm, so it introduces no pivot assumptions and works over any commutative ring.

For Hermitian matrices such as GKSL Kossakowski rate matrices, `LinearAlgebra.ldlt(K)` (returning [`ExactLDLT`](@ref)) computes a symmetric Bunch–Kaufman factorization ``P K P^\top = L D L^\dagger`` with 1x1 real pivots and 2x2 Hermitian indefinite blocks and zero square roots. When the matrix is positive semidefinite, every nonzero block is 1x1 and the diagonal entries of `D` are the exact symbolic Schur complements governing positivity.

```@example linalg
using ExactScalars: charpoly
using LinearAlgebra: ldlt

@variables λ γ η
charpoly(H, λ)
```

```@example linalg
K = ExactScalar[γ im * η; -im * η γ]
F_ldlt = ldlt(K)
[F_ldlt.D[i, i] for i in 1:2]
```

```@docs
charpoly
ExactLDLT
```
