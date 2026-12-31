```@meta
CurrentModule = ExactScalars
```

# Numbers and polynomials

Every scalar in `ExactScalars.jl` lives in [`ExactScalar`](@ref), a concrete container backed by a tiered representation: exact Gaussian rationals, sparse multivariate polynomials over symbolic parameters and prime-factorized numeric radicals, partially factored rational functions, and general symbolic expressions.

```@contents
Pages = ["numbers_and_polys.md"]
Depth = 2:3
```

## Exact scalars and radicals

Exact rational complex scalars are stored as [`GaussianRational`](@ref) values in ``\mathbb{Q}(i)``. Small-tier `Int` arithmetic checks for overflow and promotes automatically to `BigInt` when needed, then narrows back whenever results fit.

```@example numpoly
using ExactScalars
using ExactScalars: GaussianRational
using Symbolics: @variables

z = GaussianRational(1 // 2, 3 // 4)
z * conj(z)
```

Integer and rational radicals are factored into canonical prime atoms with exponents in ``(0, 1)``, so equivalent surds cancel automatically without floating-point rounding:

```@example numpoly
sqrt(ExactScalar(2)) * sqrt(ExactScalar(3)) - sqrt(ExactScalar(24)) / 2
```

Exact denominators containing up to four distinct prime square roots rationalize automatically:

```@example numpoly
ExactScalar(1) / (1 + sqrt(ExactScalar(2)))
```

```@docs
ExactScalar
GaussianRational
```

## Inspecting, summing, and converting scalars

`real(c)`, `imag(c)`, `abs(c)`, `abs2(c)`, `numerator(c)`, and `denominator(c)` stay closed in [`ExactScalar`](@ref). Summing an `AbstractArray{ExactScalar}` with `sum` uses a linear-time hash accumulator automatically to avoid quadratic chained additions.

Use [`isexact`](@ref) to check whether a scalar contains no floating-point constants, [`depends_on`](@ref) to test syntactic variable dependence, [`to_num`](@ref) to lower into `Complex{Num}` for `Symbolics` APIs such as `build_function`, and [`to_symbolic`](@ref) for a single `SymbolicUtils` tree without splitting complex parameters into real and imaginary parts.

```@example numpoly
using ExactScalars: isexact, depends_on, to_num, to_symbolic

@variables g Δ
c = ExactScalar((1 // 2 + 2im) * g / Δ)
real(c), imag(c), isexact(c), depends_on(c, g)
```

```@example numpoly
sum(ExactScalar[ExactScalar(g^k) / k for k in 1:6])
```

```@docs
isexact
depends_on
to_num
to_symbolic
```
