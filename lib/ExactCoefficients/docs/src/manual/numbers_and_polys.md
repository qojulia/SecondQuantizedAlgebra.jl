```@meta
CurrentModule = ExactCoefficients
```

# Numbers and polynomials

Every scalar in `ExactCoefficients.jl` lives in [`Coeff`](@ref), a concrete container backed by a tiered representation: exact Gaussian rationals, sparse multivariate polynomials over symbolic parameters and prime-factorized numeric radicals, partially factored rational functions, and general symbolic expressions.

```@contents
Pages = ["numbers_and_polys.md"]
Depth = 2:3
```

## Exact scalars and radicals

Exact rational complex scalars are stored as [`GaussianRational`](@ref) values in ``\mathbb{Q}(i)``. Small-tier `Int` arithmetic checks for overflow and promotes automatically to `BigInt` when needed, then narrows back whenever results fit.

```@example numpoly
using ExactCoefficients
using Symbolics: @variables

z = GaussianRational(1 // 2, 3 // 4)
z * conj(z)
```

Integer and rational radicals are factored into canonical prime atoms with exponents in ``(0, 1)``, so equivalent surds cancel automatically without floating-point rounding:

```@example numpoly
sqrt(Coeff(2)) * sqrt(Coeff(3)) - sqrt(Coeff(24)) / 2
```

Exact denominators containing up to four distinct prime square roots rationalize automatically:

```@example numpoly
Coeff(1) / (1 + sqrt(Coeff(2)))
```

```@docs
Coeff
GaussianRational
```

## Inspecting and converting coefficients

Use [`real_part`](@ref) and [`imag_part`](@ref) when you want real and imaginary projections that stay inside [`Coeff`](@ref); `real(c)` and `imag(c)` lower to `Symbolics.Num`. Use [`to_num`](@ref) for `Symbolics` APIs such as `build_function`, and [`to_symbolic`](@ref) when you want a single `SymbolicUtils` tree without splitting complex parameters into real and imaginary parts.

```@example numpoly
using ExactCoefficients: real_part, imag_part, is_exact, depends_on, to_num, to_symbolic

@variables g Δ
c = Coeff((1 // 2 + 2im) * g / Δ)
real_part(c), imag_part(c), is_exact(c), depends_on(c, g)
```

```@docs
real_part
imag_part
is_exact
depends_on
to_num
to_symbolic
```

## Linear-time summation

Chaining `+` over hundreds of symbolic terms rebuilds intermediate polynomials at every step. When summing many terms in a loop, collect them into a [`CoeffAccumulator`](@ref) with [`accumulate!`](@ref) and finalize once with [`build`](@ref).

```@example numpoly
using ExactCoefficients: CoeffAccumulator, accumulate!, build

acc = CoeffAccumulator()
for k in 1:6
    accumulate!(acc, Coeff(g^k), Coeff(1 // k))
end
build(acc)
```

```@docs
CoeffAccumulator
accumulate!
build
```
