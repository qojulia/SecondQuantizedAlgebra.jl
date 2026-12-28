```@meta
CurrentModule = ExactCoefficients
```

# Getting started

`ExactCoefficients.jl` provides an exact scalar algebra tailored to symbolic quantum physics, perturbation theory, and driven open systems. Every expression stays in a canonical [`Coeff`](@ref) representation that keeps Gaussian rationals, prime-factorized radicals, partially factored rational functions, and unit phases exact.

```@contents
Pages = ["getting_started.md"]
Depth = 2:3
```

## Installation

Install `ExactCoefficients.jl` from the Julia package manager:

```julia-repl
pkg> add ExactCoefficients
```

Because `ExactCoefficients` uses `Symbolics.@variables` for symbolic parameters, most workflows load both packages:

```@example gs
using ExactCoefficients
using Symbolics: @variables
```

## Public API conventions

Only seven core symbols are exported: `Coeff`, `GaussianRational`, `expim`, `series`, `harmonics`, `secular`, and `partial_fractions`. All other public operations are declared `@public` and imported explicitly as needed (for example `using ExactCoefficients: exact_solve, compile_eval, evaluate`).

## A first workflow

Declare symbolic parameters with `@variables`, lift them into [`Coeff`](@ref), and mix exact rationals, radicals, rational functions, and unit phases freely.

```@example gs
@variables g Δ ω t

# Exact radical arithmetic and rational function cancellation
c = sqrt(Coeff(2)) * sqrt(Coeff(3)) + Coeff(g^2) / Coeff(Δ^2 - g^2)
```

Expand in powers of a small coupling `g` with [`series`](@ref):

```@example gs
series(c, g, 4)
```

Extract Fourier harmonics of a driven amplitude with [`expim`](@ref), [`harmonics`](@ref), and [`secular`](@ref):

```@example gs
drive = Coeff(Δ) + Coeff(g) * (expim(ω * t) + expim(-ω * t)) / 2
harmonics(drive, ω, t)
```

```@example gs
secular(drive, ω, t)
```

When you are ready to evaluate numerically, either call [`evaluate`](@ref) directly for one-off values or compile a reusable bytecode program with [`compile_eval`](@ref) for parameter sweeps and automatic differentiation:

```@example gs
using ExactCoefficients: evaluate
evaluate(Float64, Coeff(g^2) / Coeff(Δ^2 - g^2), Dict(g => 0.1, Δ => 2.0))
```

## Where to go next

- [Numbers and polynomials](@ref) covers [`Coeff`](@ref), [`GaussianRational`](@ref), exact radicals, `Symbolics` conversion, and linear-time summation.
- [Unit phases and harmonics](@ref) covers [`expim`](@ref), trigonometric conversions, and single- or multi-tone Fourier projection.
- [Rational functions and reduction](@ref) covers [`partial_fractions`](@ref), polynomial identities via [`AlgebraicRelation`](@ref), and pre-compiled substitution rules.
- [Exact linear algebra](@ref) covers fraction-free LU, linear solves, RREF, characteristic polynomials, and square-root-free Hermitian factorization.
- [Perturbation theory and series](@ref) covers weighted power counting, truncation, and formal Laurent and Puiseux expansions.
- [Numeric evaluation](@ref) covers AD-safe evaluation and zero-allocation bytecode programs.
