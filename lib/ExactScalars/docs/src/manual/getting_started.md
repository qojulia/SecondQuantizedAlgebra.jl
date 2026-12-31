```@meta
CurrentModule = ExactScalars
```

# Getting started

`ExactScalars.jl` provides an exact scalar algebra tailored to symbolic quantum physics, perturbation theory, and driven open systems. Every expression stays in a canonical [`ExactScalar`](@ref) representation that keeps Gaussian rationals, prime-factorized radicals, partially factored rational functions, and unit phases exact.

```@contents
Pages = ["getting_started.md"]
Depth = 2:3
```

## Installation

Install `ExactScalars.jl` from the Julia package manager:

```julia-repl
pkg> add ExactScalars
```

Because `ExactScalars` uses `Symbolics.@variables` for symbolic parameters, most workflows load both packages:

```@example gs
using ExactScalars
using Symbolics: @variables
```

## Public API conventions

Only six core symbols are exported: `ExactScalar`, `expim`, `series`, `partial_fractions`, `harmonics`, and `secular`. Standard algebraic and matrix operations extend `Base` (`real`, `imag`, `abs`, `abs2`, `numerator`, `denominator`, `cis`, `cispi`, `sum`, `\`) and `LinearAlgebra` (`lu`, `ldlt`, `det`, `inv`, `rank`, `nullspace`, `norm`). All remaining public operations are declared `@public` and imported explicitly as needed (for example `using ExactScalars: compile_eval, evaluate`).

## A first workflow

Declare symbolic parameters with `@variables`, lift them into [`ExactScalar`](@ref), and mix exact rationals, radicals, rational functions, and unit phases freely.

```@example gs
@variables g Δ ω t

# Exact radical arithmetic and rational function cancellation
c = sqrt(ExactScalar(2)) * sqrt(ExactScalar(3)) + ExactScalar(g^2) / ExactScalar(Δ^2 - g^2)
```

Expand in powers of a small coupling `g` with [`series`](@ref):

```@example gs
series(c, g, 4)
```

Extract Fourier harmonics of a driven amplitude with [`expim`](@ref), [`harmonics`](@ref), and [`secular`](@ref):

```@example gs
drive = ExactScalar(Δ) + ExactScalar(g) * (expim(ω * t) + expim(-ω * t)) / 2
harmonics(drive, ω, t)
```

```@example gs
secular(drive, ω, t)
```

When you are ready to evaluate numerically, either call [`evaluate`](@ref) directly for one-off values or compile a reusable callable bytecode program with [`compile_eval`](@ref) for parameter sweeps and automatic differentiation:

```@example gs
using ExactScalars: evaluate
evaluate(Float64, ExactScalar(g^2) / ExactScalar(Δ^2 - g^2), Dict(g => 0.1, Δ => 2.0))
```

## Where to go next

- [Numbers and polynomials](@ref) covers [`ExactScalar`](@ref), [`GaussianRational`](@ref), exact radicals, `Base` projections, and `Symbolics` conversion.
- [Unit phases and harmonics](@ref) covers [`expim`](@ref), `cispi`, trigonometric conversions, and single- or multi-tone Fourier projection.
- [Rational functions and reduction](@ref) covers [`partial_fractions`](@ref), polynomial identities via [`AlgebraicRelation`](@ref), and pre-compiled substitution rules.
- [Exact linear algebra](@ref) covers fraction-free `lu` and `\`, RREF, characteristic polynomials, and square-root-free Hermitian `ldlt`.
- [Perturbation theory and series](@ref) covers weighted power counting, truncation, and formal Laurent and Puiseux expansions.
- [Numeric evaluation](@ref) covers AD-safe evaluation and callable zero-allocation bytecode programs.
