# ExactScalars.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://qojulia.github.io/SecondQuantizedAlgebra.jl/ExactScalars/dev/)

Exact scalar algebra for symbolic physics, perturbation theory, and driven open quantum
systems.

## Highlights

- **Exact scalars and radicals:** Two-tier Gaussian rationals (`GaussianRational{Int}` /
  `GaussianRational{BigInt}`) with automatic overflow promotion, sparse multivariate
  polynomials, closed `real`/`imag`/`abs`/`abs2`, and prime-factorized numeric radicals
  (`√2 * √3 == √6 == √24 / 2`) with automatic radical-denominator rationalization.
- **Unit phases and harmonics:** Exact unit-modulus phases `expim(x)` (and `cis`/`cispi` on
  `ExactScalar` with automatic 24th-root folding), trigonometric conversion
  (`exponential_form`, `trigonometric_form`), and single- or multi-tone Fourier projection
  (`frequency_terms`, `harmonics`, `harmonic`, `secular`).
- **Rational functions and algebraic reduction:** Partially factored rational functions with
  exact polynomial GCD, `numerator`/`denominator`, `denominator_factors`, univariate
  `partial_fractions` over symbolic parameter coefficients, bounded Buchberger completion
  (`AlgebraicRelation`, `complete_relations`, `reduce_relations`), and pre-compiled
  substitution rules (`compile_rules`, `SubstitutionRules`).
- **Exact symbolic linear algebra:** Standard `LinearAlgebra` dispatch for fraction-free
  Bareiss `lu`, `\`, `F \ b`, `det`, `inv`, `rank`, `nullspace`, and square-root-free
  Bunch–Kaufman `ldlt`, alongside `rref` and division-free Samuelson–Berkowitz `charpoly`.
- **Perturbation theory and zero-allocation evaluation:** Weighted order bounds and
  truncation (`order_bounds`, `truncate_order`, `mul_truncated`), formal Taylor/Laurent/Puiseux
  `series`, direct AD-safe `evaluate`, and callable CSE-deduplicated bytecode programs
  (`compile_eval`, `EvalProgram`, `eval_scratch`, `evaluate!`).
- **Ecosystem interop:** Lowering to `Symbolics` (`to_num`, `to_symbolic`, `substitute`,
  `simplify`, `derivative`), optional `Latexify` rendering, and `MutableArithmetics`
  extensions.

## Quick start

```julia
using ExactScalars
using ExactScalars: compile_eval, evaluate
using LinearAlgebra: lu, ldlt
using Symbolics: @variables

@variables g Δ ω t

# Exact 4th-order expansion of a dispersive denominator
series(ExactScalar(g^2) / ExactScalar(Δ^2 - g^2), g, 4)

# Single- or multi-tone secular harmonic projection
secular(ExactScalar(Δ) + ExactScalar(g) * (expim(ω * t) + expim(-ω * t)) / 2, ω, t)

# Direct numeric or AD-safe evaluation
evaluate(Float64, ExactScalar(g^2) / ExactScalar(Δ^2 - g^2), Dict(g => 0.1, Δ => 2.0))
```

## Documentation

Build the standalone documentation locally with:

```sh
make docs-exact
```
