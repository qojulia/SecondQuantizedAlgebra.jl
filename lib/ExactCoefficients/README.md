# ExactCoefficients.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://qojulia.github.io/SecondQuantizedAlgebra.jl/ExactCoefficients/dev/)

Exact scalar coefficient algebra for symbolic physics, perturbation theory, and driven open
quantum systems.

## Highlights

- **Exact scalars and radicals:** Two-tier Gaussian rationals (`GaussianRational{Int}` /
  `GaussianRational{BigInt}`) with automatic overflow promotion, sparse multivariate
  polynomials, and prime-factorized numeric radicals (`√2 * √3 == √6 == √24 / 2`) with
  automatic radical-denominator rationalization.
- **Unit phases and harmonics:** Exact unit-modulus phases `expim(x)` with automatic angle
  cancellation, 24th-root folding (`expim_pi`), trigonometric conversion
  (`exponential_form`, `trigonometric_form`), and single- or multi-tone Fourier projection
  (`frequency_terms`, `harmonics`, `harmonic`, `secular`).
- **Rational functions and algebraic reduction:** Partially factored rational functions with
  exact polynomial GCD, `denominator_factors`, univariate `partial_fractions` over symbolic
  parameter coefficients, bounded Buchberger completion (`AlgebraicRelation`,
  `complete_relations`, `reduce_relations`), and pre-compiled substitution rules
  (`compile_rules`).
- **Exact symbolic linear algebra:** Fraction-free Bareiss `exact_lu`, `exact_solve`, and
  `rref`, division-free Samuelson–Berkowitz `charpoly`, and square-root-free Bunch–Kaufman
  `hermitian_ldlt`.
- **Perturbation theory and zero-allocation evaluation:** Weighted order bounds and
  truncation (`order_bounds`, `truncate_order`, `mul_truncated`), formal Taylor/Laurent/Puiseux
  `series`, direct AD-safe `evaluate`, and CSE-deduplicated bytecode evaluation
  (`compile_eval`, `eval_scratch`, `evaluate!`, `evaluate_scalar`).
- **Ecosystem interop:** Lowering to `Symbolics` (`to_num`, `to_symbolic`, `substitute`,
  `simplify`, `derivative`), optional `Latexify` rendering, and `MutableArithmetics`
  extensions.

## Quick start

```julia
using ExactCoefficients
using ExactCoefficients: exact_solve, compile_eval, evaluate
using Symbolics: @variables

@variables g Δ ω t

# Exact 4th-order expansion of a dispersive denominator
series(Coeff(g^2) / Coeff(Δ^2 - g^2), g, 4)

# Multi-tone or single-tone secular harmonic projection
secular(Coeff(Δ) + Coeff(g) * (expim(ω * t) + expim(-ω * t)) / 2, ω, t)

# Direct numeric or AD-safe evaluation
evaluate(Float64, Coeff(g^2) / Coeff(Δ^2 - g^2), Dict(g => 0.1, Δ => 2.0))
```

## Documentation

Build the standalone documentation locally with:

```sh
make docs-exact
```
