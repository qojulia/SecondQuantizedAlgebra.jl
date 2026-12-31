```@raw html
---
layout: home

hero:
  name: ExactScalars.jl
  text: Exact scalar algebra for symbolic physics
  tagline: Manipulate Gaussian rationals, prime-factorized radicals, rational functions, unit phases, and perturbative series in Julia with zero-allocation compiled evaluation.
  actions:
    - theme: brand
      text: Get started
      link: manual/getting_started/
    - theme: alt
      text: Examples
      link: examples/schrieffer_wolff_dispersive/
    - theme: alt
      text: View on GitHub
      link: https://github.com/qojulia/SecondQuantizedAlgebra.jl
  image:
    src: assets/logo.svg
    alt: ExactScalars.jl logo

features:
  - icon: "ℚ(i)"
    title: Exact scalars and radicals
    details: Two-tier Gaussian rationals with overflow promotion, sparse multivariate polynomials, and prime-factorized numeric radicals.
  - icon: "e^{iθ}"
    title: Unit phases and harmonics
    details: Exact unit-modulus phases with automatic angle cancellation, 24th-root folding, and single- or multi-tone Fourier projection.
  - icon: "p/q"
    title: Rational functions and reduction
    details: Partially factored rational functions, exact partial fractions, and bounded Groebner-style reduction modulo polynomial identities.
  - icon: "LU"
    title: Symbolic linear algebra
    details: Fraction-free Bareiss lu and solves, division-free Samuelson–Berkowitz characteristic polynomials, and square-root-free Hermitian ldlt.
  - icon: "O(gⁿ)"
    title: Perturbation series and fast eval
    details: Exact Laurent and Puiseux expansions, weighted order truncation, and callable zero-allocation bytecode programs compatible with ForwardDiff.
---
```

```@meta
CurrentModule = ExactScalars
```

`ExactScalars.jl` is the exact scalar algebra engine behind [`SecondQuantizedAlgebra.jl`](https://qojulia.github.io/SecondQuantizedAlgebra.jl/stable/). It keeps rational numbers, prime-factorized radicals, multivariate polynomials, partially factored rational functions, and exact unit phases canonical without hitting generic symbolic tree blow-up, and lowers cleanly to `Symbolics` or zero-allocation numeric programs.

## Quick start

Install the package with Julia's package manager:

```julia-repl
pkg> add ExactScalars
```

Build exact rational functions, expand perturbatively, project Fourier harmonics, and evaluate numerically:

```@example home
using ExactScalars
using Symbolics: @variables

@variables g Δ ω t

# Exact dispersive denominator and 4th-order expansion in g
R = ExactScalar(g^2) / ExactScalar(Δ^2 - g^2)
series(R, g, 4)
```

```@example home
# Exact radical cancellation and secular harmonic projection
c = sqrt(ExactScalar(2)) * sqrt(ExactScalar(3)) + ExactScalar(g) * (expim(ω * t) + expim(-ω * t)) / 2
secular(c, ω, t)
```
