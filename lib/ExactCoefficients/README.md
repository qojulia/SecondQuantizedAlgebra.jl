# ExactCoefficients.jl

Exact scalar coefficient algebra for symbolic physics and perturbation theory.

`ExactCoefficients` provides:

- Two-tier Gaussian rationals (`GaussianRational{Int}` / `GaussianRational{BigInt}`) with
  checked small-tier arithmetic and automatic promotion on overflow.
- Sparse parameter polynomials with exact rational exponents and prime-factorized numeric
  radicals (`√2 * √3 == √6 == √24 / 2`).
- Exact unit phases `expim(x)` with automatic angle addition, cancellation, and Fourier
  decomposition (`exponential_form`, `trigonometric_form`, `phase_terms`).
- Rational-function zero detection and Pythagorean trigonometric/hyperbolic reduction.
- Interoperability with `Symbolics` (`to_num`, `substitute`, `simplify`, `derivative`) and
  optional `Latexify` rendering via a package extension.
