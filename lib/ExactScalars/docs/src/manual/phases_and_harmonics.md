```@meta
CurrentModule = ExactScalars
```

# Unit phases and harmonics

Time-dependent drives, rotating frames, and Floquet expansions generate unit-modulus phase factors ``e^{i\phi}``. Representing them with [`expim`](@ref) keeps phase products, inverses, and conjugates exact and lets you project Fourier components without symbolic tree expansion.

```@contents
Pages = ["phases_and_harmonics.md"]
Depth = 2:3
```

## Unit phases and exact angles

[`expim`](@ref) (also accessible via `cis(x)` on [`ExactScalar`](@ref)) requires a real argument so that ``\overline{e^{ix}} = e^{-ix}`` and ``|e^{ix}| = 1`` hold identically. Multiplying phases adds their arguments, integer powers stay a single phase, and fractional powers throw an `ArgumentError` instead of guessing a branch.

```@example phases
using ExactScalars
using Symbolics: @variables

@variables ω t θ
expim(ω * t) * expim(θ) / expim(ω * t)
```

Exact rational multiples of ``\pi`` whose denominator divides 12 (all 24th roots of unity) fold directly into ``\mathbb{Q}(i)[\sqrt{2}, \sqrt{3}]`` via `cispi(ExactScalar(r))` and inside `expim(r * π)`.

```@example phases
cispi(ExactScalar(1 // 6)), cispi(ExactScalar(1 // 4))
```

```@docs
expim
```

## Exponential and trigonometric forms

Conversion between unit phases and cosines or sines is always explicit. [`exponential_form`](@ref) rewrites trigonometric functions (and hyperbolic functions when `hyperbolic = true`) into phases, while [`trigonometric_form`](@ref) recombines conjugate phases back into cosines and sines.

```@example phases
using ExactScalars: exponential_form, trigonometric_form

c = exponential_form(cos(ω * t)^2)
c, trigonometric_form(c)
```

```@docs
exponential_form
trigonometric_form
```

## Fourier and multi-tone harmonic projection

To inspect arbitrary phase sums, use [`phase_terms`](@ref). When a time variable `t` appears linearly in the phases, [`frequency_terms`](@ref) separates each linear frequency from any static phase offset. For rotating-wave approximations and multi-tone Floquet Hamiltonians, [`harmonics`](@ref), [`harmonic`](@ref), and [`secular`](@ref) project onto integer multiples of one base frequency `ω` or a tuple of linearly independent frequencies `(ω₁, …, ω_K)`.

```@example phases
using ExactScalars: phase_terms, frequency_terms, harmonic

@variables ω1 ω2 Ω1 Ω2 φ
drive = exponential_form(Ω1 * cos(ω1 * t + φ) + Ω2 * cos(ω2 * t))
harmonics(drive, (ω1, ω2), t)
```

```@example phases
harmonic(drive, (ω1, ω2), t, (1, 0)), secular(drive, (ω1, ω2), t)
```

```@docs
phase_terms
PhaseTerm
frequency_terms
FrequencyTerm
harmonics
harmonic
secular
```
