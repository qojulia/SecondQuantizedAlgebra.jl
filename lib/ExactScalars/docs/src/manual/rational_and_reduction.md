```@meta
CurrentModule = ExactScalars
```

# Rational functions and reduction

Perturbative resolvents, dressed-state propagators, and Green functions naturally produce ratios of multivariate polynomials. `ExactScalars.jl` keeps denominators partially factored, decomposes rational functions into partial fractions, reduces polynomials modulo algebraic constraints, and pre-compiles repeated substitutions.

```@contents
Pages = ["rational_and_reduction.md"]
Depth = 2:3
```

## Numerator, denominator factors, and partial fractions

Dividing two polynomials produces a canonical rational function whose denominator factors are stored with multiplicities and cancelled by exact polynomial GCD. Inspect cleared numerator and denominator polynomials with `numerator` and `denominator`, inspect the primitive factor list with [`denominator_factors`](@ref), and split a rational function in a chosen variable with [`partial_fractions`](@ref).

```@example ratred
using ExactScalars
using ExactScalars: denominator_factors
using Symbolics: @variables

@variables ω Δ g
G = ExactScalar(ω + g) / ExactScalar(ω - Δ) / ExactScalar(ω + Δ)
numerator(G), denominator(G), denominator_factors(G)
```

```@example ratred
parts = partial_fractions(G, ω)
```

```@docs
denominator_factors
partial_fractions
```

## Algebraic relations and bounded completion

Physical models frequently carry polynomial constraints between parameters, such as Bogoliubov normalization ``|u|^2 - |v|^2 = 1``, ``\mathrm{SU}(2)`` unitarity ``|\alpha|^2 + |\beta|^2 = 1``, or dressed-state dispersion ``\Omega^2 = \Delta^2 + 4g^2``. Encode each identity as an [`AlgebraicRelation`](@ref), optionally complete coupled relations into a confluent bounded rewrite system with [`complete_relations`](@ref), and simplify expressions with [`reduce_relations`](@ref).

```@example ratred
using ExactScalars: AlgebraicRelation, complete_relations, reduce_relations

@variables Ω
disp = AlgebraicRelation(Ω^2, Δ^2 + 4g^2)
reduce_relations(ExactScalar((Δ^2 + 4g^2)^2), disp)
```

```@docs
AlgebraicRelation
complete_relations
reduce_relations
```

## Pre-compiled substitution rules

Standard `SymbolicUtils.substitute` works on any [`ExactScalar`](@ref). When applying the same parameter map across many scalars (for example every entry of an operator or matrix), pre-compile it once into a [`SubstitutionRules`](@ref) with [`compile_rules`](@ref). Pass `conjugates = true` to mirror every non-real rule `z => val` with `conj(z) => conj(val)`.

```@example ratred
using ExactScalars: compile_rules
using SymbolicUtils: substitute

@variables η::Number
rules = compile_rules(η => 1 // 2 + im; conjugates = true)
substitute(ExactScalar(η * conj(η)), rules)
```

```@docs
compile_rules
SubstitutionRules
```
