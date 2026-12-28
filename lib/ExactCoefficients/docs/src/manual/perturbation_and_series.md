```@meta
CurrentModule = ExactCoefficients
```

# Perturbation theory and series

High-order perturbation theory combines power counting across one or more small parameters, monomial-sector filtering, truncated multiplication, and formal series expansions of rational functions, radicals, and analytic calls.

```@contents
Pages = ["perturbation_and_series.md"]
Depth = 2:3
```

## Inspecting variables and monomial sectors

Use [`variables`](@ref) to list symbolic variables (excluding prime radical atoms) and [`poly_terms`](@ref) to split a polynomial coefficient into canonical monomial summands. [`sector`](@ref) extracts all terms matching a target monomial while keeping that monomial intact, and [`coeff`](@ref) strips the monomial to return its coefficient.

```@example pert
using ExactCoefficients
using ExactCoefficients: variables, poly_terms, sector, coeff
using Symbolics: @variables

@variables g Δ κ
p = Coeff(Δ + g * κ + 3g^2 * Δ - g^2 * κ)
sector(p, g^2), coeff(p, g^2)
```

```@docs
variables
poly_terms
sector
coeff
```

## Weighted power counting and truncated arithmetic

[`order_bounds`](@ref), [`truncate_order`](@ref), and [`mul_truncated`](@ref) share a single `weights` convention: pass either a single symbolic variable (weight `1`), a `var => weight` pair, or a collection of `var => weight` pairs. When multiplying two high-order expansions, prefer [`mul_truncated`](@ref) over `truncate_order(a * b, ...)` so over-order monomial pairs are skipped before allocation.

```@example pert
using ExactCoefficients: order_bounds, truncate_order, mul_truncated

weights = (g => 1, κ => 2)
order_bounds(p, weights)
```

```@example pert
q = Coeff(1 + g + g^2 + κ)
mul_truncated(q, q, weights, 2)
```

```@docs
order_bounds
truncate_order
mul_truncated
```

## Formal Taylor, Laurent, and Puiseux series

[`series`](@ref) expands polynomials, rational functions, fractional powers, and analytic calls around `var = 0` up to a target order (including negative Laurent orders and fractional Puiseux orders).

```@example pert
R = Coeff(1) / Coeff(Δ - g)
series(R, g, 4)
```

```@example pert
# Exact expansion of dressed-state splitting Δ * sqrt(1 + 4g^2 / Δ^2) for Δ > 0
Ω = Coeff(Δ) * sqrt(Coeff(1) + Coeff(4g^2) / Coeff(Δ^2))
series(Ω, g, 4)
```

```@docs
series
```
