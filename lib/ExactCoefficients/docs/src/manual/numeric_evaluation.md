```@meta
CurrentModule = ExactCoefficients
```

# Numeric evaluation

Once symbolic manipulation is finished, `ExactCoefficients.jl` evaluates coefficients directly in any numeric or automatic-differentiation scalar type (`Float64`, `ComplexF64`, `BigFloat`, `ForwardDiff.Dual`, and others) without intermediate `Float64` casts or `Symbolics.build_function` JIT overhead.

```@contents
Pages = ["numeric_evaluation.md"]
Depth = 2:3
```

## Direct evaluation

Use [`evaluate`](@ref) for one-off numeric checks, high-precision `BigFloat` evaluation, or evaluating a single [`GaussianRational`](@ref) or [`Coeff`](@ref) with a dictionary of parameter values.

```@example eval
using ExactCoefficients
using ExactCoefficients: evaluate
using Symbolics: @variables

@variables g Δ
chi = Coeff(g^2 / Δ - g^4 / Δ^3)
evaluate(Float64, chi, Dict(g => 0.1, Δ => 2.0))
```

```@example eval
evaluate(BigFloat, sqrt(Coeff(2)))
```

```@docs
evaluate
```

## Compiled bytecode evaluation

For ODE right-hand sides, parameter sweeps, or optimization loops over batches of coefficients, compile the expressions once with [`compile_eval`](@ref). The resulting [`CoeffProgram`](@ref) deduplicates shared variables, radicals, phases, polynomial subexpressions, and rational denominator factors across the entire batch. Allocate a reusable register buffer with [`eval_scratch`](@ref) and execute with zero allocations via [`evaluate!`](@ref) or [`evaluate_scalar`](@ref).

```@example eval
using ExactCoefficients: compile_eval, eval_scratch, evaluate!, evaluate_scalar

prog = compile_eval([Coeff(g^2 / Δ), Coeff(-g^4 / Δ^3)], [g, Δ])
out = Vector{Float64}(undef, 2)
scratch = eval_scratch(Float64, prog)
evaluate!(out, scratch, prog, (0.1, 2.0))
```

Because [`CoeffProgram`](@ref) is parametric over the target element type, the same compiled program evaluates with `ForwardDiff.Dual` numbers for exact parameter sensitivities without recompilation:

```@example eval
using ForwardDiff: derivative

sprog = compile_eval(chi, [g, Δ])
derivative(gval -> evaluate_scalar(typeof(gval), sprog, (gval, oftype(gval, 2.0))), 0.1)
```

```@docs
compile_eval
CoeffProgram
eval_scratch
evaluate!
evaluate_scalar
```
