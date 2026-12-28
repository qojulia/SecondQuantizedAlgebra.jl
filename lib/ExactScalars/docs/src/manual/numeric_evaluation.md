```@meta
CurrentModule = ExactScalars
```

# Numeric evaluation

Once symbolic manipulation is finished, `ExactScalars.jl` evaluates scalars directly in any numeric or automatic-differentiation type (`Float64`, `ComplexF64`, `BigFloat`, `ForwardDiff.Dual`, and others) without intermediate `Float64` casts or `Symbolics.build_function` JIT overhead.

```@contents
Pages = ["numeric_evaluation.md"]
Depth = 2:3
```

## Direct evaluation

Use [`evaluate`](@ref) for one-off numeric checks, high-precision `BigFloat` evaluation, or evaluating a single [`GaussianRational`](@ref) or [`ExactScalar`](@ref) with a dictionary of parameter values.

```@example eval
using ExactScalars
using ExactScalars: evaluate
using Symbolics: @variables

@variables g Δ
chi = ExactScalar(g^2 / Δ - g^4 / Δ^3)
evaluate(Float64, chi, Dict(g => 0.1, Δ => 2.0))
```

```@example eval
evaluate(BigFloat, sqrt(ExactScalar(2)))
```

```@docs
evaluate
```

## Compiled bytecode evaluation

For ODE right-hand sides, parameter sweeps, or optimization loops over batches of scalars, compile the expressions once with [`compile_eval`](@ref). The resulting [`EvalProgram`](@ref) deduplicates shared variables, radicals, phases, polynomial subexpressions, and rational denominator factors across the entire batch. Allocate a reusable register buffer with [`eval_scratch`](@ref) and call the program directly (`prog(out, scratch, vals)` for batches or `prog(scratch, vals)` for single scalars) with zero allocations, or use [`evaluate!`](@ref).

```@example eval
using ExactScalars: compile_eval, eval_scratch, evaluate!

prog = compile_eval([ExactScalar(g^2 / Δ), ExactScalar(-g^4 / Δ^3)], [g, Δ])
out = Vector{Float64}(undef, 2)
scratch = eval_scratch(Float64, prog)
prog(out, scratch, (0.1, 2.0))
```

Because [`EvalProgram`](@ref) is parametric over the target element type, the same compiled program evaluates with `ForwardDiff.Dual` numbers for exact parameter sensitivities without recompilation:

```@example eval
using ForwardDiff: derivative

sprog = compile_eval(chi, [g, Δ])
derivative(gval -> sprog(typeof(gval), (gval, oftype(gval, 2.0))), 0.1)
```

```@docs
compile_eval
EvalProgram
eval_scratch
evaluate!
```
