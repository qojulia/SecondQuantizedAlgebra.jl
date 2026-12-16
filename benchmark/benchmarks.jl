using BenchmarkTools
using SecondQuantizedAlgebra
using Symbolics: @variables, derivative

# Fixed evaluation counts keep both sides of an A/B run comparable and make `tune!`
# unnecessary. Benchmarks below a microsecond set `evals = 100` themselves.
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 1
BenchmarkTools.DEFAULT_PARAMETERS.evals = 1

const SUITE = BenchmarkGroup()

include("commutator.jl")
include("simplify_and_normal_order.jl")
include("indexing.jl")
include("accumulation.jl")
include("unitary.jl")
include("hamiltonian_workflows.jl")
include("numeric_conversion.jl")
include("operator_functions.jl")
include("superoperators.jl")

benchmark_commutator!(SUITE)
benchmark_simplify_and_normal_order!(SUITE)
benchmark_indexing!(SUITE)
benchmark_accumulation!(SUITE)
benchmark_unitary!(SUITE)
benchmark_hamiltonian_workflows!(SUITE)
benchmark_numeric_conversion!(SUITE)
benchmark_operator_functions!(SUITE)
benchmark_superoperators!(SUITE)
