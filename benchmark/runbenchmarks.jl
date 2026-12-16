include("benchmarks.jl")

results = BenchmarkTools.run(SUITE; verbose = true)
display(minimum(results))

BenchmarkTools.save("benchmarks_output.json", minimum(results))
