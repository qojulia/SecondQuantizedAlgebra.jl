using Aqua: Aqua
using ExactScalars: ExactScalars
using Test

@testset "Aqua" begin
    Aqua.test_all(ExactScalars)
end
