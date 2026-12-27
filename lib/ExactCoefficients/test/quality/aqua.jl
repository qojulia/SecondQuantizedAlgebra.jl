using Aqua: Aqua
using ExactCoefficients: ExactCoefficients
using Test

@testset "Aqua" begin
    Aqua.test_all(ExactCoefficients)
end
