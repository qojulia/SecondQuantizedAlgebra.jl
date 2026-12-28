using CheckConcreteStructs: all_concrete
using ExactCoefficients: ExactCoefficients
using Test

@testset "CheckConcreteStructs" begin
    for name in names(ExactCoefficients; all = true)
        isdefined(ExactCoefficients, name) || continue
        T = getfield(ExactCoefficients, name)
        T isa Type || continue
        isabstracttype(T) && continue
        if T isa UnionAll
            continue
        end
        isstructtype(T) || continue
        parentmodule(T) === ExactCoefficients || continue
        @testset "$name" begin
            @test all_concrete(T; verbose = false)
        end
    end
    for T in (
            ExactCoefficients.GaussianRational{Int},
            ExactCoefficients.GaussianRational{BigInt},
            ExactCoefficients.Monomial{ExactCoefficients.ExactComplex},
            ExactCoefficients.Monomial{ExactCoefficients.BigExactComplex},
            ExactCoefficients.MultiToneBasis{2},
        )
        @testset "$T" begin
            @test all_concrete(T; verbose = false)
        end
    end
end
