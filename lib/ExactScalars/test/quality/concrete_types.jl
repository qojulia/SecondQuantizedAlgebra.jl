using CheckConcreteStructs: all_concrete
using ExactScalars: ExactScalars
using Test

@testset "CheckConcreteStructs" begin
    for name in names(ExactScalars; all = true)
        isdefined(ExactScalars, name) || continue
        T = getfield(ExactScalars, name)
        T isa Type || continue
        isabstracttype(T) && continue
        if T isa UnionAll
            continue
        end
        isstructtype(T) || continue
        parentmodule(T) === ExactScalars || continue
        @testset "$name" begin
            @test all_concrete(T; verbose = false)
        end
    end
    for T in (
            ExactScalars.GaussianRational{Int},
            ExactScalars.GaussianRational{BigInt},
            ExactScalars.FactorKey{UInt32},
            ExactScalars.FactorKey{ExactScalars.RawExpression},
            ExactScalars.CSRBuilder{ExactScalars.ExactComplex},
            ExactScalars.CSRBuilder{ExactScalars.BigExactComplex},
            ExactScalars.CompiledRel{ExactScalars.ExactComplex},
            ExactScalars.CompiledRel{ExactScalars.BigExactComplex},
            ExactScalars.MultiToneBasis{2},
            ExactScalars.EvalProgram{ExactScalars.ScalarOutput},
            ExactScalars.EvalProgram{ExactScalars.VectorOutput},
        )
        @testset "$T" begin
            @test all_concrete(T; verbose = false)
        end
    end
end
