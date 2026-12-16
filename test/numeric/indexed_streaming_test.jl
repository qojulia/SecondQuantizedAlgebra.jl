import SecondQuantizedAlgebra as SQA
import QuantumOpticsBase as QOB
import QuantumToolbox as QTB
using Test: @test, @testset, @test_throws
using Symbolics: @variables

@testset "Streaming indexed sums" begin
    h = SQA.NLevelSpace(:stream_atom, 2)
    i = SQA.Index(h, :i, 2, h)
    j = SQA.Index(h, :j, 2, h)
    P = SQA.Transition(h, :σ, 2, 2)
    Pi = SQA.IndexedOperator(P, i)
    Pj = SQA.IndexedOperator(P, j)
    S = SQA.Σ(Pi, i)
    D = SQA.Σ(SQA.Σ(Pi * Pj, j), i)
    excluded = SQA.Σ(SQA.Σ(Pi * Pj, i, [j]), j)
    gi = SQA.IndexedVariable(:site_g, i)
    weighted = SQA.Σ(gi * Pi, i)
    parameters = Dict(SQA.substitute(gi, Dict(SQA.index_sym(i) => k)) => k for k in 1:2)
    @variables g
    b = QOB.tensor(QOB.NLevelBasis(2), QOB.NLevelBasis(2))
    for target in (b, (2, 2))
        expected = SQA.to_numeric(S, target, Dict(1 => [1, 2]))
        actual = SQA.to_numeric(S, target)
        @test Matrix(actual.data) ≈ Matrix(expected.data)
        @test Matrix(actual.data) ≈ ComplexF64[0 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 2]
        @test Matrix(SQA.to_numeric(g * S, target; parameter = Dict(g => 3)).data) ≈ 3 * Matrix(expected.data)
        @test Matrix(SQA.to_numeric(excluded, target).data) ≈ Matrix(expected.data)^2 - Matrix(expected.data)
        if target isa Tuple
            parameterized = SQA.to_numeric(g * S, target; default_time_dependence = false)
            @test Matrix(parameterized(Dict(g => 3), 0.5).data) ≈ 3 * Matrix(expected.data)
        else
            @test_throws ArgumentError SQA.to_numeric(g * S, target)
        end
        weighted_matrix = Matrix(SQA.to_numeric(weighted, target, Dict(1 => [1, 2]), SQA.NO_SUBS, parameters).data)
        @test sort(real.([weighted_matrix[k, k] for k in 1:4])) == [0, 1, 2, 3]
        @test Matrix(SQA.to_numeric(weighted, target; parameter = parameters).data) ≈ weighted_matrix
        @test Matrix(SQA.to_numeric(cos(weighted), target; parameter = parameters).data) ≈ cos(weighted_matrix)
        timed = SQA.to_numeric(g * D, target; time_parameter = Dict(g => t -> 1 + t))
        @test Matrix((target isa Tuple ? timed(nothing, 0.5) : QOB.sparse(QOB.static_operator(timed(0.5)))).data) ≈ 1.5 * Matrix(expected.data)^2
        @test Matrix(SQA.to_numeric(D, target).data) ≈ Matrix(expected.data)^2
        @test Matrix(SQA.to_numeric(cos(S), target).data) ≈ cos(Matrix(expected.data))
    end
end

struct StreamingProbe <: SQA.NumericBackend end
struct ProbeSubBasis
    dim::Int
    calls::Base.RefValue{Int}
end
struct ProbeBasis
    subs::Vector{ProbeSubBasis}
end
SQA.numeric_subbases(::StreamingProbe, b::ProbeBasis) = b.subs
SQA.numeric_dim(::StreamingProbe, s::ProbeSubBasis) = s.dim
function SQA.numeric_operator(::StreamingProbe, alg::SQA.OpAlgebra, op::SQA.Op, s::ProbeSubBasis)
    s.calls[] += 1
    return SQA.numeric_operator(alg, op, s.dim)
end

@testset "Indexed assignment accumulation" begin
    # Verify uncached streaming: `a'` on slot 1 is re-evaluated for each of the 3 site assignments
    # (3 calls on slot 1 instead of 1 cached call) alongside 1 call per site on slots 2..4.
    h = SQA.tensor(SQA.FockSpace(:c), SQA.NLevelSpace(:probe_atom, 2))
    a = SQA.Destroy(h, :a, 1)
    i = SQA.Index(h, :i, 3, 2)
    P = SQA.IndexedOperator(SQA.Transition(h, :σ, 2, 2, 2), i)
    cavity_calls = Ref(0)
    atom_calls = Ref(0)
    b = ProbeBasis([ProbeSubBasis(2, cavity_calls), (ProbeSubBasis(2, atom_calls) for _ in 1:3)...])
    ctx = SQA.NumericContext(StreamingProbe(), b, SQA.NO_SUBS, Dict(1 => [1], 2 => [2, 3, 4]))
    result = SQA.static_operator(SQA.Σ(a' * a * P, i), ctx, SQA.EagerOperator())
    @test cavity_calls[] == 6
    @test atom_calls[] == 3
    @test sort(real.([result[k, k] for k in 1:16])) == [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3]
end
