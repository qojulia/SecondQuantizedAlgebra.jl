using SecondQuantizedAlgebra
using Test
using SymbolicUtils: symtype
using Symbolics: @variables

@testset "Time-dependent averages" begin
    h = FockSpace(:cavity)
    a = Destroy(h, :a)
    @variables t

    @testset "lifting and recovery" begin
        leaf = average(a)
        lifted = make_time_dependent(leaf, t)

        @test is_average(lifted)
        @test symtype(lifted) === Number
        @test isequal(undo_average(lifted), undo_average(leaf))
        @test isequal(lifted, make_time_dependent(leaf, t))
        @test !isequal(lifted, make_time_dependent(average(a'), t))
        @test !isequal(make_time_dependent(average(a), t), make_time_dependent(average(a), 2t))
    end

    @testset "compound expressions preserve structure" begin
        compound = 2 * average(a) + average(a' * a)
        lifted = make_time_dependent(compound, t)
        expected = 2 * make_time_dependent(average(a), t) +
            make_time_dependent(average(a' * a), t)
        @test isequal(lifted, expected)
        @test !is_average(make_time_dependent(2a, t))
    end

    @testset "distinct moments survive lifting" begin
        atom = NLevelSpace(:atom, 12)
        x = Transition(atom, :σ, 1, 12)
        y = Transition(atom, :σ, 11, 2)
        i = Index(h, :i, 3, h)
        j = Index(h, :i, 4, h)
        for (left, right) in (
                (x, y),
                (IndexedOperator(a, i), IndexedOperator(a, j)),
                (Destroy(h, :a_1a), a * a),
            )
            difference = average(left) - average(right)
            @test isequal(undo_average(make_time_dependent(difference, t)), left - right)
        end

        k = Index(h, :k, 3, h)
        l = Index(h, :k, 4, h)
        constrained_3 = average(Σ(IndexedOperator(a, i) * IndexedOperator(a, k), i, [k]))
        constrained_4 = average(Σ(IndexedOperator(a, j) * IndexedOperator(a, l), j, [l]))
        @test !isequal(
            make_time_dependent(constrained_3, t),
            make_time_dependent(constrained_4, t),
        )
        @test isequal(
            undo_average(make_time_dependent(constrained_3 - constrained_4, t)),
            undo_average(constrained_3) - undo_average(constrained_4),
        )

        hφ = PhaseSpace(:osc)
        φ = Position(hφ, :φ)
        π_ = Momentum(hφ, :π)
        adj_lifted = inner_adjoint(make_time_dependent(average(φ * π_), t))
        @test is_average(adj_lifted)
        @test isequal(undo_average(adj_lifted), adjoint(φ * π_))
    end

    @testset "space identity and adjoints" begin
        hm = FockSpace(:left) ⊗ FockSpace(:right)
        a1 = Destroy(hm, :a, 1)
        a2 = Destroy(hm, :a, 2)
        @test !isequal(make_time_dependent(average(a1), t), make_time_dependent(average(a2), t))

        h2 = FockSpace(:mode) ⊗ NLevelSpace(:atom, 2)
        aa = Destroy(h2, :a, 1)
        σ = Transition(h2, :σ, 1, 2, 2)
        lifted = make_time_dependent(average(aa' * σ), t)
        @test acts_on(lifted) == [1, 2]

        aladj = inner_adjoint(lifted)
        @test is_average(aladj)
        @test isequal(undo_average(aladj), undo_average(average(σ' * aa)))
    end
end
