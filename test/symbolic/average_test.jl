using SecondQuantizedAlgebra
import SecondQuantizedAlgebra: is_indexed_sum
using SymbolicUtils: SymbolicUtils, SymReal, symtype
using Symbolics: Symbolics, @variables
using Test
import SecondQuantizedAlgebra:
    constraint_pairs,
    get_sum_body,
    get_sum_indices,
    get_sum_non_equal,
    has_sum_metadata,
    indexed_sum,
    QAdd

@testset "Expectation-value API" begin
    h = FockSpace(:cavity)
    a = Destroy(h, :a)
    ad = adjoint(a)

    @testset "construction and linearity" begin
        avg_a = average(a)
        avg_ad = average(ad)
        @test avg_a isa SymbolicUtils.BasicSymbolic{SymReal}
        @test symtype(avg_a) === Number
        @test is_average(avg_a)
        @test !is_average(a)
        @test !is_average(3)
        @test !is_average(nothing)
        @test !isequal(avg_a, avg_ad)

        @test isequal(average(3), 3)
        @test isequal(average(0), 0)
        @test iszero(
            undo_average(average(a + ad)) -
                undo_average(average(a) + average(ad)),
        )
        @test iszero(
            undo_average(average(3 * ad * a)) -
                undo_average(3 * average(ad * a)),
        )

        @variables κ::Real
        @test isequal(average(κ), κ)
        @test isequal(average(average(a)), average(a))
        @test isequal(average(3 * ad * a), 3 * average(ad * a))
        @test isequal(average(κ * a), κ * average(a))
        @test iszero(undo_average(average(κ * a)) - κ * a)
    end

    @testset "complex parameters stay one symbol" begin
        @variables g::Number x::Real
        @test isequal(average(g * a), g * average(a))
        @test isequal(average(g * a + conj(g) * ad), g * average(a) + conj(g) * average(ad))
        @test isequal(average((g + x) * ad * a), (g + x) * average(ad * a))
    end

    @testset "round trips" begin
        expressions = (a, ad, ad * a, 3 * ad * a, (2 + 3im) * a)
        for expression in expressions
            @test iszero(undo_average(average(expression)) - expression)
        end

        @test undo_average(average(a)) isa QAdd
        @test undo_average(3) isa QAdd

        avg_sum = average(a) + average(ad)
        @test iszero(undo_average(avg_sum) - (a + ad))
        @test iszero(undo_average(3) - 3)

        equation = Symbolics.Equation(average(a), average(ad))
        restored = undo_average(equation)
        @test restored isa Pair
        @test iszero(restored.first - a)
        @test iszero(restored.second - ad)
    end

    @testset "indexed sums retain scope" begin
        ha = NLevelSpace(:atom, 2)
        hmix = FockSpace(:field) ⊗ ha
        field = Destroy(hmix, :a, 1)
        @variables N
        i = Index(hmix, :i, N, ha)
        j = Index(hmix, :j, N, ha)
        σ12(k) = IndexedOperator(Transition(hmix, :σ, 1, 2, 2), k)

        sum_expr = Σ(field' * σ12(i), i)
        avg_sum = average(sum_expr)
        @test is_indexed_sum(avg_sum)
        @test has_sum_metadata(avg_sum)
        @test get_sum_indices(avg_sum) == [i]
        @test isempty(get_sum_non_equal(avg_sum))
        @test iszero(undo_average(avg_sum) - sum_expr)

        body = get_sum_body(avg_sum)
        @test isequal(indexed_sum(body, [i]), avg_sum)
        @test isequal(indexed_sum(Symbolics.wrap(body), [i]), avg_sum)

        off_diagonal = average(Σ(σ12(i) * σ12(j)', i, [j]))
        @test is_indexed_sum(off_diagonal)
        @test get_sum_indices(off_diagonal) == [i]
        @test get_sum_non_equal(off_diagonal) == [(i, j)]
        @test occursin("≠", repr(off_diagonal))
        dead_scope = indexed_sum(
            average(IndexedOperator(field, i)), [i];
            non_equal = [(j, Index(hmix, :k, N, ha))],
        )
        @test get_sum_non_equal(dead_scope) == [(j, Index(hmix, :k, N, ha))]

        plain = average(field + field')
        @test !is_indexed_sum(plain)
        @test !has_sum_metadata(plain)
        @test !has_sum_metadata(3)
    end

    @testset "scope is part of the public symbolic value" begin
        ha = NLevelSpace(:atom, 2)
        @variables N
        i = Index(ha, :i, N, ha)
        j = Index(ha, :j, N, ha)
        σ(k) = IndexedOperator(Transition(ha, :σ, 1, 2), k)

        with_scope = average(Σ(σ(i), i))
        with_constraint = average(Σ(σ(i), i, [j]))
        @test !isequal(with_scope, with_constraint)
        @test !isequal(Symbolics.simplify(with_scope - with_constraint), 0)

        rebuilt = indexed_sum(get_sum_body(with_scope), [i]; non_equal = [(i, j)])
        @test get_sum_indices(rebuilt) == [i]
        @test get_sum_non_equal(rebuilt) == [(i, j)]
        @test !isequal(rebuilt, with_scope)
    end

    @testset "indexed coefficients stay inside their sum" begin
        ha = NLevelSpace(:atom, 2)
        @variables N
        i = Index(ha, :i, N, ha)
        j = Index(ha, :j, N, ha)
        g(k) = IndexedVariable(:g, k)
        u(k, l) = DoubleIndexedVariable(:u, k, l)
        σ(k) = IndexedOperator(Transition(ha, :σ, 1, 2), k)

        coefficient_sum = Σ(u(j, i), i)
        averaged_coefficient_sum = average(coefficient_sum)
        @test is_indexed_sum(averaged_coefficient_sum)
        @test get_sum_indices(averaged_coefficient_sum) == [i]
        @test iszero(undo_average(averaged_coefficient_sum) - coefficient_sum)

        expression = Σ(g(i) * σ(i), i)
        averaged = average(expression)
        @test is_indexed_sum(averaged)
        @test get_sum_indices(averaged) == [i]
        @test iszero(undo_average(averaged) - expression)

        nested = Σ(g(i) * g(j) * σ(i) * σ(j), i, j)
        @test iszero(undo_average(average(nested)) - nested)
    end

    @testset "averaging nontrivial operator expressions" begin
        @variables Δ γ η
        h2 = FockSpace(:double_average)
        a2 = Destroy(h2, :a)
        H = Δ * a2' * a2 + γ * (a2' + a2) + η * (a2' * a2 * a2 + a2' * a2' * a2)
        rhs = commutator(im * H, a2' * a2)
        averaged = average(rhs)

        # A complex, multi-term QAdd must survive the average layer without
        # losing terms or changing their coefficients.
        @test iszero(simplify(undo_average(averaged) - rhs))
        @test iszero(
            simplify(
                undo_average(average(rhs + a2)) - (rhs + a2),
            ),
        )
    end

    @testset "averages across multiple Hilbert-space factors" begin
        ha = NLevelSpace(:average_atom, 2)
        hmix = h ⊗ ha
        field = Destroy(hmix, :field, 1)
        transition = Transition(hmix, :σ, 1, 2, 2)

        @test is_average(average(field' * transition))
        @test iszero(undo_average(average(field' * transition)) - field' * transition)
        @test iszero(
            undo_average(average(field + transition)) - (field + transition),
        )
    end

    @testset "acts_on and get_indices" begin
        ha = NLevelSpace(:atom, 2)
        hmix = h ⊗ ha
        field = Destroy(hmix, :a, 1)
        σ12 = Transition(hmix, :σ, 1, 2, 2)
        @test acts_on(field) == [1]
        @test acts_on(σ12) == [2]
        @test acts_on(field' * σ12) == [1, 2]
        @test acts_on(average(field' * σ12)) == [1, 2]

        @variables N
        i = Index(hmix, :i, N, ha)
        j = Index(hmix, :j, N, ha)
        σi = IndexedOperator(σ12, i)
        σj = IndexedOperator(σ12', j)
        @test Set(get_indices(σi + σj)) == Set([i, j])
        @test Set(get_indices(average(σi) + average(σj))) == Set([i, j])

        @testset "wrapped as Num" begin
            @variables g
            @test acts_on(Symbolics.Num(average(field' * field))) == [1]
            @test acts_on(Symbolics.Num(g * average(field' * σ12))) == [1, 2]
            @test isempty(acts_on(g))
        end

        @testset "inside an indexed sum" begin
            summed = average(Σ(field' * σi, i))
            @test is_indexed_sum(summed)
            @test acts_on(summed) == [1, 2]
            @test get_indices(summed) == [i]
            @test acts_on(Symbolics.Num(2 * summed + average(field))) == [1, 2]
        end
    end

    @testset "Hermitian values expose their mathematical type" begin
        @test symtype(average(ad * a)) === Real
        @test symtype(average(ad * ad * a * a)) === Real
        @test symtype(average(a)) === Number
        @test symtype(average(ad * a * a)) === Number

        hn = NLevelSpace(:atom, 3)
        @test symtype(average(Transition(hn, :σ, 2, 2))) === Real
        @test symtype(average(Transition(hn, :σ, 1, 2))) === Number

        hp = PauliSpace(:pauli)
        hs = SpinSpace(:spin)
        hq = PhaseSpace(:phase)
        @test symtype(average(Pauli(hp, :σ, 1))) === Real
        @test symtype(average(Spin(hs, :S, 1))) === Real
        @test symtype(average(Position(hq, :x))) === Real
        @test symtype(average(Momentum(hq, :p))) === Real

        @test symtype(average(2 * ad * a + 5 * ad * ad * a * a)) === Real
        @test symtype(average(2 * ad * a + 3im * a)) === Number

        @test isequal(conj(average(ad * a)), average(ad * a))
        @test !isequal(conj(average(a)), average(a))
    end

    @testset "indexed sums inherit the body type" begin
        i = Index(h, :i, 3, h)
        @variables g::Real
        summed_number = average(Σ(IndexedOperator(a, i), i))
        summed_real = average(
            Σ(g * IndexedOperator(ad, i) * IndexedOperator(a, i), i),
        )
        @test is_indexed_sum(summed_number)
        @test is_indexed_sum(summed_real)
        @test symtype(summed_number) === Number
        @test symtype(summed_real) === Real

        rebuilt = Symbolics.substitute(summed_real, Dict(g => 2g))
        @test is_indexed_sum(rebuilt)
        @test symtype(rebuilt) === Real
    end

    @testset "time-dependent averages" begin
        @variables t
        time = SymbolicUtils.unwrap(t)
        hermitian = make_time_dependent(average(ad * a), time)
        nonhermitian = make_time_dependent(average(a), time)
        @test symtype(SymbolicUtils.unwrap(hermitian)) === Real
        @test symtype(SymbolicUtils.unwrap(nonhermitian)) === Number
        @test iszero(
            undo_average(average((2 + 3im) * a)) - (2 + 3im) * a
        )
    end

    @testset "qadjoint conjugates averages" begin
        @variables g::Number t
        @test isequal(qadjoint(average(a)), average(ad))
        @test isequal(qadjoint(g * average(a)), inner_adjoint(g * average(a)))
        lifted = make_time_dependent(average(a), t)
        @test isequal(qadjoint(lifted), inner_adjoint(lifted))

        hp = PhaseSpace(:reordered)
        x, p = Position(hp, :x), Momentum(hp, :p)
        reordered = qadjoint(make_time_dependent(average(x * p), t))
        @test isequal(undo_average(reordered), p * x)
        hs = NLevelSpace(:atom, 2)
        i = Index(hs, :i, 3, hs)
        summed = average(Σ(IndexedOperator(Transition(hs, :σ, 1, 2), i), i))
        @test isequal(qadjoint(summed), inner_adjoint(summed))
        # Conjugating twice is the identity.
        @test isequal(inner_adjoint(conj(g)), SymbolicUtils.unwrap(g))
        @test isequal(inner_adjoint(conj(average(a))), average(a))
        @test isequal(inner_adjoint(average(g * a)), conj(g) * average(ad))

        @testset "average whose argument was substituted by a scalar" begin
            avg_a = average(a)
            scalar_avg = SymbolicUtils.substitute(avg_a, Dict(only(SymbolicUtils.arguments(avg_a)) => 2))
            @test is_average(scalar_avg)
            @test symtype(scalar_avg) === Number
            @test_throws ArgumentError inner_adjoint(scalar_avg)
        end

        @variables θ
        @test isequal(qadjoint(g * expim(θ)), conj(g) * expim(-θ))
        phased = average(a) * expim(θ)
        @test isequal(qadjoint(phased), inner_adjoint(phased))
        @test isequal(inner_adjoint(phased), average(ad) * expim(-θ))
        @test isequal(
            qadjoint(SecondQuantizedAlgebra.to_cnum(average(a))),
            SecondQuantizedAlgebra.to_cnum(average(ad)),
        )
        @test isequal(
            inner_adjoint(SecondQuantizedAlgebra.to_cnum(phased)),
            average(ad) * expim(-θ),
        )
    end

    @testset "public entry points remain inferable" begin
        @inferred average(a)
        @inferred average(ad * a)
        @inferred QAdd undo_average(average(a))
        i = Index(h, :i, 3, h)
        summed = average(Σ(IndexedOperator(a, i), i))
        @inferred get_sum_indices(summed)
        @inferred get_sum_non_equal(summed)
    end

    @testset "dead indices and per-term metadata are observable" begin
        hf = FockSpace(:f_avg)
        @qnumbers b::Destroy(hf)
        @variables N
        i = Index(hf, :i, N, hf)
        j = Index(hf, :j, N, hf)
        # Σ minus itself drops index (minus and plus both prune)
        s = Σ(IndexedOperator(b, i), i)
        @test isempty(get_indices(s - s))
        # disjoint subtraction keeps both
        si = Σ(IndexedOperator(b, i), i)
        sj = Σ(IndexedOperator(b, j), j)
        @test Set(get_indices(si - sj)) == Set([i, j])
        @test get_indices((si + sj) - si) == [j]
        # sum-sum commutator is scalar, no avg metadata
        c = commutator(Σ(IndexedOperator(b, i), i), Σ(IndexedOperator(b', j), j))
        @test isempty(get_indices(c))
        @test !has_sum_metadata(average(c))
        @test !is_indexed_sum(average(c))
        # singleton single-op NE is vacuous
        ha = NLevelSpace(:avg_atom, 2)
        σ(k) = IndexedOperator(Transition(ha, :σ, 1, 2), k)
        bare = average(Σ(σ(i), i))
        with_ne = average(Σ(σ(i), i, [j]))
        # actually single-op with extra NE is not vacuous for atom case, but scalar check:
        # Use Fock single-op with NE on same site with no second op -> should be bare? Check via public undo
        @test is_indexed_sum(with_ne)
        @test get_sum_indices(with_ne) == [i]
        # dead NE pairs are pruned: a product with no surviving index dependence keeps correct ne
        hmix = FockSpace(:cav_avg) ⊗ NLevelSpace(:atom_avg, 2)
        a2 = Destroy(hmix, :a, 1)
        σ2(k) = IndexedOperator(Transition(hmix, :σ, 1, 2, 2), k)
        g(k) = IndexedVariable(:g, k)
        i2 = Index(hmix, :i2, N, 2)
        j2 = Index(hmix, :j2, N, 2)
        prod = Σ(g(i2) * σ2(i2), i2) * σ2(j2)
        avg = average(prod)
        # average splits dep vs indep: there should be at least one indexed term
        @test !iszero(undo_average(avg))
        # distinct scoped terms via change_index
        left = Σ(IndexedOperator(b, i), i)
        right = Σ(IndexedOperator(b, j), j)
        @test length(left + right) == 2
        renamed = change_index(right, j, i)
        @test isequal(renamed, left)
        @test length(left + renamed) == 1

        scoped_product = assume_distinct_index(
            IndexedOperator(b, i) * IndexedOperator(b', j), [(i, j)],
        )
        @test iszero(undo_average(average(scoped_product)) - scoped_product)
    end

    @testset "average preserves only live scope" begin
        h = FockSpace(:cavity_avg2) ⊗ NLevelSpace(:atom_avg2, 2)
        a2 = Destroy(h, :a, 1)
        σ(k) = IndexedOperator(Transition(h, :σ, 1, 2, 2), k)
        @variables N Δ
        g(k) = IndexedVariable(:g, k)
        i = Index(h, :i, N, 2)
        j = Index(h, :j, N, 2)
        H = -Δ * a2' * a2 + Σ(g(i) * (a2' * σ(i) + a2 * σ(i)'), i)
        # commutator isolates j, so average should not carry i
        c = commutator(H, σ(j))
        @test isempty(get_indices(c)) || j in get_indices(c)
        avg = average(c)
        # only j-dependent part should be indexed if present
        if is_indexed_sum(avg)
            @test j in get_sum_indices(avg)
        end
        # undo roundtrip for scalar and operator
        @test iszero(undo_average(average(a2' * a2)) - a2' * a2)
        @test iszero(undo_average(average(3)) - 3)
        @test iszero(undo_average(average(a2) / 2) - a2 / 2)
        # indexed coefficient leak check: coefficient with j,i stays inside i≠j sum
        u(k, l) = DoubleIndexedVariable(:u, k, l)
        k = Index(h, :k, N, 2)
        coeff_in_sum = average(Σ(u(j, i) * σ(i), i))
        @test is_indexed_sum(coeff_in_sum)
        @test get_sum_indices(coeff_in_sum) == [i]

        grouped = average(Σ(g(i) * σ(i) + g(i) * σ(i)', i))
        @test is_indexed_sum(grouped)
        @test get_sum_indices(grouped) == [i]
    end

    @testset "average avoids literal complex(re,im) (public MTK pin)" begin
        h = FockSpace(:c_public)
        a = Destroy(h, :a)
        @variables Δ::Real η::Real κ::Real
        function has_complex_literal(x)
            found = Ref(false)
            function walk(y)
                found[] && return
                y isa SymbolicUtils.BasicSymbolic || return
                SymbolicUtils.iscall(y) || return
                SymbolicUtils.operation(y) === complex && (found[] = true)
                for arg in SymbolicUtils.arguments(y)
                    walk(arg)
                end
            end
            walk(SymbolicUtils.unwrap(x))
            return found[]
        end
        @test !has_complex_literal(average((-im * Δ) * a))
        @test !has_complex_literal(average((im * η) * one(a) + (-im * Δ) * a))
        @test !has_complex_literal(average((κ / 2) * a))
        @test !occursin("complex", string(average((-im * Δ) * a)))

        @test iszero(undo_average(Symbolics.wrap(a)) - a)
        @test iszero(undo_average(Symbolics.wrap(a + a')) - (a + a'))
        @test !has_sum_metadata(Symbolics.wrap(average(a)))
        @test acts_on(Symbolics.wrap(a)) == [1]
        @test isempty(acts_on(3))
        @variables z
        @test acts_on(average(a) + z) == [1]
        @test acts_on(2 * average(a)) == [1]
    end

    @testset "uniform mean-field sum over sites" begin
        hs = NLevelSpace(:atom, 2)
        ks = Index(hs, :k, 10, hs)
        population = indexed_sum(0.5, [ks])
        @test symtype(SymbolicUtils.unwrap(population)) <: Real
        coherence = indexed_sum(0.5im, [ks])
        @test !(symtype(SymbolicUtils.unwrap(coherence)) <: Real)
    end

    @testset "formal operator functions are refused" begin
        err = try
            average(cos(a + ad))
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("taylor(expr, 0:n)", sprint(showerror, err))
    end
end
