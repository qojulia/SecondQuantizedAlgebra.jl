using SecondQuantizedAlgebra
using SecondQuantizedAlgebra: coefficient_terms, to_cnum, to_num
using Symbolics: Symbolics, @variables, Num
using SymbolicUtils: SymbolicUtils
using Test

@testset "Operator coefficients" begin
    h = FockSpace(:coefficients)
    a = Destroy(h, :a)

    coefficient(x) = get_prefactor(x * a)
    stored_coefficient(x) = only(x).second

    @testset "get_prefactor and operator scaling" begin
        @variables r g::Number x::Real
        @test coefficient(2) == 2
        @test isequal(coefficient(1 // 4), Complex(Num(1 // 4), Num(0)))
        @test occursin("1//4", string(real(coefficient((1 // 4) * a))))
        @test string(real(coefficient(0.25 * a))) == "0.25"
        @test occursin("1//2", string(real(coefficient(r / 2 * a))))
        @test iszero(simplify((1 // 4) * a + (1 // 4) * a - (1 // 2) * a))
        @test iszero(simplify(((1 // 3) * a) * 3 - a))

        re, im_ = Num(real(g)), Num(imag(g))
        @test isequal(to_num(stored_coefficient(g * a)), Complex(re, im_))
        @test isequal(to_num(stored_coefficient(im * x * g * a)), Complex(-x * im_, x * re))
        @test isequal(stored_coefficient((g * a)'), stored_coefficient(conj(g) * a'))

        q = 2 * a' * a
        @test isequal(q', q)
        @test hash(q') == hash(q)
    end

    @testset "wide sums fold and dedup through public algebra" begin
        @variables p[1:6] ω g κ
        distinct = [Num(k) * p[k] for k in 1:6]
        s = sum(distinct[k] * a for k in 1:6)
        @test length(s) == 1
        @test occursin("p[1]", string(get_prefactor(s)))
        @test occursin("p[6]", string(get_prefactor(s)))
        coalesced = g * a + 2g * a + 3g * a
        @test iszero(simplify(coalesced - 6g * a))
        @test length(coalesced) == 1
        different = g * a + κ * a
        @test length(different) == 1
        @test occursin("g", string(get_prefactor(different)))
        @test occursin("κ", string(get_prefactor(different)))
        @test iszero(simplify(different - (g + κ) * a))
        product = (2g * a) * (3κ * a')
        @test iszero(simplify(product - 6 * g * κ * a * a'))
        cancelling = g * a + κ * a - g * a - κ * a
        @test iszero(cancelling)
        two_ops = p[1] * a + p[2] * a'
        @test length(two_ops) == 2
    end

    @testset "radicals and coefficient_terms on operator prefactors" begin
        @variables g k
        roundtrip(e) = isequal(get_prefactor(e) * a, e)

        inverse_root_six = 1 / sqrt(Num(6))
        weighted = inverse_root_six * a
        @test isequal(stored_coefficient(commutator(weighted, weighted')), to_cnum(1 // 6))

        six = sqrt(Num(2)) * sqrt(Num(3)) * a
        @test Set(only(coefficient_terms(real(get_prefactor(six)))).powers) ==
            Set([Num(2) => 1 // 2, Num(3) => 1 // 2])
        @test roundtrip(six)
        mixed = sqrt(Num(2)) * cbrt(Num(9)) * a
        @test Set(only(coefficient_terms(real(get_prefactor(mixed)))).powers) ==
            Set([Num(2) => 1 // 2, Num(3) => 2 // 3])
        @test roundtrip(mixed)

        p, q = 4294967291, 4294967279
        wide = sqrt(Num(p)) * sqrt(Num(q)) * a
        @test Set(only(coefficient_terms(real(get_prefactor(wide)))).powers) ==
            Set([Num(p) => 1 // 2, Num(q) => 1 // 2])
        @test roundtrip(wide)
        @test get_prefactor(wide * wide) == big(p) * q

        huge = big(3)^50
        left = (huge * im * a) * (cos(g + k) * a)
        @test isequal(left, (cos(g + k) * a) * (huge * im * a))
        @test isequal(get_prefactor(left) * a * a, left)
    end

    @testset "operator arithmetic collects and cancels symbolic quotients" begin
        @variables γ δ β x::Real y::Real g θ::Real
        opposite = (γ / δ) * a + (-γ / δ) * a
        collected = (γ / δ) * a + (β / δ) * a
        @test iszero(simplify(opposite))
        @test iszero(simplify(collected - ((γ + β) / δ) * a))
        @test !iszero(simplify(collected))

        @test iszero((g / (x + im * y)) * a * (g / (x - im * y)) - (g^2 / (x^2 + y^2)) * a)
        @test !iszero((g / (x + 1)) * a - (g / (x + 2)) * a)

        phase = SymbolicUtils.Term{SymbolicUtils.SymReal}(expim, [Symbolics.unwrap(θ)]; type = Number)
        unit_root = Num(SymbolicUtils.Term{SymbolicUtils.SymReal}(sqrt, [phase]; type = Number))
        @test_throws ArgumentError unit_root * a
        scaled_root = Num(SymbolicUtils.Term{SymbolicUtils.SymReal}(sqrt, [2phase]; type = Number))
        retained = scaled_root * a
        @test isequal(get_variables(retained), [Symbolics.unwrap(θ)])
    end

    @testset "steady-state amplitude of a damped oscillator cancels exactly" begin
        @variables q0::Real qd::Real γ::Real F::Real n::Real
        ω0 = 2q0^2
        Δa = 2qd^2 - ω0
        L = hamiltonian_action(-Δa * a' * a - F / (4q0) * (a + a')) +
            γ * (n + 1) * dissipator(a) + γ * n * dissipator(a')
        α = conjugate(a, DisplacementFrame(a, L)) - a
        d = α * α' / q0^2 - F^2 / (4ω0^2 * (Δa^2 + γ^2 / 4))
        @test iszero(d)
        @test !iszero(d + F^2 / (4ω0^2 * (Δa^2 + γ^2)))
    end

    @testset "operator identity checks infer concrete types" begin
        @variables g::Real
        one_term = one(a)
        @test @inferred isone(one_term)
        @test isone(1.0 * one_term)
        @test !(@inferred isone(2 * one_term))
        @test !isone(g * one_term)
        @test !isone(a + 0)
    end
end
