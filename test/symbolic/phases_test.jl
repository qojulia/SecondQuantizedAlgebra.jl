using SecondQuantizedAlgebra
using SecondQuantizedAlgebra: Coeff, expim, exponential_form, to_cnum, trigonometric_form
using Symbolics: Symbolics, Num, @variables
using SymbolicUtils: SymbolicUtils
using Test

@testset "Operator phases" begin
    h = FockSpace(:coefficients)
    a = Destroy(h, :a)

    @testset "phases inside operator expressions" begin
        @variables ω t g
        p = expim(ω * t)
        expression = g * p * a + conj(p) * a'
        @test iszero(simplify(expression - (g * expim(ω * t) * a + expim(-ω * t) * a')))
        @test iszero(
            simplify(
                exponential_form(cos(ω * t) * a) -
                    (expim(ω * t) + expim(-ω * t)) / 2 * a,
            ),
        )
        @test iszero(
            simplify(
                trigonometric_form(exponential_form(expression)) -
                    trigonometric_form(expression),
            ),
        )

        # A big-tier amplitude converts in both directions without leaving the exact tier.
        huge = big(3)^50
        phase = huge * expim(ω * t) * a
        @test isequal(exponential_form(trigonometric_form(phase)), phase)
        oscillation = (huge * cos(ω * t)) * a
        @test isequal(
            exponential_form(oscillation),
            (huge // 2) * expim(ω * t) * a + (huge // 2) * expim(-ω * t) * a,
        )
        @test isequal(trigonometric_form(exponential_form(oscillation)), oscillation)
    end

    @testset "complex parameters and operator phases" begin
        @variables β::Number z::Number θ ω t
        p = expim(ω * t)
        b = to_cnum(β)

        @test β * p * a == p * β * a == a * β * p == b * p * a
        e = β * p * a + conj(β) * conj(p) * a'
        @test substitute(e, Dict(β => 1 + 2im)) ==
            (1 + 2im) * p * a + (1 - 2im) * conj(p) * a'
        @test substitute(e, Dict(β => 1 + 2im, ω => 2, t => 0)) ==
            (1 + 2im) * a + (1 - 2im) * a'

        @test isequal((z * expim(θ)) * a, expim(θ) * (z * a))
        U = Displace(a, z * expim(-ω * t), t)
        @test isequal(conjugate(a, U), a + z * expim(-ω * t))
    end

    @testset "operator coefficient boundaries and substitution" begin
        @variables ω t θ z::Number
        @test get_prefactor(expim(ω * t) * a) isa Complex{Num}
        @test only(expim(ω * t) * a).second isa Coeff

        complex_coefficient = Complex(Num(z), Num(z)) * a
        zr, zi = Num(real(z)), Num(imag(z))
        @test isequal(get_prefactor(complex_coefficient), Complex(zr - zi, zr + zi))
        @test iszero(simplify(trigonometric_form(Complex(Num(z), Num(z))) * a - (z + im * z) * a))
        @test iszero(simplify((conj(cos(z))^2 + conj(sin(z))^2) * a - a))

        raw_phase = SymbolicUtils.term(
            expim,
            SymbolicUtils.unwrap(θ);
            type = Complex{Real},
            shape = UnitRange{Int}[],
        )
        raw_product = SymbolicUtils.term(
            *,
            raw_phase,
            SymbolicUtils.unwrap(1 + θ);
            type = Complex{Real},
            shape = UnitRange{Int}[],
        )
        @test_throws ArgumentError substitute(Num(raw_product) * a, Dict(θ => 1im))
    end
end
