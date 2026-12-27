using ExactCoefficients
using ExactCoefficients: ParamRelation, exponential_form, reduce_all, to_cnum,
    trigonometric_form
using SymbolicUtils: simplify, substitute
using Symbolics: @variables
using Test

@testset "Coefficient reduction" begin
    @variables θ φ r ω t g

    @testset "trigonometric and hyperbolic identities" begin
        @test iszero(simplify(to_cnum(cos(θ)^2 + sin(θ)^2 - 1)))
        @test iszero(simplify(to_cnum(cos(θ)^4 + 2cos(θ)^2 * sin(θ)^2 + sin(θ)^4 - 1)))
        @test iszero(simplify(to_cnum(cosh(r)^2 - sinh(r)^2 - 1)))
        @test iszero(simplify(to_cnum(cosh(r)^4 - 2cosh(r)^2 * sinh(r)^2 + sinh(r)^4 - 1)))
        @test iszero(
            simplify(
                to_cnum(cos(θ)^2 * cosh(r)^2 + sin(θ)^2 * cosh(r)^2 - sinh(r)^2 - 1),
            ),
        )
    end

    @testset "independent arguments and products" begin
        expression = to_cnum((cos(θ)^2 + sin(θ)^2) * (cos(φ)^2 + sin(φ)^2))
        @test iszero(simplify(expression - 1))
        @test iszero(simplify(to_cnum(g + cos(θ)^2 + sin(θ)^2 - g - 1)))
        @test !iszero(simplify(to_cnum(cos(θ)^2 + sin(φ)^2 - 1)))
    end

    @testset "cancellation gate" begin
        @test isequal(simplify(to_cnum(cos(θ)^3 * sin(θ))), to_cnum(cos(θ)^3 * sin(θ)))
        @test isequal(simplify(to_cnum(cos(θ)^4 + sin(θ)^4)), to_cnum(cos(θ)^4 + sin(θ)^4))
        @test !iszero(simplify(to_cnum(cos(θ)^4 + sin(θ)^4 - 1)))
        @test iszero(simplify(to_cnum(cos(θ)^4 + 2cos(θ)^2 * sin(θ)^2 + sin(θ)^4 - 1)))
    end

    @testset "composite arguments and custom ParamRelation" begin
        identity = cos(ω * t)^2 + sin(ω * t)^2
        @test iszero(simplify(to_cnum(identity - 1)))
        @test iszero(simplify(substitute(to_cnum(identity - 1), Dict(t => 2))))
        @test iszero(simplify(to_cnum(cos(θ) * sin(θ) - sin(2θ) / 2)))
        @test isequal(simplify(to_cnum(identity + cos(θ)^2)), to_cnum(1 + cos(θ)^2))
        @test isequal(simplify(to_cnum(g)), to_cnum(g))

        rel = ParamRelation(cos(θ), sin(θ), -1)
        @test isone(reduce_all(to_cnum(cos(θ)^2 + sin(θ)^2), [rel], true, ParamRelation[]))
    end

    @testset "coefficient views and idempotency" begin
        value = cos(ω * t) + sin(ω * t)
        exponential = exponential_form(value)
        @test isequal(trigonometric_form(exponential), value)
        @inferred simplify(to_cnum(value))
        @inferred exponential_form(value)
        @inferred trigonometric_form(exponential)

        expr = to_cnum((cos(θ)^2 + sin(θ)^2) * g)
        @test isequal(simplify(simplify(expr)), simplify(expr))
    end

    @testset "Tier 0 multi-angle post-NF gating & raw transient reduction" begin
        # 2-angle identity whose first step grows before the second step cancels
        two_angle = to_cnum(
            cos(θ)^2 * cos(φ)^2 + cos(θ)^2 * sin(φ)^2 + sin(θ)^2 - 1,
        )
        @test iszero(simplify(two_angle))

        # Raw quotient reduction returns canonical Coeff (not raw_coeff)
        raw_quot = simplify(to_cnum((cos(θ)^2 + sin(θ)^2) / (g + cos(θ)^2 + sin(θ)^2)))
        @test isequal(raw_quot, to_cnum(1 / (g + 1)))
    end
end
