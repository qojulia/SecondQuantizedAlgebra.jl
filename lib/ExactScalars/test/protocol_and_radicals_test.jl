using ExactScalars
using ExactScalars: ExactScalar, ScalarAccumulator, SubstitutionRules, ExactComplex, ParamRelation,
    accumulate!, build, compile_rules, depends_on, expim_pi, has_float, imag, isexact,
    is_negative_real, is_polynomial, monomial_content, monomial_magnitude, monomials,
    real, reduce_relations, evaluate, to_cnum, to_num, to_symbolic, try_int,
    try_rational_sqrt, unit_scalar_content
using LinearAlgebra: I
import MutableArithmetics as MA
using SymbolicUtils: substitute
using Symbolics: Symbolics, Num, @variables, build_function, expand, get_variables
using Test

@testset "Scalar protocol, accumulator, exact angles & radical algebra" begin
    @testset "Non-Number scalar protocol & UniformScaling" begin
        @variables x::Real y::Real

        @test promote_type(ExactScalar, Int) === ExactScalar
        @test promote_type(ExactScalar, Float64) === ExactScalar
        @test promote_type(ExactScalar, Rational{Int}) === ExactScalar
        @test promote_type(ExactScalar, Complex{Int}) === ExactScalar
        @test promote_type(ExactScalar, ExactComplex) === ExactScalar
        @test promote_type(ExactScalar, Num) === ExactScalar
        @test promote_type(Num, ExactScalar) === ExactScalar
        @test promote_type(ExactScalar, Complex{Num}) === ExactScalar
        @test promote_type(Complex{Num}, ExactScalar) === ExactScalar

        v = [ExactScalar(x), 1, 1 // 2, ExactComplex(2, 1)]
        @test v isa Vector{ExactScalar}
        @test isequal(v[4], ExactScalar(2 + im))
        @test ExactScalar(x) + ExactComplex(1, 2) == ExactScalar(x + 1 + 2im)
        @test ExactComplex(1, 2) * ExactScalar(x) == ExactScalar((1 + 2im) * x)
        @test ExactScalar(2 + im) == ExactComplex(2, 1)

        @test eltype(ExactScalar) === ExactScalar
        @test eltype(ExactScalar(x)) === ExactScalar
        @test isreal(ExactScalar(x))
        @test isreal(ExactScalar(2))
        @test !isreal(ExactScalar(1 + im))
        @test !isreal(expim(x))
        @test isfinite(ExactScalar(x))
        @test isfinite(ExactScalar(1 // 3))
        @test !isfinite(ExactScalar(Inf))
        @test !isfinite(ExactScalar(NaN))

        # Matrix + UniformScaling works via promote_rule without subtyping Number
        A = ExactScalar[ExactScalar(x) ExactScalar(1); ExactScalar(0) ExactScalar(y)]
        @test isequal(A + I, ExactScalar[ExactScalar(x + 1) ExactScalar(1); ExactScalar(0) ExactScalar(y + 1)])
        @test isequal(A - 2I, ExactScalar[ExactScalar(x - 2) ExactScalar(1); ExactScalar(0) ExactScalar(y - 2)])

        # ExactScalar-closed real and imag
        z = ExactScalar(1 // 2 + 3im // 4)
        @test real(z) === ExactScalar(1 // 2)
        @test imag(z) === ExactScalar(3 // 4)
        p = ExactScalar(x) + im * ExactScalar(y)
        @test isequal(real(p), ExactScalar(x))
        @test isequal(imag(p), ExactScalar(y))
        @test isequal(real(expim(x)), to_cnum(cos(x)))
        @test isequal(imag(expim(x)), to_cnum(sin(x)))
    end

    @testset "Direct printing & Symbolics verb boundary" begin
        @variables x::Real y::Real

        @test string(ExactScalar(0)) == "0"
        @test string(ExactScalar(2)) == "2"
        @test string(ExactScalar(1 // 2)) == "1//2"
        @test string(ExactScalar(im)) == "im"
        @test string(ExactScalar(-im)) == "-im"
        @test string(ExactScalar(2im)) == "2im"
        @test string(ExactScalar(1 + 2im)) == "1 + 2im"
        @test string(ExactScalar(1 - im)) == "1 - im"
        @test !occursin("+ 0im", string(ExactScalar(x)))
        @test !occursin("+ 0im", repr(MIME"text/plain"(), ExactScalar(x + 2)))

        @test isequal(expand(to_cnum((x + 1) / (y + 1))), to_cnum((x + 1) / (y + 1)))
        @test Set(get_variables(ExactScalar(x)^2 + sqrt(ExactScalar(2)) * ExactScalar(y) + ExactScalar(π))) ==
            Set([Symbolics.unwrap(x), Symbolics.unwrap(y)])

        f = build_function(ExactScalar(x)^2 + 3 * ExactScalar(y), x, y; expression = Val{false})
        @test f(2.0, 5.0) == 19.0
    end

    @testset "Behavioral public APIs & SubstitutionRules" begin
        @variables x::Real y::Real θ::Real

        @test is_polynomial(ExactScalar(x)^2 + 1)
        @test !is_polynomial(to_cnum(1 / (x + 1)))
        @test isexact(ExactScalar(1 // 3) * ExactScalar(x))
        @test !isexact(ExactScalar(0.5) * ExactScalar(x))
        @test has_float(ExactScalar(0.5) * ExactScalar(x))
        @test !has_float(ExactScalar(1 // 2))

        @test try_int(ExactScalar(5)) == (true, 5)
        @test try_int(ExactScalar(5 // 2)) == (false, 0)
        @test try_int(ExactScalar(x)) == (false, 0)
        @test try_rational_sqrt(ExactScalar(9 // 4)) == (1, 3 // 2)
        @test try_rational_sqrt(ExactScalar(-4)) == (-1, 2 // 1)
        @test try_rational_sqrt(ExactScalar(2)) == (0, 0 // 1)

        @test depends_on(ExactScalar(x) + 1, x)
        @test !depends_on(ExactScalar(x) + 1, y)
        @test is_negative_real(ExactScalar(-3))
        @test !is_negative_real(ExactScalar(3))
        @test is_negative_real(-ExactScalar(x) - ExactScalar(y))

        @test length(monomials(ExactScalar(x) + 2 * ExactScalar(y))) == 2
        @test isempty(monomials(zero(ExactScalar)))
        @test isequal(monomial_content(ExactScalar(2) * ExactScalar(x)^2 * ExactScalar(y), [ExactScalar(2) * ExactScalar(x)^2 * ExactScalar(y), ExactScalar(3) * ExactScalar(x) * ExactScalar(y)^2]), ExactScalar(2) * ExactScalar(x) * ExactScalar(y))
        @test isequal(unit_scalar_content(ExactScalar(3) * expim(θ)), ExactScalar(3) * expim(θ))
        @test isequal(unit_scalar_content(ExactScalar(3) * ExactScalar(x)), ExactScalar(3))
        @test isequal(monomial_magnitude(ExactScalar(3 + 4im) * ExactScalar(x)), ExactScalar(5.0) * ExactScalar(x))

        cr = compile_rules(x => 3, y => 4)
        @test cr isa SubstitutionRules
        @test !isempty(cr)
        @test isequal(substitute(ExactScalar(x)^2 + ExactScalar(y), cr), ExactScalar(13))
        @test_throws ArgumentError substitute(expim(θ), compile_rules(θ => im))

        rel = ParamRelation(cos(θ), sin(θ), -1)
        @test isone(reduce_relations(to_cnum(cos(θ)^2 + sin(θ)^2), [rel]))
    end

    @testset "ScalarAccumulator, linear-time sum & MutableArithmetics" begin
        @variables x::Real y::Real

        # 500-term polynomial sum via ScalarAccumulator, Base.sum, and MA.operate(sum, ...)
        terms = ExactScalar[ExactScalar(k) * ExactScalar(x)^mod(k, 17) + ExactScalar(y) for k in 1:500]
        acc = ScalarAccumulator(64)
        for c in terms
            accumulate!(acc, c)
        end
        s_acc = build(acc)
        s_sum = sum(terms)
        s_ma = MA.operate(sum, terms)
        @test isequal(s_acc, s_sum)
        @test isequal(s_sum, s_ma)
        @test isequal(
            substitute(s_sum, compile_rules(x => 1, y => 2)),
            ExactScalar(sum(1:500) + 1000),
        )

        # Tier overflow promotion inside ScalarAccumulator
        big_acc = ScalarAccumulator()
        accumulate!(big_acc, ExactScalar(2)^60 * ExactScalar(x))
        accumulate!(big_acc, ExactScalar(2)^60 * ExactScalar(x))
        accumulate!(big_acc, ExactScalar(2)^60 * ExactScalar(x))
        accumulate!(big_acc, ExactScalar(2)^60 * ExactScalar(x))
        @test isequal(build(big_acc), ExactScalar(big(2)^62) * ExactScalar(x))
    end

    @testset "Exact π atom, 24th-root folding & trig parity" begin
        @variables ω::Real t::Real θ::Real

        # Exact π atom
        @test isequal(ExactScalar(π) + ExactScalar(π), ExactScalar(2) * ExactScalar(π))
        @test evaluate(Float64, ExactScalar(π)) === Float64(π)
        @test evaluate(BigFloat, ExactScalar(π)) == BigFloat(π)

        # All 24th roots of unity fold into ℚ(i)[√2, √3]
        for k in -24:24
            r = k // 12
            val = expim_pi(r)
            @test is_polynomial(val)
            @test isexact(val)
            @test isone(val * conj(val))
            @test evaluate(ComplexF64, val) ≈ cis(Float64(r) * π) atol = 1.0e-14
        end
        @test isequal(expim_pi(1 // 2), ExactScalar(im))
        @test isequal(expim_pi(1), ExactScalar(-1))
        @test isequal(expim_pi(1 // 4), (ExactScalar(1) + ExactScalar(im)) * sqrt(ExactScalar(2)) / 2)
        @test isequal(expim_pi(1 // 3), ExactScalar(1 // 2) + ExactScalar(im) * sqrt(ExactScalar(3)) / 2)

        # Symbolic phase + rational π offset splits and folds automatically
        @test isequal(expim(ω * t + Num(π) / 2), ExactScalar(im) * expim(ω * t))
        @test isequal(expim(ω * t + π), -expim(ω * t))
        @test isequal(expim(ω * t + Num(π) / 4), expim_pi(1 // 4) * expim(ω * t))
        @test isequal(expim(ExactScalar(ω) * ExactScalar(t) + ExactScalar(π) / 2) * expim(-ω * t), ExactScalar(im))

        # Trig parity normalization
        @test isequal(to_cnum(cos(-θ)), to_cnum(cos(θ)))
        @test isequal(to_cnum(sin(-θ)), -to_cnum(sin(θ)))
        @test isequal(to_cnum(cosh(-θ)), to_cnum(cosh(θ)))
        @test isequal(to_cnum(sinh(-θ)), -to_cnum(sinh(θ)))
        @test iszero(to_cnum(cos(ω * t) - cos(-ω * t)))
        @test iszero(to_cnum(sin(ω * t) + sin(-ω * t)))
    end

    @testset "Gaussian/quadratic radical denesting & bounded rationalization" begin
        # Gaussian square-root denesting
        s_im = sqrt(ExactScalar(im))
        @test is_polynomial(s_im) && isexact(s_im)
        @test isequal(s_im^2, ExactScalar(im))
        @test isequal(s_im, (ExactScalar(1) + ExactScalar(im)) / sqrt(ExactScalar(2)))
        @test isequal(sqrt(ExactScalar(-im))^2, ExactScalar(-im))
        @test isequal(sqrt(ExactScalar(3 + 4im)), ExactScalar(2 + im))
        @test isequal(sqrt(ExactScalar(3 - 4im)), ExactScalar(2 - im))

        # Quadratic real square-root denesting
        q1 = sqrt(ExactScalar(3) + 2 * sqrt(ExactScalar(2)))
        @test isequal(q1, ExactScalar(1) + sqrt(ExactScalar(2)))
        q2 = sqrt(ExactScalar(5) - 2 * sqrt(ExactScalar(6)))
        @test isequal(q2, sqrt(ExactScalar(3)) - sqrt(ExactScalar(2)))

        # Bounded norm-based radical denominator rationalization (k <= 4 primes)
        @test isequal(inv(ExactScalar(1) + sqrt(ExactScalar(2))), sqrt(ExactScalar(2)) - ExactScalar(1))
        @test isequal(
            inv(sqrt(ExactScalar(2)) + sqrt(ExactScalar(3))),
            sqrt(ExactScalar(3)) - sqrt(ExactScalar(2)),
        )
        d3 = ExactScalar(1) + sqrt(ExactScalar(2)) + sqrt(ExactScalar(3))
        inv_d3 = inv(d3)
        @test is_polynomial(inv_d3) && isexact(inv_d3)
        @test isone(d3 * inv_d3)
        d4 = ExactScalar(1) + sqrt(ExactScalar(2)) + sqrt(ExactScalar(3)) + sqrt(ExactScalar(5))
        inv_d4 = inv(d4)
        @test is_polynomial(inv_d4) && isexact(inv_d4)
        @test isone(d4 * inv_d4)
    end

    @testset "Closed real/imag/abs/abs2, cis/cispi, and numerator/denominator" begin
        @variables g::Real Δ::Real ω::Real θ::Real

        # Closed Base.real, Base.imag, Base.abs, Base.abs2
        z = ExactScalar(1 // 2 + 3im)
        @test @inferred(real(z)) isa ExactScalar
        @test @inferred(imag(z)) isa ExactScalar
        @test isequal(real(z), ExactScalar(1 // 2))
        @test isequal(imag(z), ExactScalar(3))
        @test isequal(abs2(z), ExactScalar(37 // 4))
        @test isequal(abs(ExactScalar(3 + 4im)), ExactScalar(5))
        @test isequal(abs(ExactScalar(1 + im)), sqrt(ExactScalar(2)))
        @test real(expim(θ)) isa ExactScalar
        @test imag(expim(θ)) isa ExactScalar
        @test abs(expim(θ)) isa ExactScalar && isone(abs(expim(θ)))
        @test abs2(expim(θ)) isa ExactScalar && isone(abs2(expim(θ)))

        # Base.cis and Base.cispi on ExactScalar
        @test isequal(cis(ExactScalar(θ)), expim(θ))
        @test isequal(cispi(ExactScalar(1 // 2)), ExactScalar(im))
        @test isequal(cispi(ExactScalar(1 // 4)), (ExactScalar(1) + ExactScalar(im)) / sqrt(ExactScalar(2)))
        @test isequal(cispi(ExactScalar(1)), ExactScalar(-1))
        @test isequal(cispi(ExactScalar(θ)), expim(π * θ))
        @test_throws ArgumentError cispi(ExactScalar(im))

        # Base.numerator and Base.denominator across all tiers
        for (expr, expected_num, expected_den) in (
                (ExactScalar(0), ExactScalar(0), ExactScalar(1)),
                (ExactScalar(5), ExactScalar(5), ExactScalar(1)),
                (ExactScalar(3 // 4), ExactScalar(3), ExactScalar(4)),
                (ExactScalar(1 // 2 + (3 // 4) * im), ExactScalar(2 + 3im), ExactScalar(4)),
                (ExactScalar(g) / ExactScalar(Δ), ExactScalar(g), ExactScalar(Δ)),
                (ExactScalar(g) / 2 + ExactScalar(Δ) / 3, ExactScalar(3g + 2Δ), ExactScalar(6)),
                (ExactScalar(g + 1) / (2 * ExactScalar(Δ + ω)), ExactScalar(g + 1), ExactScalar(2Δ + 2ω)),
                (expim(θ), expim(θ), ExactScalar(1)),
                (ExactScalar(0.5), ExactScalar(0.5), ExactScalar(1)),
            )
            @test isequal(numerator(expr), expected_num)
            @test isequal(denominator(expr), expected_den)
            @test isequal(numerator(expr) / denominator(expr), expr)
        end
    end
end
