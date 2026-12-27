using ExactCoefficients
using ExactCoefficients: Coeff, CoeffAccumulator, CompiledRules, ExactComplex, ParamRelation,
    accumulate!, build, compile_rules, depends_on, expim_pi, has_float, imag_part, is_exact,
    is_negative_real, is_polynomial, monomial_content, monomial_magnitude, monomials,
    real_part, reduce_relations, scalar_value, to_cnum, to_num, to_symbolic, try_int,
    try_rational_sqrt, unit_scalar_content
using LinearAlgebra: I
import MutableArithmetics as MA
using SymbolicUtils: substitute
using Symbolics: Symbolics, Num, @variables, build_function, expand, get_variables
using Test

@testset "Scalar protocol, accumulator, exact angles & radical algebra" begin
    @testset "Non-Number scalar protocol & UniformScaling" begin
        @variables x::Real y::Real

        @test promote_type(Coeff, Int) === Coeff
        @test promote_type(Coeff, Float64) === Coeff
        @test promote_type(Coeff, Rational{Int}) === Coeff
        @test promote_type(Coeff, Complex{Int}) === Coeff
        @test promote_type(Coeff, ExactComplex) === Coeff
        @test promote_type(Coeff, Num) === Coeff
        @test promote_type(Num, Coeff) === Coeff
        @test promote_type(Coeff, Complex{Num}) === Coeff
        @test promote_type(Complex{Num}, Coeff) === Coeff

        v = [Coeff(x), 1, 1 // 2, ExactComplex(2, 1)]
        @test v isa Vector{Coeff}
        @test isequal(v[4], Coeff(2 + im))
        @test Coeff(x) + ExactComplex(1, 2) == Coeff(x + 1 + 2im)
        @test ExactComplex(1, 2) * Coeff(x) == Coeff((1 + 2im) * x)
        @test Coeff(2 + im) == ExactComplex(2, 1)

        @test eltype(Coeff) === Coeff
        @test eltype(Coeff(x)) === Coeff
        @test isreal(Coeff(x))
        @test isreal(Coeff(2))
        @test !isreal(Coeff(1 + im))
        @test !isreal(expim(x))
        @test isfinite(Coeff(x))
        @test isfinite(Coeff(1 // 3))
        @test !isfinite(Coeff(Inf))
        @test !isfinite(Coeff(NaN))

        # Matrix + UniformScaling works via promote_rule without subtyping Number
        A = Coeff[Coeff(x) Coeff(1); Coeff(0) Coeff(y)]
        @test isequal(A + I, Coeff[Coeff(x + 1) Coeff(1); Coeff(0) Coeff(y + 1)])
        @test isequal(A - 2I, Coeff[Coeff(x - 2) Coeff(1); Coeff(0) Coeff(y - 2)])

        # Coeff-closed real_part and imag_part
        z = Coeff(1 // 2 + 3im // 4)
        @test real_part(z) === Coeff(1 // 2)
        @test imag_part(z) === Coeff(3 // 4)
        p = Coeff(x) + im * Coeff(y)
        @test isequal(real_part(p), Coeff(x))
        @test isequal(imag_part(p), Coeff(y))
        @test isequal(real_part(expim(x)), to_cnum(cos(x)))
        @test isequal(imag_part(expim(x)), to_cnum(sin(x)))
    end

    @testset "Direct printing & Symbolics verb boundary" begin
        @variables x::Real y::Real

        @test string(Coeff(0)) == "0"
        @test string(Coeff(2)) == "2"
        @test string(Coeff(1 // 2)) == "1//2"
        @test string(Coeff(im)) == "im"
        @test string(Coeff(-im)) == "-im"
        @test string(Coeff(2im)) == "2im"
        @test string(Coeff(1 + 2im)) == "1 + 2im"
        @test string(Coeff(1 - im)) == "1 - im"
        @test !occursin("+ 0im", string(Coeff(x)))
        @test !occursin("+ 0im", repr(MIME"text/plain"(), Coeff(x + 2)))

        @test isequal(expand(to_cnum((x + 1) / (y + 1))), to_cnum((x + 1) / (y + 1)))
        @test Set(get_variables(Coeff(x)^2 + sqrt(Coeff(2)) * Coeff(y) + Coeff(π))) ==
            Set([Symbolics.unwrap(x), Symbolics.unwrap(y)])

        f = build_function(Coeff(x)^2 + 3 * Coeff(y), x, y; expression = Val{false})
        @test f(2.0, 5.0) == 19.0
    end

    @testset "Behavioral public APIs & CompiledRules" begin
        @variables x::Real y::Real θ::Real

        @test is_polynomial(Coeff(x)^2 + 1)
        @test !is_polynomial(to_cnum(1 / (x + 1)))
        @test is_exact(Coeff(1 // 3) * Coeff(x))
        @test !is_exact(Coeff(0.5) * Coeff(x))
        @test has_float(Coeff(0.5) * Coeff(x))
        @test !has_float(Coeff(1 // 2))

        @test try_int(Coeff(5)) == (true, 5)
        @test try_int(Coeff(5 // 2)) == (false, 0)
        @test try_int(Coeff(x)) == (false, 0)
        @test try_rational_sqrt(Coeff(9 // 4)) == (1, 3 // 2)
        @test try_rational_sqrt(Coeff(-4)) == (-1, 2 // 1)
        @test try_rational_sqrt(Coeff(2)) == (0, 0 // 1)

        @test depends_on(Coeff(x) + 1, x)
        @test !depends_on(Coeff(x) + 1, y)
        @test is_negative_real(Coeff(-3))
        @test !is_negative_real(Coeff(3))
        @test is_negative_real(-Coeff(x) - Coeff(y))

        @test length(monomials(Coeff(x) + 2 * Coeff(y))) == 2
        @test isempty(monomials(zero(Coeff)))
        @test isequal(monomial_content(Coeff(2) * Coeff(x)^2 * Coeff(y), [Coeff(2) * Coeff(x)^2 * Coeff(y), Coeff(3) * Coeff(x) * Coeff(y)^2]), Coeff(2) * Coeff(x) * Coeff(y))
        @test isequal(unit_scalar_content(Coeff(3) * expim(θ)), Coeff(3) * expim(θ))
        @test isequal(unit_scalar_content(Coeff(3) * Coeff(x)), Coeff(3))
        @test isequal(monomial_magnitude(Coeff(3 + 4im) * Coeff(x)), Coeff(5.0) * Coeff(x))

        cr = compile_rules(x => 3, y => 4)
        @test cr isa CompiledRules
        @test !isempty(cr)
        @test isequal(substitute(Coeff(x)^2 + Coeff(y), cr), Coeff(13))
        @test_throws ArgumentError substitute(expim(θ), compile_rules(θ => im))

        rel = ParamRelation(cos(θ), sin(θ), -1)
        @test isone(reduce_relations(to_cnum(cos(θ)^2 + sin(θ)^2), [rel]))
    end

    @testset "CoeffAccumulator, linear-time sum & MutableArithmetics" begin
        @variables x::Real y::Real

        # 500-term polynomial sum via CoeffAccumulator, Base.sum, and MA.operate(sum, ...)
        terms = Coeff[Coeff(k) * Coeff(x)^mod(k, 17) + Coeff(y) for k in 1:500]
        acc = CoeffAccumulator(64)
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
            Coeff(sum(1:500) + 1000),
        )

        # Tier overflow promotion inside CoeffAccumulator
        big_acc = CoeffAccumulator()
        accumulate!(big_acc, Coeff(2)^60 * Coeff(x))
        accumulate!(big_acc, Coeff(2)^60 * Coeff(x))
        accumulate!(big_acc, Coeff(2)^60 * Coeff(x))
        accumulate!(big_acc, Coeff(2)^60 * Coeff(x))
        @test isequal(build(big_acc), Coeff(big(2)^62) * Coeff(x))
    end

    @testset "Exact π atom, 24th-root folding & trig parity" begin
        @variables ω::Real t::Real θ::Real

        # Exact π atom
        @test isequal(Coeff(π) + Coeff(π), Coeff(2) * Coeff(π))
        @test scalar_value(Float64, Coeff(π)) === Float64(π)
        @test scalar_value(BigFloat, Coeff(π)) == BigFloat(π)

        # All 24th roots of unity fold into ℚ(i)[√2, √3]
        for k in -24:24
            r = k // 12
            val = expim_pi(r)
            @test is_polynomial(val)
            @test is_exact(val)
            @test isone(val * conj(val))
            @test scalar_value(ComplexF64, val) ≈ cis(Float64(r) * π) atol = 1.0e-14
        end
        @test isequal(expim_pi(1 // 2), Coeff(im))
        @test isequal(expim_pi(1), Coeff(-1))
        @test isequal(expim_pi(1 // 4), (Coeff(1) + Coeff(im)) * sqrt(Coeff(2)) / 2)
        @test isequal(expim_pi(1 // 3), Coeff(1 // 2) + Coeff(im) * sqrt(Coeff(3)) / 2)

        # Symbolic phase + rational π offset splits and folds automatically
        @test isequal(expim(ω * t + Num(π) / 2), Coeff(im) * expim(ω * t))
        @test isequal(expim(ω * t + π), -expim(ω * t))
        @test isequal(expim(ω * t + Num(π) / 4), expim_pi(1 // 4) * expim(ω * t))
        @test isequal(expim(Coeff(ω) * Coeff(t) + Coeff(π) / 2) * expim(-ω * t), Coeff(im))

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
        s_im = sqrt(Coeff(im))
        @test is_polynomial(s_im) && is_exact(s_im)
        @test isequal(s_im^2, Coeff(im))
        @test isequal(s_im, (Coeff(1) + Coeff(im)) / sqrt(Coeff(2)))
        @test isequal(sqrt(Coeff(-im))^2, Coeff(-im))
        @test isequal(sqrt(Coeff(3 + 4im)), Coeff(2 + im))
        @test isequal(sqrt(Coeff(3 - 4im)), Coeff(2 - im))

        # Quadratic real square-root denesting
        q1 = sqrt(Coeff(3) + 2 * sqrt(Coeff(2)))
        @test isequal(q1, Coeff(1) + sqrt(Coeff(2)))
        q2 = sqrt(Coeff(5) - 2 * sqrt(Coeff(6)))
        @test isequal(q2, sqrt(Coeff(3)) - sqrt(Coeff(2)))

        # Bounded norm-based radical denominator rationalization (k <= 4 primes)
        @test isequal(inv(Coeff(1) + sqrt(Coeff(2))), sqrt(Coeff(2)) - Coeff(1))
        @test isequal(
            inv(sqrt(Coeff(2)) + sqrt(Coeff(3))),
            sqrt(Coeff(3)) - sqrt(Coeff(2)),
        )
        d3 = Coeff(1) + sqrt(Coeff(2)) + sqrt(Coeff(3))
        inv_d3 = inv(d3)
        @test is_polynomial(inv_d3) && is_exact(inv_d3)
        @test isone(d3 * inv_d3)
        d4 = Coeff(1) + sqrt(Coeff(2)) + sqrt(Coeff(3)) + sqrt(Coeff(5))
        inv_d4 = inv(d4)
        @test is_polynomial(inv_d4) && is_exact(inv_d4)
        @test isone(d4 * inv_d4)
    end
end
