using ExactCoefficients
using ExactCoefficients: BigExactComplex, CNum, Coeff, ExactComplex, GaussianRational,
    ParamRelation, PhaseTerm, exponential_form, phase_terms, reduce_all, to_cnum, to_num,
    trigonometric_form
using LaTeXStrings: LaTeXString
using Latexify: latexify
using LinearAlgebra: det, dot, hermitian, lmul!, norm, rmul!, symmetric
using SymbolicUtils: SymbolicUtils, simplify, substitute
using Symbolics: Differential, Num, @variables, derivative
using Test

@testset "ExactCoefficients" begin
    @testset "GaussianRational" begin
        z = ExactComplex(2 // 4, -6 // 4)
        @test real(z) == 1 // 2
        @test imag(z) == -3 // 2
        @test conj(z) == ExactComplex(1 // 2, 3 // 2)
        @test z * inv(z) == one(ExactComplex)
        @test z^0 == one(ExactComplex)
        @test z^2 == z * z
        @test z^(-1) == inv(z)
        @test abs2(z) == 5 // 2
        @test ComplexF64(z) == 0.5 - 1.5im
        @test iszero(zero(ExactComplex))
        @test isone(one(ExactComplex))
        @test_throws DivideError inv(zero(ExactComplex))

        big_n = typemax(Int)
        @test_throws OverflowError ExactComplex(big_n, 0) * ExactComplex(big_n, 0)
        zb = BigExactComplex(big_n, 0)
        @test real(zb * zb) == BigInt(big_n)^2 // 1
    end

    @testset "Coeff arithmetic and tier promotion" begin
        a = Coeff(1 // 2 + 3im // 4)
        b = Coeff(2 // 3 - im // 4)
        @test a === to_cnum(a)
        @test isequal(a + b, Coeff(7 // 6 + im // 2))
        @test isequal(a - a, zero(Coeff))
        @test isequal(a / a, one(Coeff))
        @test isequal(a * inv(a), one(Coeff))
        @test isequal(conj(a), Coeff(1 // 2 - 3im // 4))
        @test isequal(a^3, a * a * a)
        @test isequal(a^(-2), inv(a) * inv(a))
        @test isequal(real(a), Num(1 // 2))
        @test isequal(imag(a), Num(3 // 4))
        @test isequal(abs2(Coeff(3 + 4im)), Num(25))
        @test isequal(to_num(Coeff(2 + 3im)), Complex(Num(2), Num(3)))

        # Automatic overflow promotion to BigExactComplex and demotion back to Int tier
        big_c = Coeff(typemax(Int))
        sq = big_c * big_c
        @test !iszero(sq)
        @test isequal(sq / big_c, big_c)
        @test ExactCoefficients.is_native(sq / big_c)
    end

    @testset "Radicals and large prime factorization" begin
        r2 = to_cnum(sqrt(Num(2)))
        r3 = to_cnum(sqrt(Num(3)))
        r6 = to_cnum(sqrt(Num(6)))
        r24 = to_cnum(sqrt(Num(24)))
        @test isequal(r2 * r2, Coeff(2))
        @test isequal(r2 * r3, r6)
        @test isequal(r24 / 2, r6)
        @test isequal(to_cnum(cbrt(Num(8))), Coeff(2))
        @test isequal(to_cnum(cbrt(Num(-8))), Coeff(-2))

        # Large prime and semiprime above RADICAL_TRIAL_BOUND^2
        p1 = 100003
        p2 = 100019
        @test isequal(to_cnum(sqrt(Num(p1))) * to_cnum(sqrt(Num(p2))), to_cnum(sqrt(Num(p1 * p2))))
    end

    @testset "LinearAlgebra" begin
        @variables g Δ
        cg, cΔ = to_cnum(g), to_cnum(Δ)
        M = Coeff[cg Coeff(1); cΔ Coeff(2)]
        @test isequal(det(M), 2 * cg - cΔ)
        @test isequal(dot(Coeff(1 + im), Coeff(1 - im)), Coeff(-2im))
        @test isequal(norm(Coeff(3 + 4im)), Num(5))
        @test isequal(norm(Coeff(0), 0), Num(0))
        @test isequal(norm(Coeff(2), 0), Num(1))
        @test isequal(symmetric(cg), cg)
        @test isequal(hermitian(Coeff(2 + 3im)), Coeff(2))
        v = Coeff[Coeff(1), cg]
        lmul!(Coeff(2), v)
        @test isequal(v, Coeff[Coeff(2), 2 * cg])
        rmul!(v, Coeff(1 // 2))
        @test isequal(v, Coeff[Coeff(1), cg])
    end

    @testset "Unit phases and Fourier forms" begin
        @variables ω t θ g
        @variables z::Complex
        p1 = expim(ω * t)
        p2 = expim(θ)
        @test isequal(p1 * p2, expim(ω * t + θ))
        @test isone(p1 * conj(p1))
        @test isone(p1 * expim(-ω * t))
        @test isequal(p1^2, expim(2 * ω * t))
        @test isequal(p1^(-1), expim(-ω * t))
        @test isequal(real(p1), cos(ω * t))
        @test isequal(imag(p1), sin(ω * t))
        @test isequal(abs(p1), Num(1))
        @test isequal(abs2(p1), Num(1))
        @test expim(0.5) ≈ cis(0.5)
        @test_throws ArgumentError expim(z)
        @test_throws ArgumentError expim(1 + im)
        @test_throws ArgumentError to_cnum(ExactCoefficients.raw_tail(p1)^(1 // 2))

        e = exponential_form(g * cos(ω * t))
        @test isequal(e, (g / 2) * (expim(ω * t) + expim(-ω * t)))
        @test isequal(trigonometric_form(e), to_cnum(g * cos(ω * t)))

        terms = phase_terms(e)
        @test length(terms) == 2
        @test all(x -> x isa PhaseTerm, terms)
        reconstructed = sum(term.amplitude * expim(term.phase) for term in terms)
        @test isequal(reconstructed, e)

        @test occursin("exp(im*", sprint(show, p1))
        @test occursin("exp(-im*", sprint(show, expim(-ω * t)))
    end

    @testset "Rational zero cancellation and reduction" begin
        @variables x y θ
        @test iszero(to_cnum(1 / (x + y)) - to_cnum(1 / (y + x)))
        @test iszero(to_cnum(x / (x + y)) + to_cnum(y / (x + y)) - Coeff(1))

        trig = to_cnum(cos(θ)^2 + sin(θ)^2)
        @test isequal(simplify(trig), one(Coeff))

        rel = ParamRelation(cos(θ), sin(θ), -1)
        @test isequal(reduce_all(trig, [rel], true, ParamRelation[]), one(Coeff))
    end

    @testset "Substitution and differentiation" begin
        @variables ω t θ g
        @variables z::Complex
        c = g * expim(ω * t) + 2 * cos(θ)
        @test isequal(substitute(c, Dict(ω => 0, θ => 0)), to_cnum(g + 2))
        @test_throws ArgumentError substitute(expim(ω * t), Dict(ω => z))
        @test_throws ArgumentError substitute(expim(ω * t), Dict(ω => 1 + im))

        dc = derivative(expim(ω * t), t)
        @test isequal(dc, im * ω * expim(ω * t))
        @test iszero(derivative(Coeff(3), t))
        @test isequal(to_cnum(Differential(t)(Coeff(3))), Differential(t)(Complex(Num(3), Num(0))))
    end

    @testset "Latexify extension" begin
        @variables ω t g
        tex_num = latexify(Coeff(1 // 2 + 2im))
        @test tex_num isa LaTeXString
        tex_phase = latexify(expim(ω * t))
        @test tex_phase isa LaTeXString
        @test occursin("e^{i", String(tex_phase))
        tex_neg = latexify(expim(-ω * t))
        @test occursin("e^{-i", String(tex_neg))

        @test occursin("\$", repr(MIME("text/latex"), Coeff(g)))
        @test occursin("\$", repr(MIME("text/markdown"), Coeff(g)))
        @test occursin("\$\$", repr(MIME("text/latex"), Coeff[Coeff(1), Coeff(g)]))
    end
end
