using ExactCoefficients:
    ExactCoefficients,
    AlgebraicRelation,
    BigExactComplex,
    Coeff,
    ExactComplex,
    GaussianRational,
    compile_eval,
    compile_rules,
    eval_scratch,
    evaluate,
    evaluate!,
    evaluate_scalar,
    exact_lu,
    exact_solve,
    expim,
    exponential_form,
    frequency_terms,
    harmonics,
    hermitian_ldlt,
    is_ratfunc,
    monomials,
    mul_truncated,
    order_bounds,
    partial_fractions,
    reduce_relations,
    rref,
    series,
    to_cnum,
    to_num,
    truncate_order
using LinearAlgebra: SingularException, rank
using SymbolicUtils: simplify, substitute
using Symbolics: @variables, Num
using Test: @test, @test_throws, @testset

@testset "Audit regressions" begin
    @variables x y a b g Δ ω ω1 θ ϕ r t
    @variables z::Complex w::Number
    π_sym = Num(π)

    @testset "Phase multiplication with pi/4 and pi/12 offsets" begin
        for (expr, vals) in (
                (expim(θ + π_sym / 4) * expim(ϕ + π_sym / 4), Dict(θ => 0.3, ϕ => 0.7)),
                (expim(θ + π_sym / 4) * expim(ϕ - π_sym / 4), Dict(θ => 0.3, ϕ => 0.7)),
                (expim(-θ + π_sym / 4) * expim(ϕ + π_sym / 4), Dict(θ => 0.3, ϕ => 0.7)),
                (expim(θ + π_sym / 4) * expim(-θ), Dict(θ => 0.3)),
                (expim(θ + π_sym / 12) * expim(ϕ + π_sym / 12), Dict(θ => 0.3, ϕ => 0.7)),
                (expim(θ + π_sym / 4) * expim(ϕ + π_sym / 12), Dict(θ => 0.3, ϕ => 0.7)),
            )
            @test evaluate(ComplexF64, expr, vals) ≈
                evaluate(ComplexF64, to_cnum(to_num(expr)), vals)
        end
        p1 = expim(θ + π_sym / 4) * expim(ϕ + π_sym / 4)
        @test isequal(p1, im * expim(θ + ϕ))
        p2 = expim(θ + π_sym / 4) * expim(-θ)
        @test isequal(p2, expim(to_cnum(π) / 4))
        p3 = expim(θ + π_sym / 4) * expim(-ϕ - π_sym / 4)
        @test isequal(p3, expim(θ - ϕ))
    end

    @testset "Core algebra soundness and overflow" begin
        big_n = BigInt(10)^30
        c_sum = to_cnum(big_n + x)
        @test isequal(c_sum - to_cnum(x), to_cnum(big_n))
        c_prod = to_cnum(big_n * x)
        @test isequal(c_prod / to_cnum(x), to_cnum(big_n))

        c_edge = to_cnum(x / typemin(Int))
        @test isequal(c_edge * to_cnum(typemin(Int)), to_cnum(x))

        @test isequal(to_cnum(ℯ), to_cnum(Num(ℯ)))
        @test hash(to_cnum(ℯ)) == hash(to_cnum(Num(ℯ)))

        # Fractional power of real variable does not drop conj under im * sqrt(x).
        c_sqrt = im * to_cnum(sqrt(x))
        @test !isequal(conj(c_sqrt), -im * to_cnum(sqrt(x)))

        # Rational power on exact native base stays exact.
        c_rad = to_cnum(Num(2)^(1 // 2))
        @test isequal(c_rad * c_rad, to_cnum(2))

        # Float underflow in raw sum_is_zero does not falsely collapse to zero.
        tiny_sum = to_cnum(1.0e-300 * cos(x)) + to_cnum(1.0e-300 * sin(x))
        @test !iszero(tiny_sum)

        # Complex{Num} substitution value.
        sub_c = substitute(to_cnum(z), Dict(z => Complex(a, b)))
        @test isequal(sub_c, to_cnum(a) + im * to_cnum(b))

        # monomials returns fresh vectors, not shared EMPTY_SYMS.
        ms = monomials(to_cnum(2))
        push!(ms[1][2], ExactCoefficients.PI_ATOM)
        @test isempty(monomials(to_cnum(2))[1][2])
    end

    @testset "RatFunc soundness, hashing, ordering, and partial fractions" begin
        rf = to_cnum(1) / to_cnum(x + 1)
        @test is_ratfunc(rf)
        @test_throws DivideError rf / to_cnum(0)
        @test_throws DivideError rf / 0

        # RawSymbolicCoeff / RatFunc with 1-term numerator.
        q1 = to_cnum(cos(x)) / (to_cnum(1) / to_cnum(x + 1))
        @test isequal(q1, to_cnum(cos(x)) * to_cnum(x + 1))
        q2 = to_cnum(cos(x)) / (to_cnum(2) / to_cnum(x + 1))
        @test isequal(q2, to_cnum(cos(x)) * to_cnum(x + 1) / 2)

        # Multiplicity overflow guard.
        @test_throws OverflowError (rf^(2^32))^(2^32)

        # Float / exact RatFunc equality and hash contract.
        rf_f = to_cnum(1.0) / to_cnum(x + 1)
        @test isequal(rf, rf_f)
        @test hash(rf) == hash(rf_f)
        @test !isless(rf, rf_f)
        @test !isless(rf_f, rf)

        # Parametric partial fractions preserve RatFunc form.
        pf_expr = (to_cnum(1) / to_cnum(a * x + 1)) * (to_cnum(1) / to_cnum(b * x + 1))
        parts = partial_fractions(pf_expr, x)
        @test length(parts) == 2
        @test all(is_ratfunc, parts)
        @test isequal(sum(parts), pf_expr)
    end

    @testset "Perturbation mul_truncated float and overflow" begin
        p_float = mul_truncated(to_cnum(1.5 + 2.5 * x), to_cnum(0.5 + 3.0 * x), x => 1, 1)
        @test isequal(p_float, to_cnum(0.75 + 5.75 * x))

        big_p = to_cnum(10^12 * x + 1)
        p_big = mul_truncated(big_p, big_p, x => 1, 2)
        @test isequal(p_big, to_cnum(BigInt(10)^24 * x^2 + 2 * 10^12 * x + 1))
    end

    @testset "Evaluator edge cases" begin
        # BigExactComplex constants evaluated in BigFloat.
        big_c = to_cnum(BigInt(10)^30 + 1)
        prog_big = compile_eval(big_c + to_cnum(x), [x])
        val_big = evaluate_scalar(BigFloat, prog_big, (BigFloat(2),))
        @test val_big == BigFloat(BigInt(10)^30 + 3)

        # OP_EXPIM on complex numeric inputs.
        prog_expim = compile_eval(expim(x), [x])
        @test evaluate_scalar(ComplexF64, prog_expim, (1.0 + 0.5im,)) ≈ cis(1.0) * exp(-0.5)

        # Integer literal -1 in cos(x - 1) does not emit OP_RADICAL.
        prog_cos = compile_eval(to_cnum(cos(x - 1)), [x])
        @test evaluate_scalar(Float64, prog_cos, (1.5,)) ≈ cos(0.5)

        # Real output type with complex intermediates.
        prog_abs = compile_eval(to_cnum(abs(x + im)), [x])
        @test evaluate_scalar(Float64, prog_abs, (3.0,)) ≈ sqrt(10.0)
        prog_abs2 = compile_eval(to_cnum(abs2(to_num(to_cnum(x) + im))), [x])
        @test evaluate_scalar(Float64, prog_abs2, (3.0,)) ≈ 10.0
        prog_re = compile_eval(to_cnum(real(x + im)), [x])
        @test evaluate_scalar(Float64, prog_re, (3.0,)) ≈ 3.0
        prog_cos_expim = compile_eval(expim(x) + expim(-x), [x])
        @test evaluate_scalar(Float64, prog_cos_expim, (0.7,)) ≈ 2 * cos(0.7)
        prog_complex_out = compile_eval(to_cnum(x) + im, [x])
        @test_throws InexactError evaluate_scalar(Float64, prog_complex_out, (3.0,))

        # Mixed numeric input types.
        prog_2 = compile_eval(to_cnum(x + 2 * y), [x, y])
        @test prog_2(1, 2.0) == [5.0]
        @test prog_2(1, 2) == [5.0]

        # Real negative cbrt in ComplexF64.
        prog_cbrt = compile_eval(to_cnum(cbrt(x)), [x])
        @test evaluate_scalar(ComplexF64, prog_cbrt, (-8.0 + 0.0im,)) ≈ -2.0 + 0.0im
    end

    @testset "Series expansion soundness" begin
        @test isequal(series(to_cnum(1) / to_cnum(1 - cos(x)), x, 2), to_cnum(2 * x^(-2) + 1 // 6 + x^2 / 120))
        @test isequal(series(to_cnum(log(1 + x) / x), x, 2), to_cnum(1 - x / 2 + x^2 / 3))
        @test isequal(series(to_cnum(1 / sin(x)), x, 1), to_cnum(x^(-1) + x / 6))
        @test isequal(
            series((to_cnum(x)^(-1) + 1 + to_cnum(x))^3, x, 0),
            to_cnum(x^(-3) + 3 * x^(-2) + 6 * x^(-1) + 7),
        )
        @test isequal(series((to_cnum(x)^(-2) + to_cnum(x))^2, x, -3), to_cnum(x^(-4)))
        @test isequal(series(to_cnum(x / sin(x)), x, 2), to_cnum(1 + x^2 / 6))

        s_sqrt = series(to_cnum(sqrt(a + b + x)), x, 1)
        @test evaluate(Float64, s_sqrt, Dict(a => 3.0, b => 1.0, x => 0.01)) ≈
            2.0 + 0.01 / 4.0

        s_log = series(to_cnum(log(a + x)), x, 1)
        @test isequal(s_log, to_cnum(log(a)) + to_cnum(x) / to_cnum(a))

        @test_throws ArgumentError series(to_cnum(exp(1 / x)), x, -1)
        @test_throws ArgumentError series(to_cnum(log(x)), x, -1)
    end

    @testset "Linear algebra float pivoting and trig singularity" begin
        R, pivs, _ = rref(Coeff[to_cnum(49.0) to_cnum(1.0)])
        @test pivs == [1]
        @test isone(R[1, 1])

        A_fl = Coeff[to_cnum(1.0e-12) to_cnum(1.0); to_cnum(1.0) to_cnum(1.0)]
        b_fl = Coeff[to_cnum(1.0), to_cnum(2.0)]
        x_fl = exact_solve(A_fl, b_fl)
        @test evaluate(Float64, x_fl[1]) ≈ 1.0 atol = 1.0e-10
        @test evaluate(Float64, x_fl[2]) ≈ 1.0 atol = 1.0e-10

        A_trig = Coeff[
            to_cnum(cos(θ)^2 + sin(θ)^2) to_cnum(1)
            to_cnum(1) to_cnum(1)
        ]
        @test rank(A_trig) == 1
        @test_throws SingularException exact_solve(A_trig, Coeff[to_cnum(1), to_cnum(1)])

        H = Coeff[
            to_cnum(a) to_cnum(b) + im * to_cnum(g)
            to_cnum(b) - im * to_cnum(g) to_cnum(Δ)
        ]
        F = hermitian_ldlt(H)
        @test isequal(F.D[2, 2], conj(F.D[2, 2]))
    end

    @testset "Harmonics, reduction, and hyperbolic forms" begin
        f1 = to_cnum(ω1) / to_cnum(1 + g)
        c_mt = expim((2 * f1 + to_cnum(Δ)) * to_cnum(t))
        hs_mt = harmonics(c_mt, (f1, Δ), t)
        @test isequal(hs_mt, Dict((2, 1) => to_cnum(1)))

        fts = frequency_terms(expim(ω * t + sqrt(a)), t)
        @test length(fts) == 1
        @test isequal(fts[1].frequency, to_cnum(ω))

        @test_throws ArgumentError harmonics(expim(ω * t), ω + im, t)

        # simplify on cos(w) for non-real w::Number does not crash.
        c_cz = simplify(to_cnum(cos(w)) + 1)
        @test !iszero(c_cz)

        # Hyperbolic exponential_form normalizes exp(2r) and keeps exp(1) exact.
        @test iszero(exponential_form(cosh(2 * r) + sinh(2 * r) - exp(2 * r); hyperbolic = true))
        c_h1 = exponential_form(cosh(r + 1); hyperbolic = true)
        @test !ExactCoefficients.has_float(c_h1)

        # AlgebraicRelation rejects phase atoms.
        @test_throws ArgumentError AlgebraicRelation(expim(θ) - 1)

        # Ergonomic GaussianRational and Coeff constructors + compile_rules(; conjugates).
        @test GaussianRational(1, 2) == GaussianRational{Int}(1, 2)
        @test GaussianRational(1 // 2, 3) == GaussianRational{Int}(1 // 2, 3 // 1)
        @test GaussianRational(big(10)^30, 1) isa GaussianRational{BigInt}
        @test isequal(Coeff(GaussianRational(1, 2)), Coeff(1 + 2im))
        @test isequal(Coeff(x + 1), Coeff(x) + 1)
        cr = compile_rules(w => 1 + im; conjugates = true)
        @test isequal(substitute(Coeff(w) + conj(Coeff(w)), cr), Coeff(2))
    end
end
