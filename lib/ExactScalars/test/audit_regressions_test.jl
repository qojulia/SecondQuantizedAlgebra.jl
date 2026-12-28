using ExactScalars:
    ExactScalars,
    AlgebraicRelation,
    BigExactComplex,
    ExactScalar,
    ExactComplex,
    GaussianRational,
    ParamRelation,
    compile_eval,
    compile_rules,
    eval_scratch,
    evaluate,
    evaluate!,
    expim,
    exponential_form,
    frequency_terms,
    harmonics,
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
    truncate_order,
    variables
using LinearAlgebra: SingularException, ldlt, rank
using SymbolicUtils: simplify, substitute
using Symbolics: Symbolics, @variables, Num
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
        push!(ms[1][2], ExactScalars.PI_ATOM)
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
        val_big = evaluate(BigFloat, prog_big, (BigFloat(2),))
        @test val_big == BigFloat(BigInt(10)^30 + 3)

        # OP_EXPIM on complex numeric inputs.
        prog_expim = compile_eval(expim(x), [x])
        @test evaluate(ComplexF64, prog_expim, (1.0 + 0.5im,)) ≈ cis(1.0) * exp(-0.5)

        # Integer literal -1 in cos(x - 1) does not emit OP_RADICAL.
        prog_cos = compile_eval(to_cnum(cos(x - 1)), [x])
        @test evaluate(Float64, prog_cos, (1.5,)) ≈ cos(0.5)

        # Real output type with complex intermediates.
        prog_abs = compile_eval(to_cnum(abs(x + im)), [x])
        @test evaluate(Float64, prog_abs, (3.0,)) ≈ sqrt(10.0)
        prog_abs2 = compile_eval(to_cnum(abs2(to_num(to_cnum(x) + im))), [x])
        @test evaluate(Float64, prog_abs2, (3.0,)) ≈ 10.0
        prog_re = compile_eval(to_cnum(real(x + im)), [x])
        @test evaluate(Float64, prog_re, (3.0,)) ≈ 3.0
        prog_cos_expim = compile_eval(expim(x) + expim(-x), [x])
        @test evaluate(Float64, prog_cos_expim, (0.7,)) ≈ 2 * cos(0.7)
        prog_complex_out = compile_eval(to_cnum(x) + im, [x])
        @test_throws InexactError evaluate(Float64, prog_complex_out, (3.0,))

        # Mixed numeric input types.
        prog_2 = compile_eval(to_cnum(x + 2 * y), [x, y])
        @test prog_2(1, 2.0) == 5.0
        @test prog_2(1, 2) == 5.0

        # Real negative cbrt in ComplexF64.
        prog_cbrt = compile_eval(to_cnum(cbrt(x)), [x])
        @test evaluate(ComplexF64, prog_cbrt, (-8.0 + 0.0im,)) ≈ -2.0 + 0.0im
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
        R, pivs, _ = rref(ExactScalar[to_cnum(49.0) to_cnum(1.0)])
        @test pivs == [1]
        @test isone(R[1, 1])

        A_fl = ExactScalar[to_cnum(1.0e-12) to_cnum(1.0); to_cnum(1.0) to_cnum(1.0)]
        b_fl = ExactScalar[to_cnum(1.0), to_cnum(2.0)]
        x_fl = A_fl \ b_fl
        @test evaluate(Float64, x_fl[1]) ≈ 1.0 atol = 1.0e-10
        @test evaluate(Float64, x_fl[2]) ≈ 1.0 atol = 1.0e-10

        A_trig = ExactScalar[
            to_cnum(cos(θ)^2 + sin(θ)^2) to_cnum(1)
            to_cnum(1) to_cnum(1)
        ]
        @test rank(A_trig) == 1
        @test_throws SingularException A_trig \ ExactScalar[to_cnum(1), to_cnum(1)]

        H = ExactScalar[
            to_cnum(a) to_cnum(b) + im * to_cnum(g)
            to_cnum(b) - im * to_cnum(g) to_cnum(Δ)
        ]
        F = ldlt(H)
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
        @test !ExactScalars.has_float(c_h1)

        # AlgebraicRelation rejects phase atoms.
        @test_throws ArgumentError AlgebraicRelation(expim(θ) - 1)

        # Ergonomic GaussianRational and ExactScalar constructors + compile_rules(; conjugates).
        @test GaussianRational(1, 2) == GaussianRational{Int}(1, 2)
        @test GaussianRational(1 // 2, 3) == GaussianRational{Int}(1 // 2, 3 // 1)
        @test GaussianRational(big(10)^30, 1) isa GaussianRational{BigInt}
        @test isequal(ExactScalar(GaussianRational(1, 2)), ExactScalar(1 + 2im))
        @test isequal(ExactScalar(x + 1), ExactScalar(x) + 1)
        cr = compile_rules(w => 1 + im; conjugates = true)
        @test isequal(substitute(ExactScalar(w) + conj(ExactScalar(w)), cr), ExactScalar(2))
    end

    @testset "Iteration 2 audit regressions" begin
        # 1. uni_divmod terminates on Inf/NaN numerators.
        pf_inf = partial_fractions(ExactScalar(Inf) / (ExactScalar(ω - 1) * ExactScalar(ω + 1)), ω)
        @test !isempty(pf_inf)

        # 2. BigExactComplex discriminant splits in quadratic partial fractions.
        big_r = big(10)^20
        pf_big = partial_fractions(ExactScalar(1) / (ExactScalar(ω)^2 - ExactScalar(big_r^2)), ω)
        @test length(pf_big) == 2
        @test isequal(sum(pf_big), ExactScalar(1) / (ExactScalar(ω)^2 - ExactScalar(big_r^2)))

        # 3. ldlt preserves exact F.L * F.D * F.L' == A[F.p, F.p] for complex symbols & phases.
        H_2x2 = ExactScalar[
            ExactScalar(0) ExactScalar(1) ExactScalar(w)
            ExactScalar(1) ExactScalar(0) ExactScalar(1)
            conj(ExactScalar(w)) ExactScalar(1) ExactScalar(0)
        ]
        F_2x2 = ldlt(H_2x2)
        @test F_2x2.L * F_2x2.D * F_2x2.L' == H_2x2[F_2x2.p, F_2x2.p]

        H_1x1 = ExactScalar[
            ExactScalar(1) ExactScalar(w) ExactScalar(0)
            conj(ExactScalar(w)) ExactScalar(2) ExactScalar(a)
            ExactScalar(0) ExactScalar(a) ExactScalar(3)
        ]
        F_1x1 = ldlt(H_1x1)
        @test F_1x1.L * F_1x1.D * F_1x1.L' == H_1x1[F_1x1.p, F_1x1.p]

        H_phase = ExactScalar[
            ExactScalar(0) ExactScalar(1) expim(θ)
            ExactScalar(1) ExactScalar(0) ExactScalar(1)
            expim(-θ) ExactScalar(1) ExactScalar(0)
        ]
        F_phase = ldlt(H_phase)
        @test F_phase.L * F_phase.D * F_phase.L' == H_phase[F_phase.p, F_phase.p]

        # 4. compile_eval handles RawSymbolicCoeff constants (ℯ, BigFloat) in non-ComplexF64 targets.
        prog_e = compile_eval(ExactScalar(ℯ), Num[])
        @test evaluate(Float64, prog_e, ()) == Float64(ℯ)
        @test evaluate(BigFloat, prog_e, ()) == BigFloat(ℯ)
        bf = BigFloat("0.1")
        prog_bf = compile_eval(ExactScalar(bf), Num[])
        @test evaluate(Float64, prog_bf, ()) == Float64(bf)
        @test evaluate(BigFloat, prog_bf, ()) == bf

        # 5. variables excludes π so compile_eval(c, variables(c)) works.
        c_pi = ExactScalar(g) + ExactScalar(π)
        @test length(variables(c_pi)) == 1
        prog_pi = compile_eval(c_pi, variables(c_pi))
        @test evaluate(Float64, prog_pi, (2.0,)) ≈ 2.0 + π
        @test isequal(Symbolics.get_variables(ExactScalar(exp(θ))), [Symbolics.unwrap(θ)])

        # 6. print_ratfunc parenthesizes 1-term complex-scalar numerators.
        rf_cg = ExactScalar((1 + im) * g) / ExactScalar(Δ + g)
        @test startswith(string(rf_cg), "(")
        rf_cbig = ExactScalar(BigInt(10)^30 * (1 + im)) / ExactScalar(Δ + g)
        @test startswith(string(rf_cbig), "(")

        # 7. sqrt(ExactScalar(2.0)) avoids eager SymbolicUtils fallback allocation.
        f_sqrt_alloc(c) = @allocated sqrt(c)
        f_sqrt_alloc(ExactScalar(2.0))
        @test f_sqrt_alloc(ExactScalar(2.0)) == 0
    end

    @testset "Final polish audit regressions" begin
        @variables c_var::Real

        # 1. ParamRelation(hi, lo, sign) always eliminates hi^2 -> 1 + sign * lo^2 even when lo < hi.
        rel_ba = ParamRelation(b, a, -1)
        @test isequal(reduce_relations(ExactScalar(b^2 - 1), [rel_ba]), ExactScalar(-a^2))
        @test isequal(reduce_relations(ExactScalar(b^2), [rel_ba]; gated = false), ExactScalar(1 - a^2))
        @test isequal(reduce_relations(ExactScalar(a^2), [rel_ba]; gated = false), ExactScalar(a^2))
        @test iszero(reduce_relations(ExactScalar(a^2 + b^2 - 1), [rel_ba]))
        @test isequal(reduce_relations(ExactScalar(b^2 - 1), [ParamRelation(b, a, 1)]), ExactScalar(a^2))
        @test iszero(
            reduce_relations(
                ExactScalar(c_var^2 + a^2 - 2),
                [ParamRelation(b, a, -1), ParamRelation(c_var, b, 1)],
            ),
        )
        @test isequal(
            reduce_relations(ExactScalar(sin(θ)^2 - 1), [ParamRelation(sin(θ), cos(θ), -1)]),
            ExactScalar(-cos(θ)^2),
        )

        # 2. reduce_raw_via_transient orientation is deterministic and preserves hi -> lo.
        raw_b2m1 = ExactScalars.raw_coeff(ExactScalars.raw_tail(ExactScalar(b^2 - 1)), true)
        raw_b2 = ExactScalars.raw_coeff(ExactScalars.raw_tail(ExactScalar(b^2)), true)
        @test isequal(reduce_relations(raw_b2m1, [rel_ba]), ExactScalar(-a^2))
        @test isequal(reduce_relations(raw_b2, [rel_ba]; gated = false), ExactScalar(1 - a^2))

        # 3. Even multiples of π fold cleanly in phase_coeff and canonical_phase_factors!.
        @test isequal(expim(2 * π_sym), ExactScalar(1))
        @test isequal(expim(-4 * π_sym), ExactScalar(1))
        @test isequal(expim(2 * π_sym + θ), expim(θ))
        @test isequal(expim(π_sym / 5 + θ) * expim(9 * π_sym / 5), expim(θ))
        @test isequal(expim(π_sym / 5) * expim(9 * π_sym / 5), ExactScalar(1))
        @test isequal(expim(π_sym / 6 + θ) * expim(11 * π_sym / 6), expim(θ))

        # 4. Real RatFunc with anti-self-conjugate or unit-scaled denominator isreal, expim, harmonics.
        r_anti = (ExactScalar(1) / ExactScalar((2 + im) * x + y)) * (ExactScalar(1) / ExactScalar((2 - im) * x + y))
        @test isreal(r_anti)
        @test isequal(conj(r_anti), r_anti)
        @test iszero(imag(r_anti))
        @test !isreal(im * r_anti)
        p_anti = expim(r_anti)
        @test isone(conj(p_anti) * p_anti)
        @test isequal(p_anti * p_anti, expim(2 * r_anti))
        @test isequal(harmonics(expim(r_anti * ExactScalar(t)), r_anti, t), Dict(1 => ExactScalar(1)))
        r_unit_i = ExactScalar(1 + im) / ExactScalar(z + im * conj(z))
        @test isreal(r_unit_i)
        @test !isreal(im * r_unit_i)
    end
end
