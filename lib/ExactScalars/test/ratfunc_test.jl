using ExactScalars: ExactScalars, ExactScalar, ParamRelation, ScalarAccumulator,
    accumulate!, build, compile_rules, denominator_factors, expim, exponential_form,
    has_float, isexact, is_polynomial, is_ratfunc, order_bounds,
    partial_fractions, phase_terms, reduce_relations, evaluate, coeff,
    to_cnum, to_num, to_symbolic, trigonometric_form, truncate_order, variables
using Latexify: latexify
using SymbolicUtils: SymbolicUtils, simplify, substitute
using Symbolics: Symbolics, Num, @variables
using Test

@testset "Partially-factored RatFunc, UFD poly_divexact & partial_fractions" begin
    @variables x::Real y::Real z::Real Δ::Real Δ1::Real Δ2::Real ω::Real γ::Real g::Real λ::Real t::Real θ::Real
    cx, cy, cz = to_cnum(x), to_cnum(y), to_cnum(z)
    cΔ, cΔ1, cΔ2, cω, cγ = to_cnum(Δ), to_cnum(Δ1), to_cnum(Δ2), to_cnum(ω), to_cnum(γ)
    cg, cλ = to_cnum(g), to_cnum(λ)

    @testset "Denominators with many shared factors stay canonical" begin
        p = prod(inv((cx + k) * (cx + 20 + k)) for k in 1:10)
        q = prod(inv(to_cnum(Symbolics.expand((x + k) * (x + 40 + k)))) for k in 1:10)
        r = p * q
        @test length(denominator_factors(r)) == 30
        @test isequal(r, prod(inv((cx + k)^2 * (cx + 20 + k) * (cx + 40 + k)) for k in 1:10))
    end

    @testset "Exact division and GCD redo an Int overflow in BigInt" begin
        big = 3 * 10^9
        a = ExactScalars.coeff_as_poly((cx + big)^2 * (cx + 1))
        b = ExactScalars.coeff_as_poly((cx + big) * (cx - big))
        shared = ExactScalars.coeff_as_poly(cx + big)
        @test a.scalars isa Vector{ExactScalars.ExactComplex}
        @test isequal(ExactScalars.poly_gcd_univariate(a, b, only(a.vars)), shared)
        @test isequal((cx + big)^2 * (cx + 1) / ((cx + big) * (cx - big)), (cx + big) * (cx + 1) / (cx - big))
    end

    @testset "Struct size and union-splitting invariant" begin
        @test sizeof(ExactScalar) == 32
        r = inv(cΔ + cω)
        @test is_ratfunc(r)
        @test !is_polynomial(r)
        @test isexact(r)
        @test !has_float(r)
        @test isreal(r)
        @test isfinite(r)
        @test !iszero(r)
        @test !isone(r)
        # Single-monomial division stays in Poly.
        @test is_polynomial(inv(cx))
        @test !is_ratfunc(inv(cx))
        # Radical rationalization still beats RatFunc.
        @test is_polynomial(inv(ExactScalar(1) + sqrt(ExactScalar(2))))
        @test !is_ratfunc(inv(ExactScalar(1) + sqrt(ExactScalar(2))))
        # Float denominator stays RawSymbolicCoeff (RatFunc is exact UFD).
        @test !is_ratfunc(inv(ExactScalar(0.5) + cx))
    end

    @testset "Canonical primitive sign-normalized denominator factors" begin
        @test isequal(inv(2 * (cx + cy)), ExactScalar(1 // 2) / (cx + cy))
        @test isequal(inv(-cx - cy), -inv(cx + cy))
        @test isequal(inv(im * (cx + cy)), -im * inv(cx + cy))
        @test isequal(inv((1 + im) * (cx + cy)), ExactScalar(1 // 2 - 1im // 2) / (cx + cy))
        @test isequal(inv(cx * (cx + cy)), inv(cx) / (cx + cy))
        @test isequal(inv(inv(cx)^2 + inv(cx)), cx^2 / (cx + 1))
        @test hash(inv(2 * (cx + cy))) == hash(ExactScalar(1 // 2) / (cx + cy))
        @test hash(inv(-cx - cy)) == hash(-inv(cx + cy))

        # Common monomial factor pulled out cleanly.
        r = inv(cx^2 + cx * cy)
        @test is_ratfunc(r)
        @test isequal(numerator(r), ExactScalar(1))
        @test isequal(denominator(r), cx^2 + cx * cy)
        @test isequal(numerator(r) / denominator(r), r)
        @test length(denominator_factors(r)) == 1
    end

    @testset "Exact multivariate & univariate cancellation" begin
        # Multivariate cancellation.
        @test isequal((cx^2 - cy^2) / (cx - cy), cx + cy)
        @test is_polynomial((cx^2 - cy^2) / (cx - cy))
        @test isequal(((cx + cy) * (cΔ + cω)) / (cx + cy), cΔ + cω)
        @test isequal(((cx + cy)^2 * (cx - cy)) / (cx + cy), (cx + cy) * (cx - cy))
        @test isequal((cx^3 + cy^3) / (cx + cy), cx^2 - cx * cy + cy^2)

        # Gaussian-integer coefficients in multivariate exact division.
        @test isequal((cx^2 + cy^2) / (cx + im * cy), cx - im * cy)
        @test isequal(((2 + im) * (cx + cy) * (cx - 2 * cy)) / (cx - 2 * cy), (2 + im) * (cx + cy))

        # Univariate GCD cancellation.
        r = (cx^2 - 1) / (cx^2 + 2 * cx + 1)
        @test is_ratfunc(r)
        @test isequal(r, (cx - 1) / (cx + 1))
        r2 = (cx^2 + 1) / (cx^2 + 2im * cx - 1)
        @test isequal(r2, (cx - im) / (cx + im))

        # Phase- and radical-bearing numerators still cancel UFD denominators!
        ph = expim(ω * t)
        @test isequal(((cΔ + cω) * ph) / (cΔ + cω), ph)
        @test isequal(((cΔ + cω) * ph + 2 * (cΔ + cω) * conj(ph)) / (cΔ + cω), ph + 2 * conj(ph))
        @test isequal(((cΔ + cω) * sqrt(ExactScalar(2))) / (cΔ + cω), sqrt(ExactScalar(2)))
        @test isequal(((cΔ + cω) * ph / (cΔ + cω)) * conj(ph), ExactScalar(1))
    end

    @testset "Factorwise LCM addition, multiplication, powers & inversion" begin
        r1 = inv(cΔ1 - cω)
        r2 = inv(cΔ2 - cω)
        s = r1 + r2
        @test is_ratfunc(s)
        # Denominator stays partially factored (2 linear factors, NOT expanded quadratic)!
        @test length(denominator_factors(s)) == 2
        @test iszero(s - r1 - r2)
        @test isequal(s * (cΔ1 - cω) * (cΔ2 - cω), cΔ1 + cΔ2 - 2 * cω)

        # Adding same factor with higher multiplicity uses LCM (max exponent).
        r3 = inv((cΔ1 - cω)^2)
        s2 = r1 + r3
        @test length(denominator_factors(s2)) == 1
        @test denominator_factors(s2)[1].second == 2
        @test isequal(s2 * (cΔ1 - cω)^2, cΔ1 - cω + 1)

        # Difference and mathematical equality of differently-factored denominators.
        @test iszero(inv(cx^2 - 1) - inv(cx - 1) * inv(cx + 1))
        @test isequal(inv(cx^2 - 1), inv(cx - 1) * inv(cx + 1))
        @test hash(inv(cx^2 - 1)) == hash(inv(cx - 1) * inv(cx + 1))
        @test isequal(inv(cΔ - cω)^2, inv((cΔ - cω)^2))
        @test hash(inv(cΔ - cω)^2) == hash(inv((cΔ - cω)^2))
        @test isone(inv(cx^2 - 1) / (inv(cx - 1) * inv(cx + 1)))

        # Inversion and integer powers.
        q = (cx + cy) / (cΔ + cω)
        @test isequal(inv(q), (cΔ + cω) / (cx + cy))
        @test isone(q * inv(q))
        @test isequal(q^0, ExactScalar(1))
        @test isequal(q^2, (cx + cy)^2 / (cΔ + cω)^2)
        @test isequal(q^(-2), (cΔ + cω)^2 / (cx + cy)^2)
        @test isequal(q * q^(-1), ExactScalar(1))

        # Native and Poly addition/multiplication with RatFunc.
        @test isequal((inv(cx + 1) + 1) * (cx + 1), cx + 2)
        @test isequal((inv(cx + 1) + cx) * (cx + 1), cx^2 + cx + 1)
        @test isequal((2 * inv(cx + 1)) / 2, inv(cx + 1))
        @test isequal((inv(cx + 1) / cy) * cy, inv(cx + 1))

        # ScalarAccumulator / sum on RatFunc arrays.
        arr = ExactScalar[r1, r2, -r1, cx]
        @test isequal(sum(arr), r2 + cx)
    end

    @testset "Complex conjugation, real/imag, lowering & printing" begin
        lor = inv(cΔ + im * cγ / 2)
        @test is_ratfunc(lor)
        @test !isreal(lor)
        clor = conj(lor)
        @test is_ratfunc(clor)
        @test isequal(clor, inv(cΔ - im * cγ / 2))
        @test isreal(lor + clor)
        @test isequal((lor + clor) * (cΔ^2 + cγ^2 / 4), 2 * cΔ)

        # Phase numerator stays RatFunc and cancels under phase multiplication.
        p_rf = expim(ω * t) / (cΔ + cω)
        @test is_ratfunc(p_rf)
        @test isequal(p_rf * expim(-ω * t), inv(cΔ + cω))
        @test isequal(conj(p_rf), expim(-ω * t) / (cΔ + cω))

        # to_num / to_symbolic / show / latexify.
        r = (cg + 1) / (cΔ + cω)
        @test isequal(real(r), (g + 1) / (Δ + ω))
        @test isequal(imag(r), Num(0))
        @test isequal(to_num(r), Complex((g + 1) / (Δ + ω), Num(0)))
        @test occursin("/", sprint(show, r))
        @test !isempty(string(latexify(r)))
        @test to_symbolic(r) isa SymbolicUtils.BasicSymbolic
    end

    @testset "Substitution, derivative, phase_terms, reduce_relations & perturbation" begin
        r = cg^2 / (cΔ - cω)
        @test isequal(substitute(r, Dict(Δ => 2 * ω)), cg^2 / cω)
        @test is_polynomial(substitute(r, Dict(Δ => 2 * ω)))
        @test isequal(substitute(r, compile_rules(g => 3, Δ => 5, ω => 2)), ExactScalar(3))

        # Phase substitution validation still fires on RatFunc numerators.
        @test_throws ArgumentError substitute(expim(ω * t) / (cΔ + cω), Dict(ω => im))

        # Exact derivative on RatFunc.
        d_r = Symbolics.derivative(inv(cΔ - cω), Δ)
        @test is_ratfunc(d_r)
        @test isequal(d_r, -inv((cΔ - cω)^2))
        d_r2 = Symbolics.derivative((cx^2 + 1) / (cx + 1), x)
        @test isequal(d_r2, (cx^2 + 2 * cx - 1) / (cx + 1)^2)

        # Phase forms and phase_terms on RatFunc.
        rf_cos = to_cnum(cos(ω * t)) / (cΔ + cω)
        ef = exponential_form(rf_cos)
        @test is_ratfunc(ef)
        pts = phase_terms(ef)
        @test length(pts) == 2
        @test isequal(sum(pt.amplitude * expim(pt.phase) for pt in pts), ef)
        @test isequal(trigonometric_form(ef), rf_cos)

        # reduce_relations on RatFunc.
        @variables u::Real v::Real
        rel = ParamRelation(u, v, -1)
        rf_rel = (to_cnum(u)^2 + to_cnum(v)^2) / (cΔ + cω)
        @test isequal(reduce_relations(rf_rel, [rel]), inv(cΔ + cω))

        # Perturbation API on RatFunc (when expansion var is absent from den).
        pert = (cλ + 3 * cλ^2 + 5 * cλ^3) / (cΔ1 - cω) + cλ^2 / (cΔ2 - cω)
        @test is_ratfunc(pert)
        @test order_bounds(pert, λ) == (1 // 1, 3 // 1)
        @test isequal(coeff(pert, λ^2), 3 / (cΔ1 - cω) + inv(cΔ2 - cω))
        @test isequal(cλ^2 * coeff(pert, λ^2), cλ^2 * (3 / (cΔ1 - cω) + inv(cΔ2 - cω)))
        @test isequal(truncate_order(pert, λ; max = 2), cλ / (cΔ1 - cω) + cλ^2 * (3 / (cΔ1 - cω) + inv(cΔ2 - cω)))
        @test_throws ArgumentError order_bounds(inv(cλ + cΔ), λ)
        @test_throws ArgumentError coeff(inv(cλ + cΔ), λ)

        # variables & get_variables on RatFunc.
        vs = variables(r)
        @test length(vs) == 3
        @test length(Symbolics.get_variables(r)) == 3

        # evaluate on RatFunc (Float64, ComplexF64, BigFloat).
        env = Dict(g => 3.0, Δ => 5.0, ω => 2.0)
        @test evaluate(Float64, r, env) ≈ 3.0
        @test evaluate(ComplexF64, inv(cΔ + im * cγ / 2), Dict(Δ => 1.0, γ => 2.0)) ≈ 1 / (1.0 + 1.0im)
        bf = evaluate(BigFloat, inv(cΔ + cω), Dict(Δ => big(1.0), ω => big(2.0)))
        @test bf isa BigFloat && abs(bf - inv(big(3.0))) < big(1.0e-70)

        # Deterministic strict weak ordering isless on RatFunc.
        items = ExactScalar[ExactScalar(1), cx, inv(cx + 1), inv(cx + 2), inv((cx + 1)^2), (cx + 2) / (cx + 1)]
        s_items = sort(items)
        for i in 1:length(s_items), j in 1:length(s_items)
            if i < j
                @test isless(s_items[i], s_items[j])
                @test !isless(s_items[j], s_items[i])
            elseif i == j
                @test !isless(s_items[i], s_items[j])
            end
        end
    end

    @testset "Partial fraction decomposition (numeric and parametric)" begin
        # Simple linear factors over ℚ.
        f1 = inv((cx - 1) * (cx + 1))
        pf1 = partial_fractions(f1, x)
        @test length(pf1) == 2
        @test isequal(sum(pf1), f1)
        @test any(p -> isequal(p, ExactScalar(1 // 2) / (cx - 1)), pf1)
        @test any(p -> isequal(p, ExactScalar(-1 // 2) / (cx + 1)), pf1)

        # Repeated factor + simple factor.
        f2 = inv((cx - 1)^2 * (cx + 2))
        pf2 = partial_fractions(f2, x)
        @test length(pf2) == 3
        @test isequal(sum(pf2), f2)
        @test any(p -> isequal(p, ExactScalar(1 // 3) / (cx - 1)^2), pf2)
        @test any(p -> isequal(p, ExactScalar(-1 // 9) / (cx - 1)), pf2)
        @test any(p -> isequal(p, ExactScalar(1 // 9) / (cx + 2)), pf2)

        # Improper rational function (polynomial part + proper part).
        f3 = (cx^3 + 1) / (cx^2 - 1)
        pf3 = partial_fractions(f3, x)
        @test isequal(sum(pf3), f3)
        @test any(p -> isequal(p, cx), pf3)

        # Parametric Green's function / resolvent denominator: 1 / ((ω - Δ1)(ω - Δ2)).
        g_res = inv(cω - cΔ1) * inv(cω - cΔ2)
        pf_res = partial_fractions(g_res, ω)
        @test length(pf_res) == 2
        @test isequal(sum(pf_res), g_res)
        @test any(p -> isequal(p, inv((cΔ1 - cΔ2) * (cω - cΔ1))), pf_res)
        @test any(p -> isequal(p, -inv((cΔ1 - cΔ2) * (cω - cΔ2))), pf_res)

        # Gaussian-rational quadratic splitting: 1 / (x^2 + 1).
        f_gauss = inv(cx^2 + 1)
        pf_gauss = partial_fractions(f_gauss, x)
        @test length(pf_gauss) == 2
        @test isequal(sum(pf_gauss), f_gauss)

        # Parametric repeated pole: 1 / ((ω - Δ)^2 * (ω + Δ)).
        g_rep = inv((cω - cΔ)^2 * (cω + cΔ))
        pf_rep = partial_fractions(g_rep, ω)
        @test length(pf_rep) == 3
        @test isequal(sum(pf_rep), g_rep)

        # Denominator with constant extra factor independent of var.
        f_extra = inv((cg + 1) * (cx - 1) * (cx + 1))
        pf_extra = partial_fractions(f_extra, x)
        @test length(pf_extra) == 2
        @test isequal(sum(pf_extra), f_extra)

        # Laurent polynomial with negative power of var.
        f_laur = inv(cx * (cx + 1))
        pf_laur = partial_fractions(f_laur, x)
        @test length(pf_laur) == 2
        @test isequal(sum(pf_laur), f_laur)
    end
end
