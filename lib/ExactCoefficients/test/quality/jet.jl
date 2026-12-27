using ExactCoefficients: ExactCoefficients, AlgebraicRelation, Coeff, CoeffAccumulator,
    CoeffProgram, ExactLU, ExactHermitianLDLT, FrequencyTerm, accumulate!, build, charpoly,
    compile_eval, compile_rules, complete_relations, denominator_factors, eval_program,
    eval_program!, eval_scalar, eval_scratch, exact_lu, exact_solve, expim, expim_pi,
    exponential_form, frequency_terms, harmonic, harmonics, has_float, hermitian_ldlt,
    imag_part, is_exact, is_negative_real, is_polynomial, is_ratfunc, monomial_content,
    monomial_magnitude, monomials, mul_truncated, partial_fractions, phase_terms,
    real_part, reduce_relations, rref, scalar_value, secular, series, to_cnum, to_num,
    to_symbolic, trigonometric_form, truncate_order, try_int, try_rational_sqrt,
    unit_scalar_content, variables, weighted_order_bounds, poly_terms, max_exponent,
    min_exponent, truncate_exponent, sector, coeff
using JET: JET
using LaTeXStrings: LaTeXStrings
using Latexify: latexify
using LinearAlgebra: det, dot, norm, rank, nullspace
import MutableArithmetics as MA
using SymbolicUtils: simplify, substitute
using Symbolics: Num, @variables
using Test

const EXT = Base.get_extension(ExactCoefficients, :ExactCoefficientsLatexifyExt)
const MA_EXT = Base.get_extension(ExactCoefficients, :ExactCoefficientsMutableArithmeticsExt)
const TARGETS = (ExactCoefficients, EXT, MA_EXT)

report_text(report) = sprint(show, MIME("text/plain"), report)

test_no_reports(report) = test_no_reports(JET.get_reports(report))
function test_no_reports(reports::Vector)
    reports = map(report_text, reports)
    isempty(reports) || @info "unexpected JET reports" reports
    @test isempty(reports)
    return
end

function test_entries(entries)
    for (name, thunk) in entries
        @testset "$name" begin
            test_no_reports(JET.@report_call target_modules = TARGETS thunk())
            test_no_reports(JET.@report_opt target_modules = TARGETS thunk())
        end
    end
    return
end

@static if isempty(VERSION.prerelease)
    @testset "JET report_package (ExactCoefficients)" begin
        test_no_reports(
            JET.report_package(ExactCoefficients; target_modules = (ExactCoefficients,)),
        )
    end

    @testset "JET report_package (ExactCoefficientsLatexifyExt)" begin
        @test EXT isa Module
        test_no_reports(JET.report_package(EXT; target_modules = (EXT,)))
    end

    @testset "JET report_package (ExactCoefficientsMutableArithmeticsExt)" begin
        @test MA_EXT isa Module
        test_no_reports(JET.report_package(MA_EXT; target_modules = (MA_EXT,)))
    end

    @testset "JET per feature" begin
        @variables g::Real Δ::Real ω::Real t::Real θ::Real
        c = to_cnum(g)
        C = Coeff[to_cnum(g) to_cnum(1); to_cnum(Δ) to_cnum(2)]
        test_entries(
            [
                ("Coeff arithmetic", () -> (c + 1, c - c, 2c, c / 2, c / c, c^2, -c, conj(c), isone(c), zero(c))),
                ("to_num", () -> to_num(to_cnum(2g))),
                ("radicals", () -> to_num(to_cnum(sqrt(Num(3)) * sqrt(Num(5)) * g))),
                ("recognized sum and product", () -> (to_cnum(g * Δ + Δ^2 + 2), to_cnum(3 * g * Δ * sqrt(2) * (g + Δ)))),
                (
                    "LinearAlgebra", () -> (
                        det(C), norm(Coeff[to_cnum(3), to_cnum(4)]), norm(expim(θ)), dot(c, c),
                        exact_lu(C), exact_solve(C, Coeff[to_cnum(1), to_cnum(0)]),
                        inv(C), rref(C), rank(C), nullspace(C), charpoly(C),
                        hermitian_ldlt(Coeff[to_cnum(g) to_cnum(im); to_cnum(-im) to_cnum(Δ)]),
                    ),
                ),
                ("expim arithmetic", () -> (expim(ω * t) * expim(θ), real(expim(θ)), abs2(expim(θ)))),
                ("phase forms", () -> (exponential_form(cos(ω * t)), trigonometric_form(expim(ω * t)), phase_terms(exponential_form(cos(ω * t))))),
                ("substitute", () -> substitute(expim(ω * t), Dict(ω => θ))),
                ("simplify", () -> simplify(to_cnum(cos(θ)^2 + sin(θ)^2))),
                (
                    "perturbation & scalar_value", () -> (
                        scalar_value(Float64, sqrt(Coeff(2))),
                        scalar_value(ComplexF64, Coeff(1 // 2 + im)),
                        max_exponent(to_cnum(g^2 + g * Δ + 1), g),
                        min_exponent(to_cnum(g^2 + g * Δ + 1), g),
                        truncate_exponent(to_cnum(g^2 + g * Δ + 1), g; min = 1),
                        sector(to_cnum(g^2 * Δ + g * Δ^2), g^2),
                        coeff(to_cnum(g^2 * Δ + g * Δ^2), g^2),
                        poly_terms(to_cnum(g^2 + Δ)),
                        variables(to_cnum(g^2 + Δ)),
                        sqrt(Coeff(2)),
                        Coeff(g)^(1 // 2),
                    ),
                ),
                ("latexify", () -> (latexify(Coeff(1 // 2 + 2im)), latexify(expim(ω * t)), repr(MIME("text/latex"), c), repr(MIME("text/latex"), [c]))),
                (
                    "protocol, accumulator & exact angles", () -> (
                        real_part(c + im),
                        imag_part(c + im),
                        to_symbolic(c),
                        isreal(c),
                        isfinite(c),
                        is_polynomial(c),
                        is_exact(c),
                        has_float(c),
                        try_int(Coeff(3)),
                        try_rational_sqrt(Coeff(9 // 4)),
                        is_negative_real(Coeff(-2)),
                        unit_scalar_content(2 * expim(θ)),
                        monomial_magnitude(c + 2im),
                        monomials(c + 1),
                        expim_pi(1 // 4),
                        expim(ω * t + π / 2),
                        inv(Coeff(1) + sqrt(Coeff(2))),
                        sqrt(Coeff(im)),
                        sum(Coeff[c, Coeff(Δ), Coeff(1)]),
                        MA.operate(sum, Coeff[c, Coeff(Δ)]),
                        substitute(c, compile_rules(g => 2)),
                    ),
                ),
                (
                    "RatFunc & partial_fractions", () -> (
                        inv(c + Coeff(Δ)),
                        inv(c + Coeff(Δ)) + inv(c - Coeff(Δ)),
                        inv(c + Coeff(Δ)) * inv(c - Coeff(Δ)),
                        (c^2 - Coeff(Δ)^2) / (c - Coeff(Δ)),
                        conj(inv(c + im * Coeff(Δ))),
                        is_ratfunc(inv(c + Coeff(Δ))),
                        denominator_factors(inv(c + Coeff(Δ))),
                        partial_fractions(inv((c - 1) * (c + 1)), g),
                    ),
                ),
                (
                    "weighted perturbation", () -> begin
                        p = to_cnum(g^2 + g * Δ + Δ^2)
                        (
                            weighted_order_bounds(p, (g => 1, Δ => 2)),
                            truncate_order(p, (g => 1, Δ => 2); max = 3),
                            mul_truncated(p, p, (g => 1, Δ => 1), 3),
                        )
                    end,
                ),
                (
                    "series", () -> (
                        series(inv(to_cnum(Δ + g)), g, 3),
                        series(expim(g * θ), g, 3),
                    ),
                ),
                (
                    "harmonics & secular", () -> (
                        frequency_terms(exponential_form(g * cos(ω * t)), t),
                        harmonics(exponential_form(g * cos(ω * t)), ω, t),
                        harmonics(exponential_form(cos(ω * t) * cos(Δ * t)), (ω, Δ), t),
                        secular(exponential_form(cos(ω * t)^2), ω, t),
                    ),
                ),
                (
                    "AlgebraicRelation & hyperbolic form", () -> begin
                        rel = AlgebraicRelation(to_cnum(g^2 + Δ^2), Coeff(1))
                        (
                            complete_relations(AlgebraicRelation[rel]),
                            reduce_relations(to_cnum(g^2 + Δ^2), AlgebraicRelation[rel]),
                            exponential_form(to_cnum(cosh(θ)); hyperbolic = true),
                        )
                    end,
                ),
                (
                    "CoeffProgram evaluator", () -> begin
                        prog = compile_eval(Coeff[inv(to_cnum(Δ + g)), expim(ω * t)], Num[g, Δ, ω, t])
                        out = Vector{ComplexF64}(undef, 2)
                        scratch = eval_scratch(ComplexF64, prog)
                        eval_program!(out, scratch, prog, (0.2, 1.5, 3.0, 0.4))
                        (out, eval_program(ComplexF64, prog, (0.2, 1.5, 3.0, 0.4)))
                    end,
                ),
            ],
        )
    end
end
