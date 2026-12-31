using ExactScalars: ExactScalars, AlgebraicRelation, ExactScalar, EvalProgram,
    ExactLU, ExactLDLT, FrequencyTerm, charpoly, compile_eval, compile_rules,
    complete_relations, denominator_factors, eval_scratch, evaluate, evaluate!, expim,
    exponential_form, frequency_terms, harmonic, harmonics, has_float, isexact,
    is_negative_real, is_polynomial, is_ratfunc, monomial_content, monomial_magnitude,
    monomials, mul_truncated, order_bounds, partial_fractions, phase_terms,
    reduce_relations, rref, secular, series, to_cnum, to_num, to_symbolic,
    trigonometric_form, truncate_order, try_int, try_rational_sqrt, unit_scalar_content,
    variables, terms, coeff
using JET: JET
using LaTeXStrings: LaTeXStrings
using Latexify: latexify
using LinearAlgebra: Hermitian, det, dot, ldlt, lu, norm, rank, nullspace
import MutableArithmetics as MA
using SymbolicUtils: simplify, substitute
using Symbolics: Num, @variables
using Test

const EXT = Base.get_extension(ExactScalars, :ExactScalarsLatexifyExt)
const MA_EXT = Base.get_extension(ExactScalars, :ExactScalarsMutableArithmeticsExt)
const TARGETS = (ExactScalars, EXT, MA_EXT)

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
    @testset "JET report_package (ExactScalars)" begin
        test_no_reports(
            JET.report_package(ExactScalars; target_modules = (ExactScalars,)),
        )
    end

    @testset "JET report_package (ExactScalarsLatexifyExt)" begin
        @test EXT isa Module
        test_no_reports(JET.report_package(EXT; target_modules = (EXT,)))
    end

    @testset "JET report_package (ExactScalarsMutableArithmeticsExt)" begin
        @test MA_EXT isa Module
        test_no_reports(JET.report_package(MA_EXT; target_modules = (MA_EXT,)))
    end

    @testset "JET per feature" begin
        @variables g::Real Δ::Real ω::Real t::Real θ::Real
        c = to_cnum(g)
        C = ExactScalar[to_cnum(g) to_cnum(1); to_cnum(Δ) to_cnum(2)]
        test_entries(
            [
                ("ExactScalar arithmetic", () -> (c + 1, c - c, 2c, c / 2, c / c, c^2, -c, conj(c), isone(c), zero(c))),
                ("to_num", () -> to_num(to_cnum(2g))),
                ("radicals", () -> to_num(to_cnum(sqrt(Num(3)) * sqrt(Num(5)) * g))),
                ("recognized sum and product", () -> (to_cnum(g * Δ + Δ^2 + 2), to_cnum(3 * g * Δ * sqrt(2) * (g + Δ)))),
                (
                    "LinearAlgebra", () -> begin
                        F = lu(C)
                        b = ExactScalar[to_cnum(1), to_cnum(0)]
                        H = ExactScalar[to_cnum(g) to_cnum(im); to_cnum(-im) to_cnum(Δ)]
                        (
                            det(C), norm(ExactScalar[to_cnum(3), to_cnum(4)]), norm(expim(θ)), dot(c, c),
                            F, F \ b, C \ b, inv(C), rref(C), rank(C), nullspace(C), charpoly(C),
                            ldlt(H), ldlt(Hermitian(H)),
                        )
                    end,
                ),
                ("expim arithmetic", () -> (expim(ω * t) * expim(θ), real(expim(θ)), abs2(expim(θ)))),
                ("phase forms", () -> (exponential_form(cos(ω * t)), trigonometric_form(expim(ω * t)), phase_terms(exponential_form(cos(ω * t))))),
                ("substitute", () -> substitute(expim(ω * t), Dict(ω => θ))),
                ("simplify", () -> simplify(to_cnum(cos(θ)^2 + sin(θ)^2))),
                (
                    "perturbation & evaluate", () -> (
                        evaluate(Float64, sqrt(ExactScalar(2))),
                        evaluate(ComplexF64, ExactScalar(1 // 2 + im)),
                        order_bounds(to_cnum(g^2 + g * Δ + 1), g),
                        truncate_order(to_cnum(g^2 + g * Δ + 1), g; min = 1),
                        coeff(to_cnum(g^2 * Δ + g * Δ^2), g^2),
                        terms(to_cnum(g^2 + Δ)),
                        variables(to_cnum(g^2 + Δ)),
                        sqrt(ExactScalar(2)),
                        ExactScalar(g)^(1 // 2),
                    ),
                ),
                ("latexify", () -> (latexify(ExactScalar(1 // 2 + 2im)), latexify(expim(ω * t)), repr(MIME("text/latex"), c), repr(MIME("text/latex"), [c]))),
                (
                    "protocol, accumulator & exact angles", () -> (
                        real(c + im),
                        imag(c + im),
                        to_symbolic(c),
                        isreal(c),
                        isfinite(c),
                        is_polynomial(c),
                        isexact(c),
                        has_float(c),
                        try_int(ExactScalar(3)),
                        try_rational_sqrt(ExactScalar(9 // 4)),
                        is_negative_real(ExactScalar(-2)),
                        unit_scalar_content(2 * expim(θ)),
                        monomial_magnitude(c + 2im),
                        monomials(c + 1),
                        cis(c),
                        cispi(ExactScalar(1 // 4)),
                        numerator(inv(c + ExactScalar(Δ))),
                        denominator(inv(c + ExactScalar(Δ))),
                        expim(ω * t + π / 2),
                        inv(ExactScalar(1) + sqrt(ExactScalar(2))),
                        sqrt(ExactScalar(im)),
                        sum(ExactScalar[c, ExactScalar(Δ), ExactScalar(1)]),
                        MA.operate(sum, ExactScalar[c, ExactScalar(Δ)]),
                        substitute(c, compile_rules(g => 2)),
                    ),
                ),
                (
                    "RatFunc & partial_fractions", () -> (
                        inv(c + ExactScalar(Δ)),
                        inv(c + ExactScalar(Δ)) + inv(c - ExactScalar(Δ)),
                        inv(c + ExactScalar(Δ)) * inv(c - ExactScalar(Δ)),
                        (c^2 - ExactScalar(Δ)^2) / (c - ExactScalar(Δ)),
                        conj(inv(c + im * ExactScalar(Δ))),
                        is_ratfunc(inv(c + ExactScalar(Δ))),
                        denominator_factors(inv(c + ExactScalar(Δ))),
                        partial_fractions(inv((c - 1) * (c + 1)), g),
                    ),
                ),
                (
                    "weighted perturbation", () -> begin
                        p = to_cnum(g^2 + g * Δ + Δ^2)
                        (
                            order_bounds(p, (g => 1, Δ => 2)),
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
                        rel = AlgebraicRelation(to_cnum(g^2 + Δ^2), ExactScalar(1))
                        (
                            complete_relations(AlgebraicRelation[rel]),
                            reduce_relations(to_cnum(g^2 + Δ^2), AlgebraicRelation[rel]),
                            exponential_form(to_cnum(cosh(θ)); hyperbolic = true),
                        )
                    end,
                ),
                (
                    "EvalProgram evaluator", () -> begin
                        prog = compile_eval(ExactScalar[inv(to_cnum(Δ + g)), expim(ω * t)], Num[g, Δ, ω, t])
                        out = Vector{ComplexF64}(undef, 2)
                        scratch = eval_scratch(ComplexF64, prog)
                        prog(out, scratch, (0.2, 1.5, 3.0, 0.4))
                        sprog = compile_eval(expim(ω * t), Num[ω, t])
                        sbuf = eval_scratch(ComplexF64, sprog)
                        (out, prog(ComplexF64, (0.2, 1.5, 3.0, 0.4)), sprog(sbuf, (3.0, 0.4)), sprog(ComplexF64, (3.0, 0.4)))
                    end,
                ),
            ],
        )
    end
end
