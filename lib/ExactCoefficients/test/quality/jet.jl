using ExactCoefficients: ExactCoefficients, Coeff, expim, exponential_form, phase_terms,
    to_cnum, to_num, trigonometric_form, scalar_value, variables, poly_terms,
    max_exponent, min_exponent, truncate_exponent, sector, coeff
using JET: JET
using LaTeXStrings: LaTeXStrings
using Latexify: latexify
using LinearAlgebra: det, dot, norm
using SymbolicUtils: simplify, substitute
using Symbolics: Num, @variables
using Test

const EXT = Base.get_extension(ExactCoefficients, :ExactCoefficientsLatexifyExt)
const TARGETS = (ExactCoefficients, EXT)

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
                ("LinearAlgebra", () -> (det(C), norm(Coeff[to_cnum(3), to_cnum(4)]), norm(expim(θ)), dot(c, c))),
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
            ],
        )
    end
end
