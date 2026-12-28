using ExactScalars
using ExactScalars: ExactScalar, expim, to_cnum
using Latexify
using LaTeXStrings
using Symbolics: @variables
using Test

@testset "Standalone ExactScalar LaTeX" begin
    @variables g κ θ

    cases = [
        (to_cnum(2im), L"2\mathit{i}"),
        (to_cnum(g), L"g"),
        (to_cnum(im * g), L"g ~ \mathit{i}"),
        (to_cnum(g + im * κ), L"g + \kappa ~ \mathit{i}"),
        (expim(θ), L"e^{i \theta}"),
        (expim(g + κ), L"e^{i \left( g + \kappa \right)}"),
        (expim(-g - κ), L"e^{-i \left( g + \kappa \right)}"),
    ]

    for (c, expected) in cases
        @test c isa ExactScalar
        @test latexify(c) == expected
        @test repr(MIME"text/latex"(), c) == expected
        @test repr(MIME"text/markdown"(), c) == expected
    end
end

@testset "ExactScalar arrays render as LaTeX arrays" begin
    @variables E γ ω

    M = fill(to_cnum(0), 3, 3)
    M[2, 2] = to_cnum(0.25 * E^4 * γ / ω^4)
    matrix_body = raw"""
    \left[
    \begin{array}{ccc}
    0 & 0 & 0 \\
    0 & \frac{0.25 ~ E^{4} ~ \gamma}{\omega^{4}} & 0 \\
    0 & 0 & 0 \\
    \end{array}
    \right]"""
    matrix_tex = "\\begin{equation}\n" * matrix_body * "\n\\end{equation}\n"
    @test String(latexify(M)) == matrix_tex
    @test repr(MIME"text/latex"(), M) == "\$\$ " * matrix_body * " \$\$"

    # One column per prefactor branch: pure imaginary, mixed, and native zero.
    v = [to_cnum(2im), to_cnum(E + im * γ), to_cnum(0)]
    vector_body = raw"""
    \left[
    \begin{array}{c}
    2\mathit{i} \\
    E + \gamma ~ \mathit{i} \\
    0 \\
    \end{array}
    \right]"""
    vector_tex = "\\begin{equation}\n" * vector_body * "\n\\end{equation}\n"
    @test String(latexify(v)) == vector_tex
    @test repr(MIME"text/latex"(), v) == "\$\$ " * vector_body * " \$\$"
end
