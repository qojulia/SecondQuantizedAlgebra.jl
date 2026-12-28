# # Kossakowski Positivity and Sensitivity
#
# A Markovian open quantum system in Gorini–Kossakowski–Sudarshan–Lindblad (GKSL) form
# defines a completely positive trace-preserving (CPTP) evolution if and only if its
# Hermitian Kossakowski rate matrix ``K`` is positive semidefinite. Checking positivity
# symbolically via eigenvalues requires solving a cubic or higher-degree polynomial with
# nested radicals.
#
# Using [`hermitian_ldlt`](@ref), `ExactCoefficients.jl` computes the exact Bunch–Kaufman
# factorization ``P K P^\top = L D L^\dagger`` with zero square roots. For positive
# semidefinite matrices, every diagonal block is ``1 \times 1`` and the diagonal entries
# ``D_{kk}`` are the exact rational Schur complements governing complete positivity.
#
# We then compile ``D_{11}, D_{22}, D_{33}`` into a [`CoeffProgram`](@ref) and compute
# both the positivity boundary across cross-dissipation strength ``\eta`` and its exact
# automatic-differentiation sensitivity via `ForwardDiff.derivative`.

# ## Symbolic 3x3 Kossakowski matrix
#
# Consider a three-channel dissipative system with diagonal decay rates ``\gamma_1``,
# ``\gamma_2``, ``\gamma_3`` and coherent cross-dissipation of magnitude ``\eta`` and
# phase ``\phi`` coupling channels 1–2 and 2–3:
#
# ```math
# K = \begin{pmatrix}
#   \gamma_1 & \eta e^{i\phi} & 0 \\
#   \eta e^{-i\phi} & \gamma_2 & \eta \\
#   0 & \eta & \gamma_3
# \end{pmatrix}.
# ```

using ExactCoefficients
using ExactCoefficients: hermitian_ldlt, charpoly, compile_eval, eval_scratch,
    evaluate!, evaluate_scalar, depends_on
using ForwardDiff: derivative
using LaTeXStrings
using LinearAlgebra: Hermitian, eigvals
using Plots
using Symbolics: @variables

@variables γ1 γ2 γ3 η φ λ

K = Coeff[
    γ1              Coeff(η) * expim(φ)   0;
    Coeff(η) * expim(-φ)  γ2              η;
    0               η                     γ3
]

# ## Exact square-root-free LDL' factorization
#
# Calling [`hermitian_ldlt`](@ref) produces `K[F.p, F.p] == F.L * F.D * F.L'` using only
# exact rational-function arithmetic:

F = hermitian_ldlt(K)
@assert F.L * F.D * F.L' == K[F.p, F.p]
F.block_sizes

# Because the phases cancel in ``e^{i\phi} e^{-i\phi} = 1``, every diagonal Schur
# complement ``D_{kk}`` is independent of ``\phi``:

schur = [F.D[k, k] for k in 1:3]

#-

@assert all(!depends_on(d, φ) for d in schur)

# We can also verify that the product of the diagonal Schur complements matches the
# constant term ``-\det(K)`` of the Samuelson–Berkowitz [`charpoly`](@ref):

cp = charpoly(K)
@assert prod(schur) == -cp[1]

# Complete positivity requires ``D_{11} \ge 0``, ``D_{22} \ge 0``, and ``D_{33} \ge 0``.
# For positive ``\gamma_1, \gamma_2, \gamma_3``, the tightest boundary is where the final
# Schur complement vanishes, namely
# ``\eta_{\max} = \sqrt{\frac{\gamma_1 \gamma_2 \gamma_3}{\gamma_1 + \gamma_3}}``.

# ## Zero-allocation sweep and ForwardDiff sensitivity
#
# We compile all three Schur complements into a single [`CoeffProgram`](@ref) and sweep
# ``\eta`` across the positivity threshold, verifying the boundary against numerical
# eigenvalues from `LinearAlgebra.eigvals`.

prog = compile_eval(schur, [γ1, γ2, γ3, η])
scratch = eval_scratch(Float64, prog)
out = Vector{Float64}(undef, 3)

γ1_v, γ2_v, γ3_v = 1.2, 1.5, 0.8
η_crit = sqrt(γ1_v * γ2_v * γ3_v / (γ1_v + γ3_v))

η_grid = range(0.0, 1.25 * η_crit; length = 150)
d_vals = Matrix{Float64}(undef, length(η_grid), 3)
min_eig = Vector{Float64}(undef, length(η_grid))

for (i, ηv) in enumerate(η_grid)
    evaluate!(out, scratch, prog, (γ1_v, γ2_v, γ3_v, ηv))
    d_vals[i, :] .= out
    K_num = Hermitian(
        [
            ComplexF64(γ1_v)       ηv * cis(0.4)     0.0;
            ηv * cis(-0.4)         ComplexF64(γ2_v)  ηv;
            0.0                    ηv                ComplexF64(γ3_v)
        ]
    )
    min_eig[i] = minimum(eigvals(K_num))
end

# Verify that the sign of ``D_{33}`` tracks complete positivity (``\lambda_{\min}(K) \ge 0``):

@assert all((d_vals[i, 3] >= 0) == (min_eig[i] >= -1.0e-12) for i in eachindex(η_grid))

# Now differentiate the compiled final Schur complement ``D_{33}(\eta)`` with respect to
# ``\eta`` using `ForwardDiff.derivative` (no recompilation required) and cross-check
# against central finite differences:

d3_prog = compile_eval(schur[3], [γ1, γ2, γ3, η])
d3_sens = [
    derivative(
        x -> evaluate_scalar(
            typeof(x),
            d3_prog,
            (oftype(x, γ1_v), oftype(x, γ2_v), oftype(x, γ3_v), x),
        ),
        ηv,
    ) for ηv in η_grid
]

h = 1.0e-6
η_test = 0.5 * η_crit
fd_est = (
    evaluate_scalar(Float64, d3_prog, (γ1_v, γ2_v, γ3_v, η_test + h)) -
        evaluate_scalar(Float64, d3_prog, (γ1_v, γ2_v, γ3_v, η_test - h))
) / (2 * h)
ad_val = derivative(
    x -> evaluate_scalar(
        typeof(x),
        d3_prog,
        (oftype(x, γ1_v), oftype(x, γ2_v), oftype(x, γ3_v), x),
    ),
    η_test,
)
@assert isapprox(ad_val, fd_est; rtol = 1.0e-7)

p1 = plot(
    η_grid,
    d_vals[:, 3];
    label = L"D_{33}(\eta)\;\mathrm{(Schur)}",
    lw = 2.2,
    xlabel = L"\eta",
    ylabel = "Value",
    title = "GKSL Positivity Boundary",
    legend = :bottomleft,
)
plot!(p1, η_grid, min_eig; label = L"\lambda_{\min}(K)", lw = 1.8, ls = :dash)
hline!(p1, [0.0]; color = :black, ls = :dot, lw = 1.0, label = false)
vline!(p1, [η_crit]; color = :red, ls = :dashdot, lw = 1.4, label = L"\eta_{\max}")

p2 = plot(
    η_grid,
    d3_sens;
    label = L"\partial D_{33} / \partial \eta\;\mathrm{(ForwardDiff)}",
    lw = 2.2,
    xlabel = L"\eta",
    ylabel = "Sensitivity",
    title = "Exact AD Sensitivity",
    legend = :bottomleft,
)
vline!(p2, [η_crit]; color = :red, ls = :dashdot, lw = 1.4, label = L"\eta_{\max}")

plot(p1, p2; layout = (1, 2), size = (860, 360), margin = 5Plots.mm)
