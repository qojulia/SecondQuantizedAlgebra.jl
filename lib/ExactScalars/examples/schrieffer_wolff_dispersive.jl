# # Dispersive Schrieffer–Wolff Expansion
#
# In circuit QED, a qubit coupled to a single resonator mode is described in each
# excitation manifold ``n`` by a ``2 \times 2`` Jaynes–Cummings block. In the dispersive
# regime ``g \ll \Delta``, expanding the dressed spectrum in powers of ``g`` yields the
# dispersive shift ``\chi = g^2/\Delta`` at second order and the Kerr nonlinearity at
# fourth order.
#
# In this example we derive the exact resolvent, partial-fraction poles, and 4th-order
# dispersive expansion using `ExactScalars.jl`, then compile the symbolic curves for
# fast numerical comparison against the exact dressed eigenvalues.

# ## Exact block Hamiltonian and characteristic polynomial
#
# Working in the ``n``-photon manifold spanned by ``\{|e, n\rangle, |g, n+1\rangle\}``
# with bare detuning ``\Delta = \omega_q - \omega_r`` and coupling ``g_n = g\sqrt{n+1}``,
# the traceless interaction-frame block is
#
# ```math
# H_n = \begin{pmatrix}
#   \Delta/2 & g\sqrt{n+1} \\
#   g\sqrt{n+1} & -\Delta/2
# \end{pmatrix}.
# ```

using ExactScalars
using ExactScalars: charpoly, compile_eval, eval_scratch,
    order_bounds, truncate_order, mul_truncated
using LaTeXStrings
using Plots
using Symbolics: @variables

@variables g Δ ω

function jc_block(n::Int)
    gn = ExactScalar(g) * sqrt(ExactScalar(n + 1))
    return ExactScalar[ExactScalar(Δ) / 2 gn; gn -ExactScalar(Δ) / 2]
end

H0 = jc_block(0)
H1 = jc_block(1)
charpoly(H1, ω)

# Notice how `sqrt(ExactScalar(2))` squared automatically simplifies to the exact integer
# `2` inside the characteristic polynomial.

# ## Resolvent and partial fractions
#
# The Green-function diagonal entry ``G_{ee}(\omega) = [(\omega I - H_1)^{-1}]_{11}`` is a
# rational function whose poles lie at the dressed energies ``\pm \Omega_1 / 2`` with
# ``\Omega_1 = \sqrt{\Delta^2 + 8 g^2}``. Using exact linear solves (`\`) and
# [`partial_fractions`](@ref), we inspect its exact pole structure in ``\omega`` at fixed
# ``\Omega``:

@variables Ω
M = ExactScalar[ω - ExactScalar(Δ) / 2 -ExactScalar(g) * sqrt(ExactScalar(2)); -ExactScalar(g) * sqrt(ExactScalar(2)) ω + ExactScalar(Δ) / 2]
R = M \ ExactScalar[1, 0]
G_ee = R[1]

# Introducing the dispersion relation ``\Omega^2 = \Delta^2 + 8g^2`` lets us split
# ``(\omega^2 - \Omega^2 / 4)^{-1}`` into its two dressed-state poles:

G_dressed = ExactScalar(ω + Δ / 2) / ExactScalar(ω - Ω / 2) / ExactScalar(ω + Ω / 2)
poles = partial_fractions(G_dressed, ω)

# We verify that summing the partial fractions reproduces `G_dressed` identically:

@assert length(poles) == 2 && sum(poles) == G_dressed
sum(poles) == G_dressed

# ## Exact perturbative expansion up to 4th order
#
# For positive detuning ``\Delta > 0``, the upper dressed energy in manifold ``n`` is
# ``E_+(n) = \frac{\Delta}{2}\sqrt{1 + 4 (n + 1) (g / \Delta)^2}``.
# Calling [`series`](@ref) expands the square root directly in ``g`` around ``g = 0`` with
# exact rational coefficients:

E_exact(n::Int) = (ExactScalar(Δ) / 2) * sqrt(ExactScalar(1) + ExactScalar(4 * (n + 1)) * ExactScalar(g^2) / ExactScalar(Δ^2))

E_series_6(n::Int) = series(E_exact(n), g, 6)
E_series_6(0)

# Using [`truncate_order`](@ref) and [`order_bounds`](@ref), we slice out the 2nd-order
# dispersive approximation and the 4th-order Kerr-corrected approximation cleanly:

E2(n::Int) = truncate_order(E_series_6(n), g; max = 2)
E4(n::Int) = truncate_order(E_series_6(n), g; max = 4)

order_bounds(E4(1), g), E4(1)

# The photon-number transition frequency ``\omega_{n \to n+1} = E_+(n+1) - E_+(n)``
# exhibits the dispersive shift at ``O(g^2)`` and the self-Kerr nonlinearity at ``O(g^4)``:

shift_0 = E4(0) - ExactScalar(Δ) / 2
shift_1 = E4(1) - ExactScalar(Δ) / 2
kerr_diff = shift_1 - 2 * shift_0

# Squaring a truncated series with [`mul_truncated`](@ref) verifies that ``E_4(1)^2``
# matches ``\frac{1}{4}(\Delta^2 + 8 g^2)`` identically up to ``O(g^4)``:

mul_truncated(E4(1), E4(1), g, 4) == ExactScalar(Δ^2) / 4 + ExactScalar(2 * g^2)

# ## Compiled numerical verification and plot
#
# We compile the exact dressed energy alongside the 2nd- and 4th-order expansions into one
# CSE-deduplicated [`EvalProgram`](@ref) and sweep ``g / \Delta \in [0.01, 0.35]`` with a
# single preallocated scratch buffer.

exprs = [E_exact(1), E2(1), E4(1), E_exact(0), E4(0)]
prog = compile_eval(exprs, [g, Δ])
scratch = eval_scratch(Float64, prog)
out = Vector{Float64}(undef, length(exprs))

Δ_val = 1.0
g_grid = range(0.01, 0.35; length = 120)
e_ex = similar(g_grid)
e_2 = similar(g_grid)
e_4 = similar(g_grid)

for (i, gv) in enumerate(g_grid)
    prog(out, scratch, (gv, Δ_val))
    e_ex[i] = out[1]
    e_2[i] = out[2]
    e_4[i] = out[3]
end

err_2 = abs.(e_2 .- e_ex)
err_4 = abs.(e_4 .- e_ex)

@assert maximum(err_4[g_grid .<= 0.1]) < 1.0e-4

p1 = plot(
    g_grid,
    e_ex;
    label = L"\mathrm{Exact}\;E_+(1)",
    lw = 2.2,
    xlabel = L"g / \Delta",
    ylabel = L"E_+(1) / \Delta",
    title = "Dressed Energy (n = 1)",
    legend = :topleft,
)
plot!(p1, g_grid, e_2; label = L"O(g^2)\;\mathrm{dispersive}", lw = 1.8, ls = :dash)
plot!(p1, g_grid, e_4; label = L"O(g^4)\;\mathrm{Kerr}", lw = 1.8, ls = :dot)

p2 = plot(
    g_grid,
    err_2;
    yscale = :log10,
    xscale = :log10,
    label = L"|E^{(2)} - E_{\mathrm{exact}}|",
    lw = 2.0,
    xlabel = L"g / \Delta",
    ylabel = "Absolute error",
    title = "Truncation Error Scaling",
    legend = :topleft,
)
plot!(p2, g_grid, err_4; label = L"|E^{(4)} - E_{\mathrm{exact}}|", lw = 2.0, ls = :dash)

plot(p1, p2; layout = (1, 2), size = (860, 360), margin = 5Plots.mm)
