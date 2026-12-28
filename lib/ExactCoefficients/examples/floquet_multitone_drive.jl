# # Bichromatic Floquet Drive
#
# Driven superconducting qubits and trapped ions are frequently modulated by two
# incommensurate tones at frequencies ``\omega_1`` and ``\omega_2``. Moving into a
# rotating frame at ``\omega_1`` leaves a static resonant drive alongside counter-rotating
# and cross-tone sidebands.
#
# In this example we construct the rotating-frame drive amplitude using [`expim`](@ref)
# and [`exponential_form`](@ref), extract every multi-tone Fourier harmonic with
# [`harmonics`](@ref) and [`secular`](@ref), compute the leading second-order
# Bloch–Siegert frequency shift from the counter-rotating components, and compare the
# exact time-domain drive against its secular and sideband approximations.

# ## Rotating-frame drive amplitude
#
# Consider a two-level system with bare transition frequency ``\omega_0`` driven by a
# bichromatic field
#
# ```math
# f(t) = \Omega_1 \cos(\omega_1 t + \phi) + \Omega_2 \cos(\omega_2 t).
# ```
#
# Transforming the raising operator ``\sigma_+ \mapsto \sigma_+ e^{i\omega_1 t}``
# multiplies ``f(t)`` by ``e^{i\omega_1 t}``. Writing the cosines in exact phase form keeps
# every frequency combination canonical:

using ExactCoefficients
using ExactCoefficients: exponential_form, frequency_terms, harmonic,
    compile_eval, eval_scratch, evaluate!
using LaTeXStrings
using Plots
using Symbolics: @variables

@variables ω1 ω2 Ω1 Ω2 φ t

drive_lab = exponential_form(Ω1 * cos(ω1 * t + φ) + Ω2 * cos(ω2 * t))
drive_rot = expim(ω1 * t) * drive_lab

# Calling [`frequency_terms`](@ref) separates each linear-in-`t` frequency from any
# static phase offset (such as ``e^{\pm i\phi}``), which is absorbed into the amplitude:

fterms = frequency_terms(drive_rot, t)

# ## Multi-tone harmonic decomposition
#
# With linearly independent base frequencies ``(\omega_1, \omega_2)``, [`harmonics`](@ref)
# indexes every Fourier component by its integer harmonic pair ``(n_1, n_2)``:

H_modes = harmonics(drive_rot, (ω1, ω2), t)

# The rotating-wave (secular) amplitude is the ``(0, 0)`` mode returned by [`secular`](@ref):

H_rwa = secular(drive_rot, (ω1, ω2), t)

# Every remaining mode ``(n_1, n_2) \neq (0, 0)`` drives a fast oscillation at frequency
# ``\omega_{n_1, n_2} = n_1 \omega_1 + n_2 \omega_2``. Summing the exact second-order
# Floquet–Magnus / Bloch–Siegert shift
#
# ```math
# \delta_{\mathrm{BS}} = \sum_{(n_1, n_2) \neq (0, 0)}
#   \frac{|h_{n_1, n_2}|^2}{n_1 \omega_1 + n_2 \omega_2}
# ```
#
# produces an exact rational function of ``\omega_1`` and ``\omega_2`` in which the static
# phase ``e^{i\phi}`` cancels identically via ``e^{i\phi} e^{-i\phi} = 1``:

bs_shift = sum(
    (amp * conj(amp)) / (Coeff(n1) * Coeff(ω1) + Coeff(n2) * Coeff(ω2))
        for ((n1, n2), amp) in H_modes if !(n1 == 0 && n2 == 0)
)
bs_shift

# We verify that the phase ``\phi`` dropped out completely:

using ExactCoefficients: depends_on
@assert !depends_on(bs_shift, φ)

# ## Numerical reconstruction and harmonic spectrum
#
# Reconstructing `drive_rot` from `H_modes` must match the original expression identically
# at every instant of time. We compile `drive_rot`, the secular component `H_rwa`, and the
# exact harmonic reconstruction into a single [`CoeffProgram`](@ref):

recon = sum(amp * expim((n1 * ω1 + n2 * ω2) * t) for ((n1, n2), amp) in H_modes)
@assert recon == drive_rot

prog = compile_eval([drive_rot, H_rwa, recon], [ω1, ω2, Ω1, Ω2, φ, t])
scratch = eval_scratch(ComplexF64, prog)
out = Vector{ComplexF64}(undef, 3)

ω1_val, ω2_val = 5.0, 3.2
Ω1_val, Ω2_val = 0.8, 0.45
φ_val = π / 6
ts = range(0.0, 2.5; length = 300)

re_rot = Vector{Float64}(undef, length(ts))
re_rwa = Vector{Float64}(undef, length(ts))
recon_err = Vector{Float64}(undef, length(ts))

for (i, tv) in enumerate(ts)
    evaluate!(out, scratch, prog, (ω1_val, ω2_val, Ω1_val, Ω2_val, φ_val, tv))
    re_rot[i] = real(out[1])
    re_rwa[i] = real(out[2])
    recon_err[i] = abs(out[1] - out[3])
end

@assert maximum(recon_err) < 1.0e-14

# Compute the exact numeric amplitude of each `(n_1, n_2)` mode for the spectrum bar chart:

mode_keys = sort(collect(keys(H_modes)); by = k -> k[1] * ω1_val + k[2] * ω2_val)
mode_freqs = [k[1] * ω1_val + k[2] * ω2_val for k in mode_keys]
mode_amps = [
    abs(
        ExactCoefficients.evaluate(
            ComplexF64,
            H_modes[k],
            Dict(Ω1 => Ω1_val, Ω2 => Ω2_val, φ => φ_val),
        ),
    ) for k in mode_keys
]

p1 = plot(
    ts,
    re_rot;
    label = L"\mathrm{Re}[f_{\mathrm{rot}}(t)]",
    lw = 1.8,
    xlabel = L"t",
    ylabel = "Drive amplitude",
    title = "Rotating-Frame Bichromatic Drive",
    legend = :topright,
)
plot!(p1, ts, re_rwa; label = L"\mathrm{Re}[h_{0,0}]\;\mathrm{(RWA)}", lw = 2.2, ls = :dash)

p2 = bar(
    mode_freqs,
    mode_amps;
    bar_width = 0.7,
    label = L"|h_{n_1, n_2}|",
    xlabel = L"\mathrm{Frequency}\;n_1 \omega_1 + n_2 \omega_2",
    ylabel = "Harmonic magnitude",
    title = "Multi-Tone Sideband Spectrum",
    legend = :topright,
)

plot(p1, p2; layout = (1, 2), size = (860, 360), margin = 5Plots.mm)
