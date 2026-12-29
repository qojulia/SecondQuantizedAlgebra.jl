using ExactScalars: AlgebraicRelation, ExactScalar, EvalProgram, FrequencyTerm,
    ParamRelation, compile_eval, complete_relations, eval_scratch, evaluate, evaluate!,
    evaluate, expim, exponential_form, frequency_terms, harmonic, harmonics,
    mul_truncated, order_bounds, reduce_relations, secular, series, to_cnum, to_num,
    truncate_order
using Symbolics: Num, @variables
using Test

# Minimal ForwardDiff-like dual number to verify generic AD execution without adding a test dep.
struct TinyDual{T <: Real} <: Real
    val::T
    der::T
end
Base.zero(::Type{TinyDual{T}}) where {T} = TinyDual(zero(T), zero(T))
Base.one(::Type{TinyDual{T}}) where {T} = TinyDual(one(T), zero(T))
Base.convert(::Type{TinyDual{T}}, x::Real) where {T} = TinyDual(convert(T, x), zero(T))
Base.convert(::Type{TinyDual{T}}, x::TinyDual{T}) where {T} = x
Base.promote_rule(::Type{TinyDual{T}}, ::Type{S}) where {T <: Real, S <: Real} = TinyDual{promote_type(T, S)}
Base.:+(a::TinyDual, b::TinyDual) = TinyDual(a.val + b.val, a.der + b.der)
Base.:-(a::TinyDual, b::TinyDual) = TinyDual(a.val - b.val, a.der - b.der)
Base.:-(a::TinyDual) = TinyDual(-a.val, -a.der)
Base.:*(a::TinyDual, b::TinyDual) = TinyDual(a.val * b.val, a.val * b.der + a.der * b.val)
Base.:/(a::TinyDual, b::TinyDual) = TinyDual(a.val / b.val, (a.der * b.val - a.val * b.der) / (b.val * b.val))
Base.:^(a::TinyDual, n::Integer) = n == 0 ? one(a) : TinyDual(a.val^n, n * a.val^(n - 1) * a.der)
Base.sqrt(a::TinyDual) = (s = sqrt(a.val); TinyDual(s, a.der / (2 * s)))
Base.sin(a::TinyDual) = TinyDual(sin(a.val), cos(a.val) * a.der)
Base.cos(a::TinyDual) = TinyDual(cos(a.val), -sin(a.val) * a.der)
Base.sincos(a::TinyDual) = (sin(a), cos(a))
Base.exp(a::TinyDual) = (e = exp(a.val); TinyDual(e, e * a.der))
Base.iszero(a::TinyDual) = iszero(a.val) && iszero(a.der)

@testset "Stage 6 frontier features" begin
    @testset "Weighted multi-parameter perturbation & mul_truncated" begin
        @variables g::Real κ::Real Δ::Real
        c = to_cnum(1 + g + g^2 + κ + g * κ + κ^2 + g^3)
        # g has weight 1, κ has weight 2: orders are 0, 1, 2, 2, 3, 4, 3
        w = (g => 1, κ => 2)
        @test order_bounds(c, w) == (0 // 1, 4 // 1)
        @test order_bounds(ExactScalar(5), w) == (0 // 1, 0 // 1)
        @test_throws ArgumentError order_bounds(ExactScalar(0), w)

        @test isequal(truncate_order(c, w; max = 2), to_cnum(1 + g + g^2 + κ))
        @test isequal(truncate_order(c, w; min = 2, max = 3), to_cnum(g^2 + κ + g * κ + g^3))
        @test isequal(truncate_order(c, w; min = 5), ExactScalar(0))

        # RatFunc with homogeneous denominator (independent of weighted vars, or pure power)
        rf = c / to_cnum(Δ)
        @test order_bounds(rf, w) == (0 // 1, 4 // 1)
        @test isequal(truncate_order(rf, w; max = 2), to_cnum(1 + g + g^2 + κ) / to_cnum(Δ))

        rf_homogeneous = to_cnum(g + g^2 + κ) / to_cnum(g)
        @test order_bounds(rf_homogeneous, w) == (0 // 1, 1 // 1)
        @test isequal(truncate_order(rf_homogeneous, w; max = 0), ExactScalar(1))

        # Inhomogeneous weighted denominator must throw
        @test_throws ArgumentError order_bounds(inv(to_cnum(Δ + g)), w)
        @test_throws ArgumentError truncate_order(inv(to_cnum(Δ + g)), w; max = 2)

        # mul_truncated matches exact truncated product
        a = to_cnum(1 + g + 2 * g^2 + 3 * κ + g * κ)
        b = to_cnum(2 - g + κ + g^2)
        for max_w in (0, 1, 2, 3, 4)
            @test isequal(mul_truncated(a, b, w, max_w), truncate_order(a * b, w; max = max_w))
        end
        # Rational weights
        w_half = Dict(g => 1 // 2, κ => 1)
        @test order_bounds(to_cnum(g + κ + g * κ), w_half) == (1 // 2, 3 // 2)
        @test isequal(mul_truncated(a, b, w_half, 3 // 2), truncate_order(a * b, w_half; max = 3 // 2))
    end

    @testset "Exact scalar series (Taylor, Laurent, Puiseux, phases)" begin
        @variables g::Real Δ::Real ω::Real φ::Real
        # Geometric RatFunc expansion: 1 / (Δ + g) = ∑ (-1)^k g^k / Δ^(k+1)
        rf = inv(to_cnum(Δ + g))
        s4 = series(rf, g, 4)
        expected = to_cnum(1 / Δ - g / Δ^2 + g^2 / Δ^3 - g^3 / Δ^4 + g^4 / Δ^5)
        @test isequal(s4, expected)

        # Multi-factor denominator with multiplicity: 1 / ((Δ + g)^2 * (ω - g))
        rf2 = inv(to_cnum(Δ + g)^2 * to_cnum(ω - g))
        s3 = series(rf2, g, 3)
        # Verify (s3 * (Δ + g)^2 * (ω - g)) == 1 + O(g^4)
        prod_check = truncate_order(s3 * to_cnum(Δ + g)^2 * to_cnum(ω - g), g => 1; max = 3)
        @test isequal(prod_check, ExactScalar(1))

        # Laurent series with pole at g = 0: 1 / (g * (Δ + g))
        rf_pole = inv(to_cnum(g) * to_cnum(Δ + g))
        sp = series(rf_pole, g, 2)
        @test isequal(sp, to_cnum(1 / (g * Δ) - 1 / Δ^2 + g / Δ^3 - g^2 / Δ^4))
        @test isequal(series(rf_pole, g, 2; min_order = 0), to_cnum(-1 / Δ^2 + g / Δ^3 - g^2 / Δ^4))

        # Dressed-state square root: sqrt(1 + 4g^2) = 1 + 2g^2 - 2g^4 + 4g^6
        sq = sqrt(to_cnum(1 + 4 * g^2))
        @test isequal(series(sq, g, 6), to_cnum(1 + 2 * g^2 - 2 * g^4 + 4 * g^6))
        # Verify square matches 1 + 4g^2 through O(g^6)
        s_sq = series(sq, g, 6)
        @test isequal(mul_truncated(s_sq, s_sq, g => 1, 6), to_cnum(1 + 4 * g^2))

        # Fractional power with symbolic leading factor: (1 + g)^(1//3)
        cbrt_s = series(to_cnum(1 + g)^(1 // 3), g, 3)
        @test isequal(
            cbrt_s,
            ExactScalar(1) + ExactScalar(1 // 3) * to_cnum(g) - ExactScalar(1 // 9) * to_cnum(g^2) +
                ExactScalar(5 // 81) * to_cnum(g^3),
        )

        # Phase expansion: expim(φ + g * ω) = expim(φ) * (1 + i g ω - g^2 ω^2 / 2 - i g^3 ω^3 / 6)
        ph_s = series(expim(φ + g * ω), g, 3)
        expected_ph = expim(φ) * (
            ExactScalar(1) + ExactScalar(im) * to_cnum(g * ω) - ExactScalar(1 // 2) * to_cnum(g^2 * ω^2) -
                ExactScalar(im // 6) * to_cnum(g^3 * ω^3)
        )
        @test isequal(ph_s, expected_ph)

        # Trigonometric and hyperbolic series stay real
        @test isequal(series(to_cnum(cos(g)), g, 4), to_cnum(1 - g^2 / 2 + g^4 / 24))
        @test isequal(series(to_cnum(sin(g)), g, 5), to_cnum(g - g^3 / 6 + g^5 / 120))
        @test isequal(series(to_cnum(cosh(g)), g, 4), to_cnum(1 + g^2 / 2 + g^4 / 24))
        @test isequal(series(to_cnum(sinh(g)), g, 5), to_cnum(g + g^3 / 6 + g^5 / 120))
        @test isequal(series(to_cnum(exp(g)), g, 4), to_cnum(1 + g + g^2 / 2 + g^3 / 6 + g^4 / 24))
        @test isequal(series(to_cnum(log(1 + g)), g, 4), to_cnum(g - g^2 / 2 + g^3 / 3 - g^4 / 4))
    end

    @testset "Scalar Fourier decomposition & multi-tone harmonics" begin
        @variables ω1::Real ω2::Real ω3::Real t::Real φ::Real g::Real Δ::Real
        # frequency_terms extracts linear rates without Symbolics.derivative
        c = to_cnum(g) * cos(ω1 * t + φ) + to_cnum(Δ) * expim(2 * ω1 * t)
        fts = frequency_terms(c, t)
        @test length(fts) == 3
        recon = sum(ft.amplitude * expim(ft.frequency * t) for ft in fts)
        @test isequal(recon, exponential_form(c))

        # Single-tone harmonics & secular
        hs = harmonics(c, ω1, t)
        @test isequal(hs[1], ExactScalar(1 // 2) * to_cnum(g) * expim(φ))
        @test isequal(hs[-1], ExactScalar(1 // 2) * to_cnum(g) * expim(-φ))
        @test isequal(hs[2], to_cnum(Δ))
        @test iszero(secular(c, ω1, t))
        @test isequal(secular(exponential_form(to_cnum(cos(ω1 * t)^2)), ω1, t), ExactScalar(1 // 2))

        # Multi-tone Floquet: cos(ω1*t) * cos(ω2*t) + g * expim((2ω1 - 3ω2)*t + φ)
        mt = to_cnum(cos(ω1 * t) * cos(ω2 * t)) + to_cnum(g) * expim((2 * ω1 - 3 * ω2) * t + φ)
        mhs = harmonics(mt, (ω1, ω2), t)
        @test isequal(mhs[(1, 1)], ExactScalar(1 // 4))
        @test isequal(mhs[(1, -1)], ExactScalar(1 // 4))
        @test isequal(mhs[(-1, 1)], ExactScalar(1 // 4))
        @test isequal(mhs[(-1, -1)], ExactScalar(1 // 4))
        @test isequal(mhs[(2, -3)], to_cnum(g) * expim(φ))
        @test iszero(secular(mt, (ω1, ω2), t))

        # Multi-tone secular picks up beat resonances matching (0, 0)
        mt_sec = ExactScalar(3) + expim((ω1 - ω2) * t) * expim((ω2 - ω1) * t) + cos(ω1 * t)
        @test isequal(secular(mt_sec, (ω1, ω2), t), ExactScalar(4))
        @test isequal(harmonic(mt, (ω1, ω2), t, (2, -3)), to_cnum(g) * expim(φ))

        # Linearly combined frequency basis: (ω1 + ω2, ω1 - ω2)
        combo = expim(2 * ω1 * t) + expim(2 * ω2 * t)
        chs = harmonics(combo, (ω1 + ω2, ω1 - ω2), t)
        @test isequal(chs[(1, 1)], ExactScalar(1))
        @test isequal(chs[(1, -1)], ExactScalar(1))

        # Refusal contracts: dependent bases, incommensurate tones, nonlinear phase
        @test_throws ArgumentError harmonics(expim(ω1 * t), (ω1, 2 * ω1), t)
        @test_throws ArgumentError harmonics(expim(ω3 * t), (ω1, ω2), t)
        @test_throws ArgumentError harmonics(expim(ω1 * t / 2), (ω1, ω2), t)
        @test_throws ArgumentError frequency_terms(expim(ω1 * t^2), t)
        @test_throws ArgumentError frequency_terms(to_cnum(t) * expim(ω1 * t), t)
    end

    @testset "AlgebraicRelation, bounded completion & hyperbolic exponential_form" begin
        @variables u::Complex v::Complex α::Complex β::Complex Ω::Real Δ::Real g::Real r::Real s::Real

        # Bogoliubov identity: |u|^2 - |v|^2 = 1
        bog = AlgebraicRelation(u * conj(u) - v * conj(v), 1)
        expr_bog = to_cnum((u * conj(u) - v * conj(v))^3 - 1)
        @test iszero(reduce_relations(expr_bog, bog; gated = false))
        @test iszero(reduce_relations(to_cnum(u * conj(u) - v * conj(v) - 1), AlgebraicRelation[bog]))

        # SU(2) unitarity: |α|^2 + |β|^2 = 1
        su2 = AlgebraicRelation(α * conj(α) + β * conj(β), 1)
        expr_su2 = to_cnum((α * conj(α))^2 + 2 * α * conj(α) * β * conj(β) + (β * conj(β))^2)
        @test isequal(reduce_relations(expr_su2, su2), ExactScalar(1))

        # Dressed-state dispersion: Ω^2 = Δ^2 + 4g^2
        disp = AlgebraicRelation(Ω^2, Δ^2 + 4 * g^2)
        @test iszero(reduce_relations(to_cnum((Ω^2 - Δ^2)^2 - 16 * g^4), disp; gated = false))

        # Coupled completion: x*y - 1 = 0 and y*z - 1 = 0 => S-poly produces x - z = 0!
        @variables x::Real y::Real z::Real
        r1 = AlgebraicRelation(x * y, 1)
        r2 = AlgebraicRelation(y * z, 1)
        basis = complete_relations(AlgebraicRelation[r1, r2])
        @test length(basis) == 2
        @test iszero(reduce_relations(to_cnum(x - z), basis; gated = false))
        @test iszero(reduce_relations(to_cnum(x^2 - z^2), AlgebraicRelation[r1, r2]; gated = false))

        # ParamRelation conversion
        @variables θ::Real
        pr = ParamRelation(cos(θ), sin(θ), -1)
        ar = AlgebraicRelation(pr)
        @test isequal(reduce_relations(to_cnum(cos(θ)^2 + sin(θ)^2), ar), ExactScalar(1))

        # RatFunc numerator reduction
        rf_disp = to_cnum(Ω^2 - Δ^2 - 4 * g^2) / to_cnum(Δ + g)
        @test iszero(reduce_relations(rf_disp, disp))

        # Opt-in hyperbolic exponential_form
        @test !isequal(exponential_form(to_cnum(cosh(r))), exponential_form(to_cnum(cosh(r)); hyperbolic = true))
        @test iszero(exponential_form(to_cnum(cosh(r)^2 - sinh(r)^2 - 1); hyperbolic = true))
        @test iszero(exponential_form(to_cnum(cosh(2 * r) - (2 * cosh(r)^2 - 1)); hyperbolic = true))
        @test iszero(exponential_form(to_cnum(sinh(2 * r) - 2 * sinh(r) * cosh(r)); hyperbolic = true))
        @test iszero(
            exponential_form(
                to_cnum(cosh(r + s) - (cosh(r) * cosh(s) + sinh(r) * sinh(s)));
                hyperbolic = true,
            ),
        )
    end

    @testset "Zero-JIT CSE staged numeric evaluator (EvalProgram)" begin
        @variables g::Real Δ::Real ω::Real t::Real
        # Shared denominator (Δ - ω) and shared phase expim(ω*t) across a batch
        d = to_cnum(Δ - ω)
        c1 = to_cnum(g) * expim(ω * t) / d
        c2 = to_cnum(g^2) * expim(-ω * t) / d^2 + sqrt(ExactScalar(2)) * to_cnum(g) / d
        c3 = ExactScalar(1 // 3 + 2im // 5) * to_cnum(cos(ω * t)) + to_cnum(π) * to_cnum(g)
        coeffs = ExactScalar[c1, c2, c3]
        vars = Num[g, Δ, ω, t]

        prog = compile_eval(coeffs, vars)
        @test prog isa EvalProgram
        @test prog.ninputs == 4
        @test length(prog.outputs) == 3

        # CSE verification: compiling 2 identical copies should NOT grow nregs
        prog_dup = compile_eval(ExactScalar[c1, c1, c1], vars)
        prog_one = compile_eval(c1, vars)
        @test prog_dup.nregs == prog_one.nregs

        # ComplexF64 accuracy vs evaluate
        vals = (0.35, 2.4, 1.1, 0.7)
        env = Dict(g => vals[1], Δ => vals[2], ω => vals[3], t => vals[4])
        ref = ComplexF64[evaluate(ComplexF64, c, env) for c in coeffs]
        out = Vector{ComplexF64}(undef, 3)
        scratch = eval_scratch(ComplexF64, prog)
        evaluate!(out, scratch, prog, vals)
        @test out ≈ ref atol = 1.0e-14

        # Zero allocations on steady-state evaluate! and callable prog with preallocated scratch
        measure_alloc(f::F, a, b) where {F} = (f(a, b); @allocated f(a, b))
        measure_alloc(f::F, a, b, c) where {F} = (f(a, b, c); @allocated f(a, b, c))
        measure_alloc(f::F, a, b, c, d) where {F} = (f(a, b, c, d); @allocated f(a, b, c, d))
        @test measure_alloc(evaluate!, out, scratch, prog, vals) == 0
        prog(out, scratch, vals)
        @test out ≈ ref atol = 1.0e-14
        @test measure_alloc(prog, out, scratch, vals) == 0
        @test @inferred(prog(ComplexF64, vals)) ≈ ref atol = 1.0e-14

        # Single-output callable EvalProgram returns scalar T with 0 allocations
        sbuf = eval_scratch(ComplexF64, prog_one)
        sval = @inferred prog_one(sbuf, vals)
        @test sval ≈ ref[1] atol = 1.0e-14
        @test measure_alloc(prog_one, sbuf, vals) == 0
        @test @inferred(prog_one(ComplexF64, vals)) ≈ ref[1] atol = 1.0e-14

        # BigFloat full precision (including π and √2)
        bvals = (BigFloat("0.35"), BigFloat("2.4"), BigFloat("1.1"), BigFloat("0.7"))
        bout = evaluate(Complex{BigFloat}, prog, bvals)
        b_expected_3 = Complex{BigFloat}(1 // 3, 2 // 5) * cos(bvals[3] * bvals[4]) +
            BigFloat(pi) * bvals[1]
        @test abs(bout[3] - b_expected_3) < BigFloat("1e-70")
        b_expected_1 = bvals[1] * complex(cos(bvals[3] * bvals[4]), sin(bvals[3] * bvals[4])) /
            (bvals[2] - bvals[3])
        @test abs(bout[1] - b_expected_1) < BigFloat("1e-70")

        # ForwardDiff-like Dual number AD propagation (derivative w.r.t. g)
        prog_real = compile_eval(to_cnum(g^2 / (Δ - ω) + sqrt(ExactScalar(2)) * g), Num[g, Δ, ω])
        d_res = evaluate(
            TinyDual{Float64}, prog_real,
            (TinyDual(0.35, 1.0), TinyDual(2.4, 0.0), TinyDual(1.1, 0.0)),
        )
        @test d_res.val ≈ 0.35^2 / (2.4 - 1.1) + sqrt(2.0) * 0.35 atol = 1.0e-14
        @test d_res.der ≈ 2 * 0.35 / (2.4 - 1.1) + sqrt(2.0) atol = 1.0e-14

        # Complex Dual propagation through expim(ω*t) w.r.t. t
        prog_ph = compile_eval(expim(ω * t), Num[ω, t])
        cd_res = evaluate(
            Complex{TinyDual{Float64}}, prog_ph,
            (Complex(TinyDual(2.0, 0.0)), Complex(TinyDual(0.5, 1.0))),
        )
        # d/dt exp(i ω t) = i ω exp(i ω t)
        expected_val = cis(2.0 * 0.5)
        expected_der = im * 2.0 * expected_val
        @test Complex(real(cd_res).val, imag(cd_res).val) ≈ expected_val atol = 1.0e-14
        @test Complex(real(cd_res).der, imag(cd_res).der) ≈ expected_der atol = 1.0e-14

        # Distinct symbolic callable atoms (like IndexedVariable g(i), Δ(i)) must never collide in atom_less
        @variables f1(..) f2(..) idx::Int
        cg = to_cnum(f1(idx))
        cd = to_cnum(f2(idx))
        @test !isequal(cg, cd)
        @test isequal((cg^2 / cd) * cd, cg^2)
    end
end
