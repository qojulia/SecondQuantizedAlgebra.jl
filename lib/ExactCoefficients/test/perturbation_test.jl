using ExactCoefficients
using ExactCoefficients: Coeff, ExactComplex, coeff, max_exponent, min_exponent,
    poly_terms, scalar_value, sector, to_cnum, truncate_exponent, variables
using SymbolicUtils: substitute
using Symbolics: @variables
using Test

@testset "Perturbation API, Exact Radicals, Ordering & AD-Safe scalar_value" begin
    @testset "Exact sqrt and rational powers on Coeff" begin
        @variables N
        c2 = Coeff(2)
        s2 = sqrt(c2)
        @test isequal(s2 * s2, c2)
        @test isequal(inv(s2) * inv(s2), Coeff(1 // 2))
        @test isequal(sqrt(Coeff(2) * Coeff(N))^2, Coeff(2) * Coeff(N))
        @test isequal(Coeff(N)^(1 // 2) * Coeff(N)^(-1 // 2), one(Coeff))
        @test isequal(sqrt(Coeff(-4)), Coeff(2im))
    end

    @testset "AD-safe scalar_value" begin
        @variables N g
        @test scalar_value(Float64, ExactComplex(3 // 4, 0 // 1)) === 0.75
        @test scalar_value(ComplexF64, ExactComplex(1 // 2, -3 // 4)) === 0.5 - 0.75im
        @test scalar_value(BigFloat, sqrt(Coeff(2))) ≈ sqrt(BigFloat(2))
        @test scalar_value(BigFloat, sqrt(Coeff(2))) isa BigFloat
        @test scalar_value(Complex{BigFloat}, im * sqrt(Coeff(6)) / 2) ≈
            im * sqrt(BigFloat(6)) / 2
        @test_throws InexactError scalar_value(Float64, Coeff(1 + im))

        expr = (Coeff(N) + 2) * Coeff(g)^2 / sqrt(Coeff(2))
        env = Dict(N => BigFloat(3), g => BigFloat(0.5))
        val = scalar_value(BigFloat, expr, env)
        @test val isa BigFloat
        @test val ≈ (BigFloat(5) * BigFloat(0.25)) / sqrt(BigFloat(2))
    end

    @testset "Deterministic isless ordering" begin
        @variables g Δ
        vals = Coeff[Coeff(g^2), Coeff(1), Coeff(g), Coeff(0), Coeff(-1 // 2), Coeff(Δ)]
        sorted = sort(vals)
        @test issorted(sorted)
        @test sorted == sort(reverse(vals))
    end

    @testset "variables, poly_terms, exponents, truncate_exponent, sector, coeff" begin
        @variables N g γ d ε
        p = (Coeff(N)^2 - 1) * Coeff(g)^2 + Coeff(N) * Coeff(g) * Coeff(γ) +
            Coeff(N)^(-1) * Coeff(γ)^2

        @test length(variables(p)) == 3
        @test length(poly_terms(p)) == 4
        @test isequal(sum(poly_terms(p)), p)

        # Large-N power counting and truncation
        @test max_exponent(p, N) == 2 // 1
        @test min_exponent(p, N) == -1 // 1
        @test isequal(truncate_exponent(p, N; min = 1), Coeff(N)^2 * Coeff(g)^2 + Coeff(N) * Coeff(g) * Coeff(γ))
        @test isequal(truncate_exponent(p, N; min = 2), Coeff(N)^2 * Coeff(g)^2)
        @test isequal(truncate_exponent(p, g; max = 1), Coeff(N) * Coeff(g) * Coeff(γ) + Coeff(N)^(-1) * Coeff(γ)^2)

        # Sector & coeff extraction (with and without explicit coupling var set)
        @test isequal(sector(p, g^2), (Coeff(N)^2 - 1) * Coeff(g)^2)
        @test isequal(coeff(p, g^2), Coeff(N)^2 - 1)
        @test isequal(sector(p, g * γ), Coeff(N) * Coeff(g) * Coeff(γ))
        @test isequal(coeff(p, g * γ), Coeff(N))

        q = Coeff(g)^2 + Coeff(g)^2 * Coeff(γ) + Coeff(γ)
        @test isequal(coeff(q, g^2), Coeff(1) + Coeff(γ))
        @test isequal(coeff(q, g^2; vars = (g, γ)), one(Coeff))
        @test isequal(sector(q, g^2; vars = (g, γ)), Coeff(g)^2)
        @test isequal(sector(q, g^2 * γ; vars = (g, γ)), Coeff(g)^2 * Coeff(γ))
        @test isequal(sector(q, γ; vars = (g, γ)), Coeff(γ))
        @test isequal(
            sector(q, g^2; vars = (g, γ)) +
                sector(q, g^2 * γ; vars = (g, γ)) +
                sector(q, γ; vars = (g, γ)),
            q,
        )

        # Pair-based substitute convenience (including Coeff keys and d => 4 - 2ε)
        @test isequal(substitute(Coeff(d)^2 - Coeff(d), d => 4 - 2 * ε), Coeff(12) - 14 * Coeff(ε) + 4 * Coeff(ε)^2)
        @test isequal(substitute(Coeff(N)^2 - 1, Coeff(N) => 3), Coeff(8))
        @test isequal(Coeff(g) // 2, Coeff(g) / 2)
        @test isequal(2 // Coeff(g), 2 / Coeff(g))
        @test isequal(expim(Coeff(g) * Coeff(ε)) * expim(-Coeff(g) * Coeff(ε)), one(Coeff))
    end

    @testset "Tier 0 soundness, ordering & evaluation regressions" begin
        @variables x::Real y::Real θ::Real z::Number g::Real Δ::Real

        # 1. Negative BigExactComplex half-integer power signs
        big_neg = Coeff(-big(4)^40)
        @test isequal(big_neg^(3 // 2), Coeff(-big(8)^40 * im))
        @test isequal(big_neg^(-1 // 2), Coeff(-im // big(2)^40))
        @test isequal(big_neg^(1 // 2), Coeff(big(2)^40 * im))

        # 2. Unsound branch-cut distribution and silent float demotion
        sq_root = (Coeff(x)^2)^(1 // 2)
        @test !isequal(sq_root, Coeff(x))
        prod_root = (Coeff(x) * Coeff(y))^(1 // 2)
        @test !isequal(prod_root, Coeff(x)^(1 // 2) * Coeff(y)^(1 // 2))
        s_im = sqrt(Coeff(im))
        @test !(s_im.tail isa ExactCoefficients.Native)
        c_neg8 = Coeff(-8)^(1 // 3)
        @test !(c_neg8.tail isa ExactCoefficients.Native)
        # Positive prime radical + single bare variable still distributes cleanly
        @test isequal(sqrt(Coeff(2) * Coeff(x))^2, Coeff(2) * Coeff(x))

        # 3. Strict weak ordering on Base.isless (cross-tier, floats, NaN)
        @test isequal(Coeff(1), Coeff(1.0))
        @test !isless(Coeff(1), Coeff(1.0))
        @test !isless(Coeff(1.0), Coeff(1))
        @test isless(Coeff(1.0), Coeff(2))
        @test !isless(Coeff(2), Coeff(1.0))
        @test isless(Coeff(1.0), Coeff(NaN))
        @test !isless(Coeff(NaN), Coeff(1.0))
        @test !isless(Coeff(NaN), Coeff(NaN))
        mixed = Coeff[
            Coeff(NaN), Coeff(2), Coeff(1.0), Coeff(1), Coeff(big(2)^100),
            Coeff(2.0^100), Coeff(x), Coeff(y), Coeff(x * y), to_cnum(exp(g)),
        ]
        s_mixed = sort(mixed)
        @test issorted(s_mixed)
        # Antisymmetry and transitivity across all pairs/triples
        for a in mixed, b in mixed
            @test !(isless(a, b) && isless(b, a))
            if isequal(a, b)
                @test !isless(a, b) && !isless(b, a)
            end
        end

        # 4. AD-safe & exact scalar_value (huge rationals, compound Poly atoms, Raw, Symbol keys)
        huge_one = Coeff((big(3)^400 + 1) // big(3)^400)
        @test scalar_value(Float64, huge_one) === 1.0
        @test scalar_value(Float64, Coeff(big(3)^400 // (2 * big(3)^400))) === 0.5
        @test scalar_value(ComplexF64, expim(θ) + to_cnum(cos(θ)), Dict(θ => 0.5)) ≈
            cis(0.5) + cos(0.5)
        @test scalar_value(ComplexF64, to_cnum(conj(z)) + 1, Dict(z => 1.0 + 2.0im)) ≈ 2.0 - 2.0im
        @test scalar_value(BigFloat, to_cnum(exp(g) / (g + 1)), Dict(g => BigFloat(2))) ≈
            exp(BigFloat(2)) / BigFloat(3)
        @test scalar_value(Float64, Coeff(g)^2 + Coeff(Δ), Dict(:g => 3.0, :Δ => 1.5)) === 10.5
    end
end
