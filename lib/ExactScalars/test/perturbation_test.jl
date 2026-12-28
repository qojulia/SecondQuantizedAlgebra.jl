using ExactScalars
using ExactScalars: ExactScalar, ExactComplex, coeff, evaluate, order_bounds,
    terms, to_cnum, truncate_order, variables
using SymbolicUtils: substitute
using Symbolics: @variables
using Test

@testset "Perturbation API, Exact Radicals, Ordering & AD-Safe evaluate" begin
    @testset "Exact sqrt and rational powers on ExactScalar" begin
        @variables N
        c2 = ExactScalar(2)
        s2 = sqrt(c2)
        @test isequal(s2 * s2, c2)
        @test isequal(inv(s2) * inv(s2), ExactScalar(1 // 2))
        @test isequal(sqrt(ExactScalar(2) * ExactScalar(N))^2, ExactScalar(2) * ExactScalar(N))
        @test isequal(ExactScalar(N)^(1 // 2) * ExactScalar(N)^(-1 // 2), one(ExactScalar))
        @test isequal(sqrt(ExactScalar(-4)), ExactScalar(2im))
    end

    @testset "AD-safe evaluate" begin
        @variables N g
        @test evaluate(Float64, ExactComplex(3 // 4, 0 // 1)) === 0.75
        @test evaluate(ComplexF64, ExactComplex(1 // 2, -3 // 4)) === 0.5 - 0.75im
        @test evaluate(BigFloat, sqrt(ExactScalar(2))) ≈ sqrt(BigFloat(2))
        @test evaluate(BigFloat, sqrt(ExactScalar(2))) isa BigFloat
        @test evaluate(Complex{BigFloat}, im * sqrt(ExactScalar(6)) / 2) ≈
            im * sqrt(BigFloat(6)) / 2
        @test_throws InexactError evaluate(Float64, ExactScalar(1 + im))

        expr = (ExactScalar(N) + 2) * ExactScalar(g)^2 / sqrt(ExactScalar(2))
        env = Dict(N => BigFloat(3), g => BigFloat(0.5))
        val = evaluate(BigFloat, expr, env)
        @test val isa BigFloat
        @test val ≈ (BigFloat(5) * BigFloat(0.25)) / sqrt(BigFloat(2))
    end

    @testset "Deterministic isless ordering" begin
        @variables g Δ
        vals = ExactScalar[ExactScalar(g^2), ExactScalar(1), ExactScalar(g), ExactScalar(0), ExactScalar(-1 // 2), ExactScalar(Δ)]
        sorted = sort(vals)
        @test issorted(sorted)
        @test sorted == sort(reverse(vals))
    end

    @testset "variables, terms, order_bounds, truncate_order, coeff" begin
        @variables N g γ d ε
        p = (ExactScalar(N)^2 - 1) * ExactScalar(g)^2 + ExactScalar(N) * ExactScalar(g) * ExactScalar(γ) +
            ExactScalar(N)^(-1) * ExactScalar(γ)^2

        @test length(variables(p)) == 3
        @test length(terms(p)) == 4
        @test isequal(sum(terms(p)), p)

        # Large-N power counting and truncation
        @test order_bounds(p, N) == (-1 // 1, 2 // 1)
        @test isequal(truncate_order(p, N; min = 1), ExactScalar(N)^2 * ExactScalar(g)^2 + ExactScalar(N) * ExactScalar(g) * ExactScalar(γ))
        @test isequal(truncate_order(p, N; min = 2), ExactScalar(N)^2 * ExactScalar(g)^2)
        @test isequal(truncate_order(p, g; max = 1), ExactScalar(N) * ExactScalar(g) * ExactScalar(γ) + ExactScalar(N)^(-1) * ExactScalar(γ)^2)

        # Coeff extraction (with and without explicit coupling var set)
        @test isequal(coeff(p, g^2), ExactScalar(N)^2 - 1)
        @test isequal(coeff(p, g * γ), ExactScalar(N))

        q = ExactScalar(g)^2 + ExactScalar(g)^2 * ExactScalar(γ) + ExactScalar(γ)
        @test isequal(coeff(q, g^2), ExactScalar(1) + ExactScalar(γ))
        @test isequal(coeff(q, g^2; vars = (g, γ)), one(ExactScalar))
        @test isequal(coeff(q, g^2 * γ; vars = (g, γ)), one(ExactScalar))
        @test isequal(coeff(q, γ; vars = (g, γ)), one(ExactScalar))
        @test isequal(
            coeff(q, g^2; vars = (g, γ)) * ExactScalar(g)^2 +
                coeff(q, g^2 * γ; vars = (g, γ)) * ExactScalar(g)^2 * ExactScalar(γ) +
                coeff(q, γ; vars = (g, γ)) * ExactScalar(γ),
            q,
        )

        # Pair-based substitute convenience (including ExactScalar keys and d => 4 - 2ε)
        @test isequal(substitute(ExactScalar(d)^2 - ExactScalar(d), d => 4 - 2 * ε), ExactScalar(12) - 14 * ExactScalar(ε) + 4 * ExactScalar(ε)^2)
        @test isequal(substitute(ExactScalar(N)^2 - 1, ExactScalar(N) => 3), ExactScalar(8))
        @test isequal(ExactScalar(g) // 2, ExactScalar(g) / 2)
        @test isequal(2 // ExactScalar(g), 2 / ExactScalar(g))
        @test isequal(expim(ExactScalar(g) * ExactScalar(ε)) * expim(-ExactScalar(g) * ExactScalar(ε)), one(ExactScalar))
    end

    @testset "Tier 0 soundness, ordering & evaluation regressions" begin
        @variables x::Real y::Real θ::Real z::Number g::Real Δ::Real

        # 1. Negative BigExactComplex half-integer power signs
        big_neg = ExactScalar(-big(4)^40)
        @test isequal(big_neg^(3 // 2), ExactScalar(-big(8)^40 * im))
        @test isequal(big_neg^(-1 // 2), ExactScalar(-im // big(2)^40))
        @test isequal(big_neg^(1 // 2), ExactScalar(big(2)^40 * im))

        # 2. Unsound branch-cut distribution and silent float demotion
        sq_root = (ExactScalar(x)^2)^(1 // 2)
        @test !isequal(sq_root, ExactScalar(x))
        prod_root = (ExactScalar(x) * ExactScalar(y))^(1 // 2)
        @test !isequal(prod_root, ExactScalar(x)^(1 // 2) * ExactScalar(y)^(1 // 2))
        s_im = sqrt(ExactScalar(im))
        @test !(s_im.tail isa ExactScalars.Native)
        c_neg8 = ExactScalar(-8)^(1 // 3)
        @test !(c_neg8.tail isa ExactScalars.Native)
        # Positive prime radical + single bare variable still distributes cleanly
        @test isequal(sqrt(ExactScalar(2) * ExactScalar(x))^2, ExactScalar(2) * ExactScalar(x))

        # 3. Strict weak ordering on Base.isless (cross-tier, floats, NaN)
        @test isequal(ExactScalar(1), ExactScalar(1.0))
        @test !isless(ExactScalar(1), ExactScalar(1.0))
        @test !isless(ExactScalar(1.0), ExactScalar(1))
        @test isless(ExactScalar(1.0), ExactScalar(2))
        @test !isless(ExactScalar(2), ExactScalar(1.0))
        @test isless(ExactScalar(1.0), ExactScalar(NaN))
        @test !isless(ExactScalar(NaN), ExactScalar(1.0))
        @test !isless(ExactScalar(NaN), ExactScalar(NaN))
        mixed = ExactScalar[
            ExactScalar(NaN), ExactScalar(2), ExactScalar(1.0), ExactScalar(1), ExactScalar(big(2)^100),
            ExactScalar(2.0^100), ExactScalar(x), ExactScalar(y), ExactScalar(x * y), to_cnum(exp(g)),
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

        # 4. AD-safe & exact evaluate (huge rationals, compound Poly atoms, Raw, Symbol keys)
        huge_one = ExactScalar((big(3)^400 + 1) // big(3)^400)
        @test evaluate(Float64, huge_one) === 1.0
        @test evaluate(Float64, ExactScalar(big(3)^400 // (2 * big(3)^400))) === 0.5
        @test evaluate(ComplexF64, expim(θ) + to_cnum(cos(θ)), Dict(θ => 0.5)) ≈
            cis(0.5) + cos(0.5)
        @test evaluate(ComplexF64, to_cnum(conj(z)) + 1, Dict(z => 1.0 + 2.0im)) ≈ 2.0 - 2.0im
        @test evaluate(BigFloat, to_cnum(exp(g) / (g + 1)), Dict(g => BigFloat(2))) ≈
            exp(BigFloat(2)) / BigFloat(3)
        @test evaluate(Float64, ExactScalar(g)^2 + ExactScalar(Δ), Dict(:g => 3.0, :Δ => 1.5)) === 10.5
    end
end
