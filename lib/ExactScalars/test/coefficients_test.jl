using ExactScalars
using ExactScalars: BigExactComplex, ExactScalar, ExactComplex,
    expim, is_native, native_scalar, to_cnum, to_float_scalar, to_num
using LinearAlgebra: I
using SymbolicUtils: SymbolicUtils, simplify, substitute
using Symbolics: Symbolics, Num, @variables
using Test

eval_part(x) = x isa Number ? x : eval(Symbolics.toexpr(x))
function to_complex(c::ExactScalar)
    is_native(c) && return to_float_scalar(native_scalar(c))
    z = to_num(c)
    return ComplexF64(eval_part(Symbolics.value(real(z))), eval_part(Symbolics.value(imag(z))))
end

@testset "Exact coefficients" begin
    @testset "GaussianRational" begin
        z = ExactComplex(2 // 4, -6 // 4)
        @test real(z) == 1 // 2
        @test imag(z) == -3 // 2
        @test conj(z) == ExactComplex(1 // 2, 3 // 2)
        @test z * inv(z) == one(ExactComplex)
        @test z^0 == one(ExactComplex)
        @test z^2 == z * z
        @test z^(-1) == inv(z)
        @test abs2(z) == 5 // 2
        @test ComplexF64(z) == 0.5 - 1.5im
        @test iszero(zero(ExactComplex))
        @test isone(one(ExactComplex))
        @test_throws DivideError inv(zero(ExactComplex))

        big_n = typemax(Int)
        @test_throws OverflowError ExactComplex(big_n, 0) * ExactComplex(big_n, 0)
        zb = BigExactComplex(big_n, 0)
        @test real(zb * zb) == BigInt(big_n)^2 // 1
    end

    @testset "numeric and exact coefficients" begin
        @test to_num(to_cnum(2)) == 2
        @test to_num(to_cnum(2 + 3im)) == 2 + 3im
        @test isequal(to_num(to_cnum(1 // 4)), Complex(Num(1 // 4), Num(0)))
        @test isequal(
            to_num(to_cnum(Complex(1 // 4, 1 // 2))),
            Complex(Num(1 // 4), Num(1 // 2)),
        )
        @test string(real(to_num(to_cnum(2)))) == "2"
        @test occursin("1//4", string(real(to_num(to_cnum(1 // 4)))))

        large = Complex((2^53 + 1) // 1, 0 // 1)
        @test isequal(real(to_num(to_cnum(large))), Num(2^53 + 1))
        @test isequal(imag(to_num(to_cnum(large))), Num(0))
        @test string(real(to_num(to_cnum(0.25)))) == "0.25"
        @test iszero(to_cnum(1 // 4) + to_cnum(1 // 4) - to_cnum(1 // 2))
        @test iszero(to_cnum(1 // 3) - to_cnum(1 // 3))
    end

    @testset "large and rational exactness boundaries" begin
        @variables r
        @test occursin("1//2", string(real(to_num(to_cnum(r / 2)))))
        @test occursin("1//4", string(real(to_num(to_cnum((1 // 4) * r)))))
        large2 = big(2)^70
        @test to_num(to_cnum(large2)) == large2
        @test isequal(real(to_num(to_cnum(large2 + 1))), Num(large2 + 1))
        @test string(real(to_num(to_cnum(2)))) == "2"
        @test string(real(to_num(to_cnum(0.7)))) == "0.7"
        @test isequal(to_num(to_cnum(Complex(1 // 3, 0))), Complex(Num(1 // 3), Num(0)))
        @test iszero(to_cnum(1 // 3) * 3 - 1)
    end

    @testset "conjugation and hash stability" begin
        c = to_cnum(2)
        @test isequal(conj(c), c)
        @test hash(conj(c)) == hash(c)
        doubled = conj(conj(to_cnum(2 + 3im)))
        @test isequal(doubled, to_cnum(2 + 3im))
        @test hash(doubled) == hash(to_cnum(2 + 3im))
        @test isequal(conj(to_cnum(2 + 3im)), to_cnum(2 - 3im))
        @variables g k
        simplified = simplify(to_cnum((g + g * k) / (1 + k)))
        @test isequal(simplified, to_cnum(g))
        @test hash(simplified) == hash(to_cnum(g))
    end

    @testset "complex parameters lower to their real and imaginary parts" begin
        @variables g::Number x::Real
        re, im_ = Num(real(g)), Num(imag(g))
        cg = to_cnum(g)
        c = to_num(cg)
        @test isequal(c, Complex(re, im_))
        @test isequal(conj(c), Complex(re, -im_))
        @test isequal(collect(Symbolics.get_variables(c)), [g])
        @test isequal(to_num(to_cnum(conj(g))), Complex(re, -im_))
        @test isequal(to_num(to_cnum(im * x * g)), Complex(-x * im_, x * re))
        @test isequal(real(cg), re)
        @test isequal(conj(cg), to_cnum(conj(g)))
    end

    @testset "radicals and exact powers stay canonical" begin
        @variables g
        @test iszero(to_cnum(sqrt(g)) * to_cnum(sqrt(g)) - g)
        @test iszero(to_cnum(g^(1 // 2)) * to_cnum(g^(1 // 2)) - g)
        @test isequal(to_cnum(sqrt(4)), to_cnum(2))
        @test isequal(to_cnum(g^2), to_cnum(g) * to_cnum(g))
    end

    @testset "positive numeric factors leave symbolic root branches intact" begin
        @variables ω ν Z::Number
        @test isequal(to_cnum(sqrt(ω / 2)) * to_cnum(sqrt(2ω)), to_cnum(ω))
        @test isequal(to_cnum(sqrt(2ω)), to_cnum(sqrt(Num(2))) * to_cnum(sqrt(ω)))
        @test isequal(to_cnum(sqrt(4ω)), 2 * to_cnum(sqrt(ω)))
        @test iszero(to_cnum(1) / to_cnum(sqrt(2ω)) - to_cnum(sqrt(ω / 2)) / to_cnum(ω))
        @test isequal(to_cnum(sqrt(2.0ω)), to_cnum(sqrt(2.0)) * to_cnum(sqrt(ω)))
        @test isequal(to_cnum(sqrt(2Z)), to_cnum(sqrt(Num(2))) * to_cnum(sqrt(Z)))
        @test isequal(to_cnum(sqrt(Z)) * to_cnum(sqrt(Z)), to_cnum(Z))
        @test !isequal(to_cnum(sqrt(ω * ν)), to_cnum(sqrt(ω)) * to_cnum(sqrt(ν)))
        @test !isequal(to_cnum(sqrt(ω * Z)), to_cnum(sqrt(ω)) * to_cnum(sqrt(Z)))
        @test !isequal(to_cnum(sqrt(-ω)), im * to_cnum(sqrt(ω)))
        @test !isequal(to_cnum(sqrt(Z^2)), to_cnum(Z))
        @test !isequal(to_cnum(sqrt(-Z)), im * to_cnum(sqrt(Z)))
        @test !isequal(to_cnum(sqrt(1 / Z)), to_cnum(1) / to_cnum(sqrt(Z)))
        @test !isequal(to_cnum((-ω)^(1 // 3)), -to_cnum(cbrt(ω)))
        @test iszero(to_cnum(sqrt(-Z)) - to_cnum(sqrt(-Z)))

        value(expr, rules) = to_complex(substitute(to_cnum(expr), rules))
        @test value(sqrt(ω * ν), Dict(ω => -1, ν => -1)) ≈ 1
        square_root = Num(SymbolicUtils.Term{SymbolicUtils.SymReal}(sqrt, [Symbolics.unwrap(ω^2)]; type = Real))
        @test !isequal(to_cnum(square_root), to_cnum(ω))
        @test value(square_root, Dict(ω => -2)) ≈ 2
        @test value(cbrt(ω), Dict(ω => -8)) ≈ -2
        @test value(sqrt(1 / Z), Dict(Z => -2)) ≈ im / sqrt(2)
        for z in (-1 + 0.25im, -1 - 0.25im, 1 + 0.25im)
            rules = Dict(Z => z)
            @test value(sqrt(2Z), rules) ≈ sqrt(2z)
            @test value(sqrt(Z^2), rules) ≈ sqrt(z^2)
            @test value(sqrt(-Z), rules) ≈ sqrt(-z)
            @test value(sqrt(1 / Z), rules) ≈ sqrt(1 / z)
        end
    end

    @testset "radicals of exact numbers stay exact" begin
        function contains_float(x)
            x = SymbolicUtils.unwrap(x)
            x isa AbstractFloat && return true
            x isa Complex && return contains_float(real(x)) || contains_float(imag(x))
            x isa Number && return false
            SymbolicUtils.isconst(x) && return contains_float(x.val)
            SymbolicUtils.iscall(x) || return false
            return any(contains_float, SymbolicUtils.arguments(x))
        end
        exact(x) = !contains_float(to_num(to_cnum(x)))

        root_two = sqrt(Num(2))
        @test exact(root_two)
        @test isequal(real(to_cnum(root_two)), root_two)
        @test exact(cbrt(Num(2)))

        @test exact(simplify(to_cnum(sqrt(Num(1 // 2)))))
        @test iszero(to_cnum(root_two) * to_cnum(root_two) - 2)

        @test to_num(to_cnum(sqrt(Num(4)))) == 2
        @test isequal(to_num(to_cnum(sqrt(Num(1 // 4)))), Complex(Num(1 // 2), Num(0)))
        @test to_num(to_cnum(sqrt(Num(2.0)))) ≈ sqrt(2.0)
        @test isequal(to_cnum(cbrt(Num(-8))), to_cnum(-2))
        @test isequal(to_cnum(sqrt(Num(-4))), to_cnum(2im))
        @test isequal(to_cnum(sqrt(Num(-2)))^2, to_cnum(-2))
    end

    @testset "exact coefficients beyond 2^53 and Int64" begin
        exact_parts(c) = (Symbolics.value(real(to_num(c))), Symbolics.value(imag(to_num(c))))

        re, _ = exact_parts(to_cnum(3^17) * 3^17)
        @test re isa Integer && re == 3^34
        re, ip = exact_parts(
            to_cnum(2^27 + 1 + 2^27 * im) * (2^27 + 1 + (2^27 + 2) * im),
        )
        @test re == 1 && ip isa Integer && ip == 2 * (2^27 + 1)^2

        re, _ = exact_parts(2 * to_cnum(1 // big(3)^25))
        @test re isa Rational && re == 2 // big(3)^25
        re, _ = exact_parts(to_cnum(1 // big(2)^40))
        @test re isa Rational && re == 1 // 2^40
        re, _ = exact_parts(to_cnum(1 // Int128(3)^25) + to_cnum(1 // Int128(2)^40))
        @test re isa Rational && re == 1 // big(3)^25 + 1 // big(2)^40
        @test isone(to_cnum(1 // big(3)^25) * big(3)^25)

        wide = to_cnum(1 // 3^39) + to_cnum(1 // 2^40)
        back = wide - to_cnum(1 // 2^40)
        @test isequal(back, to_cnum(1 // 3^39))
        @test hash(back) == hash(to_cnum(1 // 3^39))
        @test is_native(back)
        edge = to_cnum(Complex(1 // 3, typemin(Int) // 1))
        @test isequal(conj(edge), to_cnum(Complex(big(1) // 3, -big(typemin(Int)) // 1)))

        top = typemax(Int)
        @test isequal(to_cnum(top) * 2, to_cnum(2 * big(top)))
        @test isequal(to_cnum(top) + 1, to_cnum(big(top) + 1))
        @test isequal(-to_cnum(typemin(Int)), to_cnum(-big(typemin(Int))))
        @test isequal(conj(to_cnum(Complex(0, typemin(Int)))), to_cnum(Complex(0, -big(typemin(Int)))))
        @test isequal(to_cnum(top) / to_cnum(3 + im), to_cnum(Complex(3 * big(top) // 10, -big(top) // 10)))
        @variables g
        big_poly = to_cnum(g) * to_cnum(1 // big(3)^40)
        @test isequal((big_poly + 5) - big_poly, to_cnum(5))
        @test isequal(big_poly / 5, to_cnum(g) * to_cnum(1 // (5 * big(3)^40)))

        @test isequal(to_cnum(1) / to_cnum(3), to_cnum(1 // 3))
        @test isequal(inv(to_cnum(3 + 4im)), to_cnum(3 // 25 - 4 // 25 * im))
        re, _ = exact_parts(to_cnum(5) / to_cnum(1 // 3))
        @test re isa Integer && re == 15

        @variables θ
        phase = expim(-θ) * to_cnum(Complex(3 // 5, 4 // 5))
        @test isequal(real(phase), (3 // 5) * cos(θ) + (4 // 5) * sin(θ))
        @test isequal(imag(phase), (4 // 5) * cos(θ) - (3 // 5) * sin(θ))
    end

    @testset "floats stay floats and exact values stay exact" begin
        exact_parts(c) = (Symbolics.value(real(to_num(c))), Symbolics.value(imag(to_num(c))))
        @test exact_parts(to_cnum(2.0) * to_cnum(1 // 3))[1] isa AbstractFloat
        @test exact_parts(to_cnum(2) * to_cnum(1 // 3))[1] isa Rational
        for x in (Inf, -Inf, NaN, 1.0e-300, -0.0)
            @test isequal(to_complex(to_cnum(x)), ComplexF64(x) + 0.0)
        end
        @test isequal(to_cnum(1 // 0), to_cnum(Inf))
        @test isequal(to_cnum(-1 // 0), to_cnum(-Inf))
        @test isequal(ExactComplex(2, 1)^-2, ExactComplex(3 // 25, -4 // 25))
        @test isequal(ExactComplex(2, 0)^62, ExactComplex(2^62, 0))
        @test_throws OverflowError ExactComplex(2, 0)^63
    end

    @testset "float scalars of parameter polynomials cancel in both tiers" begin
        @variables g d
        for (x, y) in ((0.5g + d, -0.5g), (big(2)^70 * g + 0.5d, -0.5d), (-0.25g * d + 0.0g, 0.25g * d))
            sum_ = to_cnum(x) + to_cnum(y)
            expected = to_cnum(Symbolics.simplify(x + y))
            @test isequal(sum_, expected)
            @test hash(sum_) == hash(expected)
        end
        c = to_cnum(big(2)^70 * g + 0.5d)
        @test iszero(c - c)
        @test isequal(c + c, 2 * c)
        @test isequal(to_cnum(2) * c, c * to_cnum(2))
    end

    @testset "real symbolic quotients keep exact constants" begin
        @variables x::Real y::Real
        constants(e) =
            SymbolicUtils.iscall(e) ? mapreduce(constants, vcat, SymbolicUtils.arguments(e); init = Any[]) :
            SymbolicUtils.isconst(e) ? Any[SymbolicUtils.unwrap_const(e)] : Any[]
        for q in (1 / (1 + x), (y - 3x) / (1 + x^2), (1 // 4) * x / (1 + y), (y - 3x / y^4) / (1 + x^4 / y^8))
            for c in (convert(ExactScalar, q), simplify(convert(ExactScalar, q)))
                expr = ExactScalars.to_symbolic(c)
                @test SymbolicUtils.symtype(expr) <: Real
                @test all(v -> v isa Union{Integer, Rational}, constants(expr))
                @test isequal(imag(to_num(c)), 0)
            end
        end
    end

    @testset "fractional powers preserve phase restrictions" begin
        @variables θ::Real
        phase = SymbolicUtils.Term{SymbolicUtils.SymReal}(expim, [Symbolics.unwrap(θ)]; type = Number)
        unit_root = Num(SymbolicUtils.Term{SymbolicUtils.SymReal}(sqrt, [phase]; type = Number))
        @test_throws ArgumentError to_cnum(unit_root)
        scaled_root = Num(SymbolicUtils.Term{SymbolicUtils.SymReal}(sqrt, [2phase]; type = Number))
        retained = to_cnum(scaled_root)
        @test occursin("sqrt", string(to_num(retained)))
    end

    @testset "numeric radicals multiply exactly" begin
        @test isequal(to_cnum(sqrt(Num(2))) * to_cnum(sqrt(Num(3))), to_cnum(sqrt(Num(6))))
        @test hash(to_cnum(sqrt(Num(2))) * to_cnum(sqrt(Num(3)))) == hash(to_cnum(sqrt(Num(6))))
        @test isequal(to_cnum(sqrt(Num(8)))^2, to_cnum(8))
        @test isequal(to_cnum(1 / sqrt(Num(2))), to_cnum(sqrt(Num(2))) / 2)
        @test isequal(to_cnum(cbrt(Num(2)))^3, to_cnum(2))

        @variables g
        raw = to_cnum(sin(g + 1))
        half = to_cnum(1 / sqrt(Num(2)))
        @test isequal((half * raw) * half, to_cnum(1 // 2) * raw)

        large_prime = 4611686018427387847
        @test to_complex(to_cnum(sqrt(Num(large_prime)))) ≈ sqrt(large_prime)
    end

    @testset "radicals reduce to prime atoms and compose with the big tier" begin
        via_radicand = to_cnum(sqrt(Num(6)))
        via_folded = to_cnum(sqrt(Num(24))) / to_cnum(2)
        @test isequal(via_folded, via_radicand)
        @test hash(via_folded) == hash(via_radicand)
        via_division = to_cnum(sqrt(Num(12))) / to_cnum(2)
        @test isequal(via_division, to_cnum(sqrt(Num(3))))
        @test hash(via_division) == hash(to_cnum(sqrt(Num(3))))

        small = to_cnum(sqrt(Num(2))) * to_cnum(2)^40
        @test isequal(small^2, to_cnum(2)^81)
        big_tier = to_cnum(sqrt(Num(2))) * to_cnum(2)^63
        @test isequal(big_tier^2, to_cnum(2)^127)

        @test isequal(to_cnum(sqrt(Num(big(2)^71))), to_cnum(big(2))^35 * to_cnum(sqrt(Num(2))))
        @test isequal(inv(to_cnum(sqrt(Num(2)))), to_cnum(sqrt(Num(2))) / to_cnum(2))
        @test isequal(to_cnum(sqrt(Num(2)))^200, to_cnum(2)^100)
    end

    @testset "radicals with prime factors beyond the trial bound stay canonical" begin
        @variables g k
        P = big(2)^127 - 1             # prime wider than Int
        q = 4294967311                 # smallest prime above 2^32
        q2 = 4294967357
        c = cos(g + k)
        e = to_cnum(sqrt(Num(P)) * c)
        @test iszero(e * e - to_cnum(P * c^2))
        f = to_cnum(sqrt(Num(q)) * c)
        @test isequal(f * f, to_cnum(q * c^2))
        both = to_cnum(sqrt(Num(P)) * sqrt(Num(q)) * c)
        @test iszero(both * both - to_cnum(P * q * c^2))

        root(n) = to_cnum(sqrt(Num(n)))
        for (n, parts) in (
                (big(65537) * 65551, (65537, 65551)), (big(65563) * 66413, (65563, 66413)),
                (big(q) * 65537 * 65539, (q, 65537, 65539)), (big(q) * q2, (q, q2)), (P * q, (P, q)),
            )
            @test isequal(root(n), prod(root, parts))
            @test hash(root(n)) == hash(prod(root, parts))
        end
        two_large = root(3040000009) * root(3040000039)
        @test isequal(to_cnum(real(to_num(two_large))), two_large)
        @test isequal(to_num(root(2) * root(3)), to_num(root(6)))
        @test isequal(root(big(q)^3), q * root(q))
        @test isequal(root(P^3 * 2), P * root(P) * root(2))
        @test isequal(root(P)^2, to_cnum(P))
        @test isequal(to_cnum(sqrt(Num(1 // P))) * root(P), to_cnum(1))
        @test isequal(to_cnum(cbrt(Num(P)))^3, to_cnum(P))
        @test isequal(to_cnum(sqrt(Num(-P))), im * root(P))

        wide = to_cnum(sqrt(Num(P)) * sqrt(Num(q)) * g)
        @test sort(split(string(real(to_num(wide))), '*')) == sort(["g", "sqrt($P)", "sqrt($q)"])
        @test isequal(to_cnum(to_num(wide)), wide)
    end

    @testset "cross-tier stress: prime-radical sums forced through the big tier" begin
        primes6 = [2, 3, 5, 7, 11, 13]
        s = sum(to_cnum(sqrt(Num(p))) for p in primes6)
        s2 = s^2
        big_scale = to_cnum(2)^70
        scaled = s2 * big_scale

        @test scaled.tail.scalars isa Vector{BigExactComplex}

        built = sum(
            to_cnum(2)^70 * (to_cnum(sqrt(Num(p))) * to_cnum(sqrt(Num(q))))
                for p in primes6, q in primes6
        )
        @test isequal(scaled, built)
        @test hash(scaled) == hash(built)

        @test isequal(scaled * inv(big_scale), s2)
    end

    @testset "exact radicals and tiers survive lowering and arithmetic" begin
        @variables g k
        roundtrip(c) = isequal(to_cnum(to_num(c)), c)

        # Integer parts folded out of a radical overflow into the big tier.
        root = to_cnum(sqrt(Num(big(2)^127)))
        @test isequal(root, big(2)^63 * to_cnum(sqrt(Num(2))))
        @test to_num(root * root) == big(2)^127
        @test roundtrip(root)
        product = to_cnum(sqrt(Num(2^61))) * to_cnum(sqrt(Num(big(3)^61))) * g
        @test isequal(product, big(6)^30 * to_cnum(sqrt(Num(6))) * g)
        @test roundtrip(product)

        # A big Gaussian constant times a non-polynomial coefficient.
        huge = big(3)^50
        left = to_cnum(huge * im) * to_cnum(cos(g + k))
        @test isequal(left, to_cnum(cos(g + k)) * to_cnum(huge * im))
        @test isequal(to_num(left), Complex(Num(0), huge * cos(g + k)))
        @test roundtrip(left)
        both = to_cnum(huge + 2im) * to_cnum(cos(g + k))
        @test roundtrip(both)

        # Roots of a negative radicand beyond the Pollard-rho budget.
        P = big(18446744073709551557) * big(18446744073709551533)
        real_root = to_cnum(cbrt(Num(-P)))
        @test isequal(to_num(real_root), Complex(cbrt(Num(-P)), Num(0)))
        @test roundtrip(real_root)
        @test to_num(to_cnum(sqrt(Num(-P)))) ≈ im * sqrt(Float64(P))

        # An unfactorable radical raised to a power stays a symbolic factor of the product.
        leaf = to_cnum(sqrt(Num(P)) * cos(g + k))
        partner = to_cnum(sin(g + k))
        @test isequal(leaf^3 * partner, partner * leaf^3)
        @test isequal(to_num(leaf^3 * partner), to_num(leaf^3) * sin(g + k))

        # Cube roots inside non-polynomial coefficients still combine exactly.
        root2 = to_cnum(cbrt(Num(2)) * cos(g + k))
        root4 = to_cnum(cbrt(Num(4)) * cos(g + k))
        @test isequal(root2 * root4, to_cnum(2 * cos(g + k)^2))
        @test isequal(root4 * root4, to_cnum(2 * cbrt(Num(2)) * cos(g + k)^2))

        # Only a unit-modulus phase has a magnitude, in either tier.
        @test abs((0.6 + 0.8im) * expim(g)) == 1
        @test abs2((0.6 + 0.8im) * expim(g)) == 1
        @test_throws MethodError abs(huge * expim(g))

        # Floats combine with exact values in either order.
        half = to_cnum(0.5)
        @test half / 2.0 == 0.25
        @test inv(half) == 2
        @test isequal(to_cnum(g) / 3 + 0.5 * to_cnum(g), 0.5 * to_cnum(g) + to_cnum(g) / 3)
        mixed_sum = to_num(substitute(to_cnum(g) / 3 + 0.5 * to_cnum(g), Dict(g => 1)))
        @test Symbolics.value(real(mixed_sum)) ≈ 5 / 6
    end

    @testset "symbolic arithmetic stays faithful" begin
        @variables g κ r
        @test isequal(to_num(to_cnum(g)), Complex(Num(g), Num(0)))
        @test isequal(to_num(to_cnum(im * g)), Complex(Num(0), Num(g)))
        @test isequal(to_num(to_cnum(g + im * κ)), Complex(Num(g), Num(κ)))
        @test isequal(to_num(to_cnum(g * κ)), Complex(Num(g * κ), Num(0)))
        @test isequal(to_num(to_cnum(g + g)), Complex(Num(2g), Num(0)))
        @test isequal(to_num(to_cnum(g * κ / g)), Complex(Num(κ), Num(0)))
        @test iszero(to_cnum(g) - to_cnum(g))
        @test isequal(conj(to_cnum(2 + 3im)), to_cnum(2 - 3im))
        @test isequal(conj(conj(to_cnum(g + im * κ))), to_cnum(g + im * κ))
        @test iszero(simplify(to_cnum((g + g * r) / (1 + r)) - g))
    end

    @testset "quotients with different denominators cancel without simplify" begin
        @variables x::Real y::Real g w::Complex
        c = to_cnum

        @test iszero(c(g / (x + im * y)) * c(g / (x - im * y)) - c(g^2 / (x^2 + y^2)))
        @test iszero(c(1 / (x + 1) + 1 / (x + 2)) - c((2x + 3) / ((x + 1) * (x + 2))))
        @test iszero(c(sqrt(x) / (x + 1)) - c(x / (sqrt(x) * (x + 1))))
        @test iszero(c(1 / (w + 1)) * c(1 / (conj(w) + 1)) - c(1 / (w * conj(w) + w + conj(w) + 1)))

        @test !iszero(c(1 / (x + 1)) - c(1 / (x + 2)))
        @test !iszero(c(1 / (x + 1)) - c(1 / (x + 1)) * (1 + 1 // 10^12))
        @test !iszero(c(g / (w + 1)) - c(g / (conj(w) + 1)))
    end

    @testset "additive and multiplicative identities" begin
        @variables x y

        @test one(ExactScalar) isa ExactScalar
        @test zero(ExactScalar) isa ExactScalar
        @test isone(one(ExactScalar))
        @test iszero(zero(ExactScalar))
        @test isequal(one(to_cnum(x)), one(ExactScalar))
        @test isequal(zero(to_cnum(x)), zero(ExactScalar))
        @test isequal(oneunit(ExactScalar), one(ExactScalar))

        c = to_cnum(x)
        @test isequal(c * one(ExactScalar), c)
        @test isequal(c + zero(ExactScalar), c)

        @test isequal(sum(ExactScalar[to_cnum(x), to_cnum(y)]), to_cnum(x + y))
        @test isequal(prod(ExactScalar[to_cnum(x), to_cnum(y)]), to_cnum(x * y))
        @test isequal(sum(ExactScalar[]), zero(ExactScalar))
        @test isequal(prod(ExactScalar[]), one(ExactScalar))

        @test all(iszero, zeros(ExactScalar, 2, 2))
        @test all(isone, ones(ExactScalar, 2, 2))
        @test isequal(ExactScalar(2), to_cnum(2))
        @test isequal(
            Matrix{ExactScalar}(I, 2, 2),
            ExactScalar[one(ExactScalar) zero(ExactScalar); zero(ExactScalar) one(ExactScalar)],
        )
    end

    @testset "lowering infers concrete types" begin
        @variables g::Real z
        for c in (to_cnum(2 // 3), to_cnum(g), to_cnum(z), to_cnum(Complex(g, g)), to_cnum(sqrt(g) * z))
            @test (@inferred to_num(c)) isa Complex{Num}
        end
    end

    @testset "Tier 0 arithmetic, radical, rational-zero & complexity regressions" begin
        @variables x::Real y::Real g::Real

        # Fractional-exponent conj/cnum_is_real soundness for unconstrained real variables
        rx = ExactScalar(x)^(1 // 2)
        @test !isequal(conj(rx), rx)
        @test !ExactScalars.cnum_is_real(rx)
        @test_throws ArgumentError expim(rx)
        @test isequal(conj(sqrt(ExactScalar(2))), sqrt(ExactScalar(2)))
        @test ExactScalars.cnum_is_real(sqrt(ExactScalar(2)))
        @test isequal(imag(sqrt(ExactScalar(2))), 0)

        # Cross-tier isequal & hash + NaN staying Native
        @test isequal(ExactScalar(big(2)^100), ExactScalar(2.0^100))
        @test hash(ExactScalar(big(2)^100)) == hash(ExactScalar(2.0^100))
        @test is_native(to_cnum(NaN))
        @test is_native(to_cnum(ComplexF64(NaN, 1.0)))

        # GaussianRational^n with unsigned / BigInt exponents
        @test ExactComplex(1, 0)^UInt(0) == one(ExactComplex)
        @test ExactComplex(2, 1)^UInt(3) == ExactComplex(2, 1)^3
        @test ExactComplex(2, 0)^big(3) == ExactComplex(8, 0)

        # Exact integer_root beyond 512 bits
        @test isequal(sqrt(ExactScalar(big(3)^400)), ExactScalar(big(3)^200))
        @test isequal(to_cnum(cbrt(Num(big(5)^300))), ExactScalar(big(5)^100))

        # Int128 intermediate reduction and zero-mul pure-real/pure-imag inv fast paths
        big_int = 10^12
        inv_r = inv(ExactComplex(big_int, 0))
        @test inv_r isa ExactComplex && inv_r == ExactComplex(1 // big_int, 0 // 1)
        inv_i = inv(ExactComplex(0, big_int))
        @test inv_i isa ExactComplex && inv_i == ExactComplex(0 // 1, -1 // big_int)
        # Product whose intermediate exceeds Int64 but reduces cleanly back into Int64
        a = ExactComplex(2 * 10^9, 0)
        b = ExactComplex(1 // (2 * 10^9), 0 // 1)
        @test a * b === one(ExactComplex)

        # Float rejection & fast binary exponentiation in rational_zero_equiv
        tiny = to_cnum(1.0e-200) * to_cnum(1 / (x + 1)) - to_cnum(1.0e-200) * to_cnum(1 / (x + 2))
        @test !iszero(tiny)
        high_pow = to_cnum(1 / (x^10_000_000 + 1)) - to_cnum(1 / (x^10_000_000 + 2))
        @test !iszero(high_pow)
        @test iszero(to_cnum(1 / (x^10_000_000 + 1)) - to_cnum(1 / (1 + x^10_000_000)))

        # Hash-accumulated poly_mul on > 64 products and degrevlex multiplicativity
        p1 = sum(ExactScalar(k) * ExactScalar(x)^k for k in 1:25)
        p2 = sum(ExactScalar(k) * ExactScalar(y)^k for k in 1:25)
        prod_xy = p1 * p2
        @test length(prod_xy.tail.scalars) == 625
        @test length(prod_xy.tail.vars) == 2
        # CSR structural sharing on negation and exact scaling.
        neg_xy = -prod_xy
        @test neg_xy.tail.vars === prod_xy.tail.vars
        @test neg_xy.tail.offsets === prod_xy.tail.offsets
        @test neg_xy.tail.var_ids === prod_xy.tail.var_ids
        @test neg_xy.tail.exps === prod_xy.tail.exps
        scaled_xy = ExactScalar(3) * prod_xy
        @test scaled_xy.tail.vars === prod_xy.tail.vars
        @test scaled_xy.tail.offsets === prod_xy.tail.offsets
        @test isequal(
            SymbolicUtils.substitute(prod_xy, Dict(x => 1, y => 1)),
            ExactScalar((25 * 26 ÷ 2)^2),
        )
    end
end
