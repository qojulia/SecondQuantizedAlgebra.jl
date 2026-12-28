using ExactScalars
using ExactScalars: ExactScalar, PhaseTerm, Poly, expim, exponential_form, phase_terms,
    to_cnum, to_num, trigonometric_form
using SymbolicUtils: SymbolicUtils, simplify, substitute
using Symbolics: Symbolics, Differential, Num, @variables
using Test

@testset "Symbolic phases" begin
    @testset "phase group" begin
        @variables ω θ t x y
        p = expim(ω * t)

        @test p * expim(-ω * t) == 1
        @test expim(x) * expim(y) == expim(x + y)
        @test expim(x) * expim(y - x) == expim(y)
        @test expim(x)^3 == expim(3x)
        @test expim(x)^(-3) == expim(-3x)
        @test inv(p) == conj(p) == expim(-ω * t)
        @test abs2(p) == 1
        @test abs(p) == 1
        @test isequal(real(expim(θ)), cos(θ))
        @test isequal(imag(expim(θ)), sin(θ))
        @test isequal(real(conj(expim(θ))), cos(θ))
        @test isequal(imag(conj(expim(θ))), -sin(θ))
        @test iszero(simplify(real(2y * expim(θ)) - 2y * cos(θ)))
        @test iszero(simplify(imag(2y * expim(θ)) - 2y * sin(θ)))
        @test iszero(simplify(imag(y * expim(-θ) + x * expim(θ)) - x * sin(θ) + y * sin(θ)))
        @test iszero(simplify(real(im * y * expim(2θ)) + y * sin(2θ)))
        @test iszero(simplify(real(expim(θ) + y) - cos(θ) - y))
        @test (@inferred expim(0.5)) ≈ exp(0.5im)
        @test_throws ArgumentError expim(1 + 0im)
        @test_throws ArgumentError expim(1 + 2im)
        @test occursin("exp(im*", sprint(show, p))
        @test occursin("exp(-im*", sprint(show, expim(-ω * t)))
    end

    @testset "phase substitution and calculus" begin
        @variables ω t θ
        p = expim(ω * t)
        @test substitute(p, Dict()) === p
        @test substitute(p, Dict(ω => 2ω)) == expim(2ω * t)
        @test substitute(p, Dict(t => 0)) == 1
        @test Symbolics.simplify(Symbolics.derivative(p, t) - im * ω * p) == 0

        phase = expim(θ)
        @test Symbolics.simplify(Symbolics.derivative(phase, θ) - im * expim(θ)) == 0
        @test iszero(Symbolics.derivative(ExactScalar(3), t))
        @test isequal(to_cnum(Differential(t)(ExactScalar(3))), Differential(t)(Complex(Num(3), Num(0))))
        @test isequal(to_num(phase), to_num(expim(θ)))
        @test isequal(expim(SymbolicUtils.unwrap(θ)), expim(θ))
        @test isequal(expim(θ + ω)^2, expim(2θ + 2ω))
        @test isequal(expim(θ + ω)^(-2), expim(-2θ - 2ω))
    end

    @testset "explicit representations round-trip" begin
        @variables θ ω t g κ
        cosine = exponential_form(cos(θ))
        sine = exponential_form(sin(θ))
        composite = exponential_form(cos(ω * t) + sin(ω * t))

        @test cosine == (expim(θ) + expim(-θ)) / 2
        @test sine == (expim(θ) - expim(-θ)) / (2im)
        @test trigonometric_form(cosine) == cos(θ)
        @test trigonometric_form(sine) == sin(θ)
        @test trigonometric_form(expim(θ)) == cos(θ) + im * sin(θ)
        @test trigonometric_form(composite) == cos(ω * t) + sin(ω * t)

        huge = big(3)^50
        phase = huge * expim(ω * t)
        @test isequal(exponential_form(trigonometric_form(phase)), phase)
        oscillation = to_cnum(huge * cos(ω * t))
        @test isequal(
            exponential_form(oscillation),
            (huge // 2) * expim(ω * t) + (huge // 2) * expim(-ω * t),
        )
        @test isequal(trigonometric_form(exponential_form(oscillation)), oscillation)

        reconstruct(c) = sum(
            term.amplitude * expim(term.phase) for term in phase_terms(c);
            init = 0,
        )
        for value in (cosine, sine, exponential_form(cos(ω * t) + g * sin(κ * t)))
            terms = phase_terms(value)
            @test all(term -> term isa PhaseTerm, terms)
            @test iszero(simplify(reconstruct(value) - value))
        end

        @test_throws ArgumentError phase_terms(exponential_form(1 / (1 + expim(θ))))
    end

    @testset "bare symbolic scalars combine with phases" begin
        @variables β::Number ω t
        @test !(β isa Number)
        p = expim(ω * t)
        b = to_cnum(β)

        for f in (*, +, -, /)
            @test isequal(f(β, p), f(b, p))
            @test isequal(f(p, β), f(p, b))
        end
        @test conj(β * p) == conj(b) * conj(p)
        @test isequal((β * p) / β, p)
        @test substitute(β * p, Dict(β => 3)) == 3 * p
    end

    @testset "public coefficient boundaries remain inferable" begin
        @variables ω t
        @inferred expim(ω * t)
        @inferred exponential_form(cos(ω * t))
        @inferred trigonometric_form(expim(ω * t))
        @inferred phase_terms(expim(ω * t))
    end

    @testset "public phase and scalar boundary cases" begin
        @variables θ φ ω t z::Number g
        @test isequal(exponential_form(exp(im * θ)), expim(θ))
        @test isequal(exponential_form(cis(θ)), expim(θ))
        @test isequal(exponential_form(conj(expim(θ))), expim(-θ))
        @test exponential_form(abs(expim(θ))) == 1
        @test exponential_form(abs2(expim(θ))) == 1
        @test isequal(exponential_form(expim(θ)^2), expim(2θ))
        @test isequal(exponential_form(expim(θ)^(-2)), expim(-2θ))

        product = expim(θ) * expim(φ) * exp(ω * t)
        quotient = expim(θ) / (expim(φ) * exp(ω * t))
        @test iszero(simplify(exponential_form(product) - product))
        @test iszero(simplify(exponential_form(quotient) - quotient))
        @test iszero(simplify(trigonometric_form(product) - trigonometric_form(exponential_form(product))))
        @test length(phase_terms(product)) == 1
        @test length(phase_terms(expim(θ) / 2)) == 1
        @test length(phase_terms(conj(expim(θ)))) == 1
        @test length(phase_terms(expim(θ)^(-1))) == 1

        merged = only(phase_terms(z * expim(θ) + ω * expim(θ)))
        @test isequal(merged.phase, θ) && iszero(merged.amplitude - (z + ω))

        trig = trigonometric_form(Complex(Num(z), Num(z)))
        @test iszero(simplify(trig - to_cnum(z + im * z)))
        zr, zi = Num(real(z)), Num(imag(z))
        @test isequal(to_num(to_cnum(Complex(Num(z), Num(z)))), Complex(zr - zi, zr + zi))
        @test isequal(
            exponential_form(Complex(Num(z), Num(z))),
            Complex(Num(z), Num(z)),
        )
        @test isequal(real(-expim(θ)), -cos(θ))
        @test isequal(imag(-expim(θ)), -sin(θ))
        unit_phase = (3 // 5 + (4 // 5) * im) * expim(θ)
        @test iszero(simplify(real(unit_phase) - (3 // 5) * cos(θ) + (4 // 5) * sin(θ)))
        @test iszero(simplify(imag(unit_phase) - (4 // 5) * cos(θ) - (3 // 5) * sin(θ)))
        @test isempty(phase_terms(exponential_form(Num(0))))

        radical = exponential_form(sqrt(g))
        @test isequal(radical, sqrt(g))
        @test isequal(exponential_form(cbrt(g)), cbrt(g))
    end

    @testset "coefficient arithmetic across tiers and representations" begin
        @variables θ φ ω t g κ z::Number
        poly = to_cnum(g + κ)
        raw = to_cnum(Complex(Num(z), Num(z)))
        phase_product = expim(θ) * exp(ω * t)
        phase_quotient = expim(θ) / (expim(φ) * exp(ω * t))

        @test poly + 2 == to_cnum(g + κ + 2)
        @test 2 + poly == to_cnum(2 + g + κ)
        @test poly - 2 == to_cnum(g + κ - 2)
        @test 2 - poly == to_cnum(2 - g - κ)
        @test poly * 2 == to_cnum(2g + 2κ)
        @test 2 * poly == to_cnum(2g + 2κ)
        @test poly / 2 == to_cnum((g + κ) / 2)
        @test inv(poly) == to_cnum(1 / (g + κ))
        @test poly^3 == to_cnum((g + κ)^3)
        @test poly^(-2) == to_cnum((g + κ)^(-2))
        @test iszero(poly + -poly)

        native = to_cnum(2)
        @test native == 2
        @test 2 == native
        @test native != 3
        @test native^3 == to_cnum(8)
        @test native^(-2) == to_cnum(1 // 4)
        @test Symbolics.value(real(to_num(native^(-2)))) isa Rational

        large = to_cnum(complex(big(2)^70, big(3)^70))
        @test isequal(real(large), Num(big(2)^70))
        @test isequal(imag(large), Num(big(3)^70))

        zr, zi = Num(real(z)), Num(imag(z))
        @test isequal(real(raw), zr - zi)
        @test isequal(imag(raw), zr + zi)
        @test isequal(real(conj(raw)), zr - zi)
        @test isequal(imag(conj(raw)), -zr - zi)
        @test iszero(raw + -raw)
        @test iszero(phase_product + -phase_product)
        @test length(phase_terms(phase_product)) == 1
        @test isequal(phase_terms(phase_product)[1].phase, θ)
        @test length(phase_terms(phase_quotient)) == 1
        @test isequal(phase_terms(phase_quotient)[1].phase, θ - φ)

        @test isequal(real(to_cnum(cos(ω * t))), cos(ω * t))
        @test isequal(imag(to_cnum(cos(ω * t))), 0)
        @test Symbolics.simplify(to_num(inv(to_cnum(cos(ω * t)))) - 1 / cos(ω * t)) == 0
        @test isequal(to_num(Symbolics.derivative(raw, z)), Complex(Num(1), Num(1)))
    end

    @testset "native integer factors keep trigonometric coefficients exact" begin
        @variables ω::Real t::Real
        drive = to_cnum((2 // 5) * ((3 // 5) * cos(ω * t) - (4 // 5) * sin(ω * t)))
        @test drive.tail isa Poly
        for factor in (-im, im, 2, -1)
            product = convert(ExactScalar, factor) * drive
            terms = phase_terms(product)
            amplitude(phase) = only(term.amplitude for term in terms if isequal(term.phase, phase))
            positive = (3 // 25) + (4 // 25) * im
            @test isequal(amplitude(ω * t), to_cnum(factor * positive))
            @test isequal(amplitude(-ω * t), to_cnum(factor * conj(positive)))
        end
    end

    @testset "raw coefficient paths" begin
        @variables θ φ g z::Number
        ordinary = to_cnum(exp(1 + g))
        raw_phase = to_cnum(exp(1 + g)) * expim(θ)
        raw_phase_other = to_cnum(exp(2 + g)) * expim(φ)
        raw_phase_negative = to_cnum(exp(2 + g)) * expim(-θ)

        mixed_phase = g * expim(θ) * expim(φ)
        mixed_terms = phase_terms(mixed_phase)
        @test length(mixed_terms) == 1
        @test Symbolics.simplify(mixed_terms[1].phase - θ - φ) == 0
        @test Symbolics.simplify(to_num(mixed_terms[1].amplitude) - g) == 0

        duplicated_phase = (g * expim(θ)) * (g * expim(φ))
        duplicated_terms = phase_terms(duplicated_phase)
        @test length(duplicated_terms) == 1
        @test Symbolics.simplify(duplicated_terms[1].phase - θ - φ) == 0
        @test Symbolics.simplify(to_num(duplicated_terms[1].amplitude) - g^2) == 0

        constant_phase = expim(θ + 1) * expim(-θ)
        @test constant_phase == exp(im)
        mixed_constant_phase = g * expim(θ + 1) * expim(-θ)
        @test Symbolics.simplify(to_num(mixed_constant_phase) - g * exp(im)) == 0

        raw_sum = raw_phase + raw_phase_other
        sum_terms = phase_terms(raw_sum)
        @test length(sum_terms) == 2
        @test any(isequal(term.phase, θ) for term in sum_terms)
        @test any(isequal(term.phase, φ) for term in sum_terms)
        @test iszero(raw_sum + -raw_sum)
        @test hash(raw_phase) == hash(to_cnum(exp(1 + g)) * expim(θ))

        square_terms = phase_terms(raw_phase^2)
        @test length(square_terms) == 1
        @test Symbolics.simplify(square_terms[1].phase - 2θ) == 0
        @test Symbolics.simplify(real(square_terms[1].amplitude) - exp(1 + g)^2) == 0

        single_quotient = ordinary / expim(θ)
        expected_quotient = to_cnum(exp(1 + g)) * expim(-θ)
        @test Symbolics.simplify(to_num(single_quotient) - to_num(expected_quotient)) == 0

        denominator_product = raw_phase * raw_phase_other
        denominator_terms = phase_terms(ordinary / denominator_product)
        @test length(denominator_terms) == 1
        @test Symbolics.simplify(denominator_terms[1].phase + θ + φ) == 0

        product_terms = phase_terms((raw_phase * raw_phase_other) / ordinary)
        @test length(product_terms) == 1
        @test Symbolics.simplify(product_terms[1].phase - θ - φ) == 0

        cancellation_terms = phase_terms((raw_phase * raw_phase_negative) / ordinary)
        @test length(cancellation_terms) == 1
        @test iszero(cancellation_terms[1].phase)
        @test Symbolics.simplify(real(cancellation_terms[1].amplitude) - exp(2 + g)) == 0

        power_terms = phase_terms(raw_phase^2 / ordinary)
        @test length(power_terms) == 1
        @test Symbolics.simplify(power_terms[1].phase - 2θ) == 0

        raw_complex = to_cnum((2 + 3im) * exp(1 + g))
        conjugate_complex = conj(raw_complex)
        @test Symbolics.simplify(real(conjugate_complex) - 2exp(1 + g)) == 0
        @test Symbolics.simplify(imag(conjugate_complex) + 3exp(1 + g)) == 0

        raw_nonreal = to_cnum(exp(1 + z))
        conjugate_nonreal = conj(raw_nonreal)
        @test isequal(real(conjugate_nonreal), real(exp(1 + z)))
        @test isequal(imag(conjugate_nonreal), -imag(exp(1 + z)))

        raw_complex_slots = to_cnum(Complex(Num(exp(1 + g)), Num(exp(1 + g))))
        @test Symbolics.simplify(real(raw_complex_slots) - exp(1 + g)) == 0
        @test Symbolics.simplify(imag(raw_complex_slots) - exp(1 + g)) == 0

        complex_constant = to_cnum(Complex(1 // 3, 1 // 2))
        complex_quotient = complex_constant / ordinary
        @test Symbolics.simplify(real(complex_quotient) - (1 // 3) / exp(1 + g)) == 0
        @test Symbolics.simplify(imag(complex_quotient) - (1 // 2) / exp(1 + g)) == 0
        @test Symbolics.simplify(
            to_num(Symbolics.derivative(complex_quotient, g)) -
                ((-1 // 3) - im * (1 // 2)) / exp(1 + g),
        ) == 0
        conjugate_quotient = conj(complex_quotient)
        @test Symbolics.simplify(real(conjugate_quotient) - (1 // 3) / exp(1 + g)) == 0
        @test Symbolics.simplify(imag(conjugate_quotient) + (1 // 2) / exp(1 + g)) == 0
        conjugate_constant = conj(complex_constant)
        @test isequal(real(conjugate_constant), Num(1 // 3))
        @test isequal(imag(conjugate_constant), -Num(1 // 2))

        cube_root = to_cnum(cbrt(g))
        square_root = to_cnum(sqrt(g))
        inverse_square_root = to_cnum(g^(-1 // 2))
        @test isequal(real(cube_root), cbrt(g))
        @test isequal(real(square_root), sqrt(g))
        @test isequal(real(inverse_square_root), 1 / sqrt(g))
        negative_integer_power = to_cnum(g^(-2))
        @test Symbolics.simplify(real(negative_integer_power) - 1 / g^2) == 0

        polynomial = to_cnum(g)
        @test isequal(2 / polynomial, to_cnum(2 / g))
        @test convert(ExactScalar, polynomial) === polynomial
        @test isequal(convert(ExactScalar, Complex(Num(g), Num(0))), polynomial)
        negative_exponent = parse(Int, "-2")
        @test isequal(polynomial^negative_exponent, to_cnum(1 / g^2))
    end

    @testset "phases with complex atomic parameters" begin
        @variables θ z::Number
        phase = expim(θ)
        @test isequal(z * phase, phase * z)
        @test iszero(((z + phase) - phase) - z)
        @test isequal(phase - z, -(z - phase))
        @test iszero((z * phase) / phase - z)
        @test isequal(phase / z * z, phase)
    end

    @testset "symbolic conversion boundaries" begin
        @variables θ ω t z::Number
        raw_exp = SymbolicUtils.term(
            exp,
            SymbolicUtils.term(
                *,
                Symbolics.IM,
                SymbolicUtils.unwrap(θ);
                type = Complex{Real}, shape = UnitRange{Int}[],
            );
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        raw_cis = SymbolicUtils.term(
            cis,
            SymbolicUtils.unwrap(θ);
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        raw_phase = SymbolicUtils.term(
            expim,
            SymbolicUtils.unwrap(θ);
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        raw_power = SymbolicUtils.term(
            ^,
            raw_phase,
            2;
            type = Complex{Real}, shape = UnitRange{Int}[],
        )

        @test isequal(exponential_form(Num(raw_exp)), expim(θ))
        @test isequal(exponential_form(Num(raw_cis)), expim(θ))
        @test isequal(exponential_form(Num(raw_power)), expim(2θ))
        raw_complex = SymbolicUtils.term(
            complex,
            SymbolicUtils.unwrap(θ),
            SymbolicUtils.unwrap(ω);
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        @test isequal(to_num(exponential_form(Num(raw_complex))), Complex(θ, ω))
        @test isequal(exponential_form(Complex(Num(raw_phase), Num(0))), expim(θ))

        raw_conj_phase = SymbolicUtils.term(conj, raw_phase; type = Complex{Real}, shape = UnitRange{Int}[])
        raw_real_phase = SymbolicUtils.term(real, raw_phase; type = Real, shape = UnitRange{Int}[])
        raw_imag_phase = SymbolicUtils.term(imag, raw_phase; type = Real, shape = UnitRange{Int}[])
        raw_abs_phase = SymbolicUtils.term(abs, raw_phase; type = Real, shape = UnitRange{Int}[])
        raw_abs2_phase = SymbolicUtils.term(abs2, raw_phase; type = Real, shape = UnitRange{Int}[])
        raw_unary_sum = SymbolicUtils.term(
            +,
            raw_conj_phase,
            raw_real_phase,
            raw_imag_phase,
            raw_abs_phase,
            raw_abs2_phase,
            SymbolicUtils.unwrap(z);
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        raw_unary_outer = SymbolicUtils.term(
            exp,
            raw_unary_sum;
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        unary = to_num(exponential_form(Num(raw_unary_outer)))
        @test occursin("cos(θ)", string(unary))
        @test occursin("sin(θ)", string(unary))
        @test occursin("exp(-im*θ)", string(unary))

        raw_nonpolynomial = SymbolicUtils.unwrap(exp(1 + z))
        raw_conj_nonpolynomial = SymbolicUtils.term(
            conj,
            raw_nonpolynomial;
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        conjugate_terms = phase_terms(exponential_form(Num(raw_conj_nonpolynomial)))
        @test length(conjugate_terms) == 1
        @test iszero(conjugate_terms[1].phase)
        @test isequal(real(conjugate_terms[1].amplitude), real(exp(1 + z)))
        @test isequal(imag(conjugate_terms[1].amplitude), -imag(exp(1 + z)))
        @test isequal(exponential_form(Num(θ)), θ)
        @test isequal(exponential_form(SymbolicUtils.unwrap(θ)), θ)
        @test isequal(trigonometric_form(Num(θ)), θ)
        @test isequal(trigonometric_form(SymbolicUtils.unwrap(θ)), θ)
        @test_throws ArgumentError phase_terms(
            exponential_form(
                Num(
                    SymbolicUtils.term(
                        ^,
                        raw_phase,
                        sqrt(2);
                        type = Complex{Real}, shape = UnitRange{Int}[],
                    ),
                ),
            ),
        )
        raw_square = SymbolicUtils.term(^, raw_phase, 2; type = Complex{Real}, shape = UnitRange{Int}[])
        squared = only(phase_terms(exponential_form(Num(raw_square))))
        @test isequal(squared.phase, 2θ) && isone(squared.amplitude)
        raw_shifted = SymbolicUtils.term(
            +, raw_phase, SymbolicUtils.unwrap(ω);
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        @test isequal(trigonometric_form(Num(raw_shifted)), cos(θ) + ω + im * sin(θ))
        raw_log = SymbolicUtils.term(log, raw_shifted; type = Complex{Real}, shape = UnitRange{Int}[])
        @test_throws ArgumentError phase_terms(exponential_form(Num(raw_log)))
        raw_power = SymbolicUtils.term(
            ^, SymbolicUtils.unwrap(1 + ω), SymbolicUtils.unwrap(t);
            type = Real, shape = UnitRange{Int}[],
        )
        @test iszero(only(phase_terms(exponential_form(Num(raw_power)))).phase)
        @test isequal(exponential_form(exp(ω * t)), exp(ω * t))
    end

    @testset "raw phase substitutions reject non-real angles" begin
        @variables θ
        raw_phase = SymbolicUtils.term(
            expim,
            SymbolicUtils.unwrap(θ);
            type = Complex{Real},
            shape = UnitRange{Int}[],
        )
        raw_product = SymbolicUtils.term(
            *,
            raw_phase,
            SymbolicUtils.unwrap(1 + θ);
            type = Complex{Real},
            shape = UnitRange{Int}[],
        )
        @test_throws ArgumentError substitute(to_cnum(Num(raw_product)), Dict(θ => 1im))
    end

    @testset "phase projections and expression trees" begin
        @variables θ φ ω t g z::Number
        phase = expim(θ)

        @test isequal(exponential_form(exp(im * θ)), phase)
        @test isequal(exponential_form(cis(θ)), phase)
        @test isequal(exponential_form(conj(phase)), expim(-θ))
        @test isequal(real(phase), cos(θ))
        @test isequal(imag(phase), sin(θ))
        @test isequal(real(conj(phase)), cos(θ))
        @test isequal(imag(conj(phase)), -sin(θ))
        @test isone(simplify(to_cnum(conj(cos(z))^2 + conj(sin(z))^2)))
        @test isequal(real(im * phase), -sin(θ))
        @test isequal(imag(im * phase), cos(θ))
        @test abs(phase) == 1
        @test abs2(phase) == 1
        @test_throws MethodError abs(exponential_form(g))
        @test_throws MethodError abs2(exponential_form(g))

        raw = exponential_form(Complex(Num(z), Num(z)))
        @test isequal(to_num(raw), Complex(Num(real(z)) - Num(imag(z)), Num(real(z)) + Num(imag(z))))
        zr, zi = Num(real(z)), Num(imag(z))
        @test isequal(real(raw), zr - zi)
        @test isequal(imag(raw), zr + zi)
        @test isequal(real(conj(raw)), zr - zi)
        @test isequal(imag(conj(raw)), -zr - zi)
        product = phase * expim(φ) * exp(ω * t)
        quotient = phase / (expim(φ) * exp(ω * t))
        @test isequal(phase_terms(product)[1].phase, θ + φ)
        @test isequal(phase_terms(quotient)[1].phase, θ - φ)
        @test length(phase_terms(exponential_form(exp(ω * t)))) == 1
        @test length(phase_terms(exponential_form(exp(ω * t)^(1 // 2)))) == 1
        @test_throws ArgumentError phase_terms(1 / (1 + phase))

        @test_throws ArgumentError substitute(phase, Dict(θ => z))
        @test_throws ArgumentError substitute(phase, Dict(θ => 1 + 2im))
        @test_throws ArgumentError substitute(phase, Dict(θ => 1 + 0im))

        differentiated = Symbolics.derivative(phase, θ)
        @test Symbolics.simplify(differentiated - im * phase) == 0
    end

    @testset "Tier 0 phase algebra & nested validation regressions" begin
        @variables θ::Real ω::Real t::Real Δ::Real

        # Complex amplitude in rewrite_phase preserves imaginary part
        c_amp = (1 + im) * expim(θ)
        pt = phase_terms(c_amp)
        @test length(pt) == 1
        @test isequal(pt[1].amplitude, ExactScalar(1 + im))
        @test isequal(pt[1].phase, θ)

        # mul_coeff_slow cancels opposite phases attached to raw quotients
        quot_phase = (expim(ω * t) / (Δ + ω)) * expim(-ω * t)
        @test isequal(quot_phase, to_cnum(1 / (Δ + ω)))

        # leading_sign / scale_expanded handles division angles
        @test isequal(expim(-θ / ω), conj(expim(θ / ω)))
        @test isone(expim(-θ / ω) * expim(θ / ω))

        # Float unit_modulus tolerance on cis(1.6)
        @test ExactScalars.unit_modulus(cis(1.6))

        # exponential_form handles cis wrapped in ExactScalar
        @test isequal(exponential_form(to_cnum(cis(θ))), expim(θ))

        # Nested Poly phase substitution validation
        raw_phase = SymbolicUtils.term(
            expim, SymbolicUtils.unwrap(θ);
            type = Complex{Real}, shape = UnitRange{Int}[],
        )
        nested = to_cnum(sin(Num(raw_phase)))
        @test_throws ArgumentError substitute(nested, Dict(θ => im))
    end
end
