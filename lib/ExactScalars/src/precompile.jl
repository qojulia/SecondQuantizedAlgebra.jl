@setup_workload begin
    @compile_workload begin
        Symbolics.@variables g::Real Δ::Real ω::Real t::Real θ::Real
        c1 = to_cnum(g)
        c2 = to_cnum(Δ)
        p = (c1 + c2)^2 - c1 * c2 + sqrt(ExactScalar(2)) * c1 + ExactScalar(1 // 3 + 2im // 5)
        _ = to_num(p)
        _ = conj(p)
        _ = real(p)
        _ = imag(p)
        _ = p / 2
        _ = p / c1
        ph = expim(ω * t) * expim(θ)
        _ = exponential_form(cos(ω * t))
        _ = trigonometric_form(ph)
        _ = phase_terms(exponential_form(g * cos(ω * t)))
        _ = SymbolicUtils.substitute(p, Dict(g => 2))
        _ = SymbolicUtils.simplify(to_cnum(cos(θ)^2 + sin(θ)^2))
        _ = evaluate(Float64, sqrt(ExactScalar(2)))
        _ = order_bounds(p, g)
        _ = coeff(p, g^2)
        _ = numerator(p)
        _ = denominator(p)
        _ = is_polynomial(p)
        _ = cispi(ExactScalar(1 // 4))
        _ = expim(ω * t + π / 2)
        _ = inv(CNUM_ONE + sqrt(ExactScalar(2)))
        _ = sqrt(ExactScalar(im))
        _ = sum(ExactScalar[p, c1, c2])
        _ = SymbolicUtils.substitute(p, compile_rules(g => 2))
        rf1 = inv(c1 + c2)
        rf2 = inv(c1 - c2)
        _ = rf1 + rf2
        _ = rf1 * rf2
        _ = partial_fractions(rf1 * rf2, g)
        M = ExactScalar[c1 CNUM_ONE; CNUM_ONE c2]
        F = LinearAlgebra.lu(M)
        _ = F \ ExactScalar[CNUM_ONE, CNUM_ZERO]
        _ = M \ ExactScalar[CNUM_ONE, CNUM_ZERO]
        _ = charpoly(M)
        _ = LinearAlgebra.ldlt(M)
        _ = order_bounds(p, (g => 1, Δ => 2))
        _ = mul_truncated(p, p, (g => 1, Δ => 1), 2)
        _ = series(inv(c2 + c1), g, 3)
        _ = harmonics(exponential_form(c1 * cos(ω * t)), ω, t)
        _ = reduce_relations(c1^2 + c2^2, AlgebraicRelation(c1^2 + c2^2, CNUM_ONE))
        prog = compile_eval(ExactScalar[rf1, ph], Num[g, Δ, ω, t, θ])
        _ = prog(ComplexF64, (0.5, 1.2, 2.0, 0.3, 0.1))
        sprog = compile_eval(rf1, Num[g, Δ])
        _ = sprog(Float64, (0.5, 1.2))
    end
end
