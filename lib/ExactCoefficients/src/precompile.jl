@setup_workload begin
    @compile_workload begin
        Symbolics.@variables g::Real Δ::Real ω::Real t::Real θ::Real
        c1 = to_cnum(g)
        c2 = to_cnum(Δ)
        p = (c1 + c2)^2 - c1 * c2 + sqrt(Coeff(2)) * c1 + Coeff(1 // 3 + 2im // 5)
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
        _ = scalar_value(Float64, sqrt(Coeff(2)))
        _ = max_exponent(p, g)
        _ = sector(p, g^2)
        _ = coeff(p, g^2)
        _ = real_part(p)
        _ = imag_part(p)
        _ = is_polynomial(p)
        _ = expim_pi(1 // 4)
        _ = expim(ω * t + π / 2)
        _ = inv(CNUM_ONE + sqrt(Coeff(2)))
        _ = sqrt(Coeff(im))
        acc = CoeffAccumulator()
        accumulate!(acc, p)
        accumulate!(acc, c1)
        _ = build(acc)
        _ = sum(Coeff[p, c1, c2])
        _ = SymbolicUtils.substitute(p, compile_rules(g => 2))
        rf1 = inv(c1 + c2)
        rf2 = inv(c1 - c2)
        _ = rf1 + rf2
        _ = rf1 * rf2
        _ = partial_fractions(rf1 * rf2, g)
        M = Coeff[c1 CNUM_ONE; CNUM_ONE c2]
        _ = exact_lu(M)
        _ = exact_solve(M, Coeff[CNUM_ONE, CNUM_ZERO])
        _ = charpoly(M)
        _ = hermitian_ldlt(M)
        _ = weighted_order_bounds(p, (g => 1, Δ => 2))
        _ = mul_truncated(p, p, (g => 1, Δ => 1), 2)
        _ = series(inv(c2 + c1), g, 3)
        _ = harmonics(exponential_form(c1 * cos(ω * t)), ω, t)
        _ = reduce_relations(c1^2 + c2^2, AlgebraicRelation(c1^2 + c2^2, CNUM_ONE))
        prog = compile_eval(Coeff[rf1, ph], Num[g, Δ, ω, t, θ])
        _ = eval_program(ComplexF64, prog, (0.5, 1.2, 2.0, 0.3, 0.1))
    end
end
