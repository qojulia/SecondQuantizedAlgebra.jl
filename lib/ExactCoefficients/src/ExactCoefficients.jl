module ExactCoefficients

using LinearAlgebra: LinearAlgebra, istriu, istril
using PrecompileTools: @compile_workload, @setup_workload
using Primes: isprime
using SciMLPublic: @public
using SymbolicUtils: SymbolicUtils
using Symbolics: Symbolics, Num, expand

include("gaussian.jl")
include("exact.jl")
include("monomial.jl")
include("csr_poly.jl")
include("radicals.jl")
include("poly_ufd.jl")
include("coeff.jl")
include("exact_angles.jl")
include("ratfunc.jl")
include("phase.jl")
include("recognize.jl")
include("lowering.jl")
include("phase_forms.jl")
include("rational_zero.jl")
include("reduce.jl")
include("substitute.jl")
include("perturbation.jl")
include("series.jl")
include("accumulate.jl")
include("protocol.jl")
include("linalg.jl")
include("harmonics.jl")
include("evaluator.jl")
include("precompile.jl")

export expim

@public GaussianRational, ExactComplex, BigExactComplex,
    Coeff, CNum, PhaseTerm, FrequencyTerm, ParamRelation, AlgebraicRelation,
    CompiledRules, CoeffAccumulator, ExactLU, ExactHermitianLDLT, CoeffProgram,
    to_num, to_cnum, to_symbolic, scalar_value,
    real_part, imag_part, expim_pi,
    exponential_form, trigonometric_form, phase_terms, frequency_terms,
    harmonics, harmonic, secular,
    compile_rules, reduce_relations, complete_relations, is_usable_relation,
    with_conjugate_rules,
    accumulate!, build,
    is_polynomial, is_ratfunc, is_exact, has_float, has_symbolic_complex,
    try_int, try_rational_sqrt,
    depends_on, is_negative_real,
    denominator_factors, partial_fractions,
    exact_lu, exact_solve, rref, charpoly, hermitian_ldlt,
    monomials, monomial_content, unit_scalar_content, monomial_magnitude,
    variables, poly_terms, max_exponent, min_exponent, truncate_exponent,
    weighted_order_bounds, truncate_order, mul_truncated, series,
    sector, coeff,
    compile_eval, eval_scratch, eval_program!, eval_program, eval_scalar

end
