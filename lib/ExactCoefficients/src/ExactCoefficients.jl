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

export Coeff, GaussianRational, expim, series, harmonics, secular, partial_fractions

@public PhaseTerm, FrequencyTerm, AlgebraicRelation,
    CompiledRules, CoeffAccumulator, ExactLU, ExactHermitianLDLT, CoeffProgram,
    to_num, to_symbolic, real_part, imag_part,
    is_exact, depends_on,
    accumulate!, build,
    expim_pi, exponential_form, trigonometric_form, phase_terms, frequency_terms, harmonic,
    denominator_factors,
    compile_rules, complete_relations, reduce_relations,
    exact_lu, exact_solve, rref, charpoly, hermitian_ldlt,
    variables, poly_terms, order_bounds, truncate_order, mul_truncated, sector, coeff,
    evaluate, evaluate!, evaluate_scalar, compile_eval, eval_scratch

end
