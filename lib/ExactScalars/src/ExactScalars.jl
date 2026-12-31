module ExactScalars

using LinearAlgebra: LinearAlgebra, istriu, istril
using PrecompileTools: @compile_workload, @setup_workload
using Primes: isprime
using SciMLPublic: @public
using SymbolicUtils: SymbolicUtils
using Symbolics: Symbolics, Num, expand

include("gaussian.jl")
include("exact.jl")
include("csr_poly.jl")
include("radicals.jl")
include("scalar.jl")
include("poly_ufd.jl")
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
include("evaluator.jl")
include("series.jl")
include("accumulate.jl")
include("protocol.jl")
include("linalg.jl")
include("harmonics.jl")
include("precompile.jl")

export ExactScalar, expim, series, partial_fractions, harmonics, secular

@public GaussianRational, PhaseTerm, FrequencyTerm, AlgebraicRelation,
    SubstitutionRules, ExactLU, ExactLDLT, EvalProgram,
    to_num, to_symbolic, isexact, depends_on,
    exponential_form, trigonometric_form, phase_terms, frequency_terms, harmonic,
    denominator_factors,
    compile_rules, complete_relations, reduce_relations,
    rref, charpoly,
    variables, terms, coeff, order_bounds, truncate_order, mul_truncated,
    evaluate, evaluate!, compile_eval, eval_scratch

end
