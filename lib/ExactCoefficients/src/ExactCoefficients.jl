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
include("radicals.jl")
include("coeff.jl")
include("phase.jl")
include("recognize.jl")
include("lowering.jl")
include("phase_forms.jl")
include("rational_zero.jl")
include("reduce.jl")
include("substitute.jl")
include("perturbation.jl")
include("precompile.jl")

export expim

@public GaussianRational, ExactComplex, BigExactComplex,
    Coeff, CNum, PhaseTerm, ParamRelation,
    to_num, to_cnum, scalar_value,
    exponential_form, trigonometric_form, phase_terms,
    variables, poly_terms, max_exponent, min_exponent, truncate_exponent,
    sector, coeff

end
