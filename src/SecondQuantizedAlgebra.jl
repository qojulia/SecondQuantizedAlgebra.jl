module SecondQuantizedAlgebra

using SymbolicUtils: SymbolicUtils, simplify, substitute, add_worker
using Symbolics: Symbolics, Num, expand, taylor, @variables, build_function, get_variables
using TermInterface: TermInterface

import QuantumInterface
import QuantumInterface: expect, basis, dagger
using QuantumInterface: AbstractOperator, StateVector, Basis
import TensorCore: ⊗, tensor

using Combinatorics: combinations, with_replacement_combinations
using Latexify: Latexify, latexify, @latexrecipe
using LaTeXStrings: LaTeXString
using LinearAlgebra: LinearAlgebra, dot
using PrecompileTools: @setup_workload, @compile_workload
using SciMLPublic: @public
using SparseArrays: SparseMatrixCSC, nnz, nonzeros, nzrange, rowvals, sparse, spzeros
import MutableArithmetics as MA

import ExactCoefficients: expim, exponential_form, substitute_cnum, trigonometric_form
using ExactCoefficients: CNUM_HALF, CNUM_IM, CNUM_NEG1, CNUM_NEG_IM, CNUM_ONE, CNUM_ZERO,
    CNum, Coeff, CoeffScalar, Coefficient, EMPTY_EXPS, EMPTY_SYMS, EXACT_ONE,
    GaussianRational, Monomial, Native, ParamRelation, PhaseRules, PhaseTerm, Poly,
    RAW_ZERO, RawExpression, RawSymbolicCoeff, ScalarRules, add_scalar_rule!, as_num, cnum,
    coefficient_depends_on, const_coeff, const_complex, const_sign, exact_rational_root,
    expim_symbolic, has_complex_atom, has_subterm, insertion_sort!, is_call_of,
    is_float_const, is_native,
    is_numeric_const, is_poly, is_polynomial_coeff, is_usable_rel, iszero_num,
    monomial_scalar, monomial_terms, native, native_scalar, nonreal_phase_substitutions,
    phase_coeff, phase_terms, poly_coeff, poly_to_raw, raw_coeff, raw_conj, raw_depends_on,
    raw_rule, realimag, reduce_all, scalar_coeff, scalar_substitution_rules,
    simplify_prefactor, tiered, to_cnum, to_float_scalar, to_num

include("types.jl")
include("operators/hilbertspace.jl")
include("expressions/intern.jl")
include("expressions/index_types.jl")
include("operators/op.jl")
include("operators/algebra.jl")

include("operators/fock.jl")
include("operators/nlevel.jl")
include("operators/pauli.jl")
include("operators/spin.jl")
include("operators/phase_space.jl")
include("operators/operators.jl")
include("expressions/qterm.jl")
include("expressions/qadd.jl")

include("algebra/passes.jl")
include("algebra/pipelines.jl")

include("expressions/index.jl")

include("algebra/arithmetic.jl")
include("algebra/canonical_forms.jl")
include("algebra/commutator.jl")
include("algebra/substitute.jl")
include("operators/enumeration.jl")
include("expressions/coefficient_terms.jl")
include("algebra/mutable_arithmetics.jl")
include("expressions/qexpr.jl")
include("expressions/qexpr_structural.jl")
include("expressions/qexpr_taylor.jl")
include("algebra/weyl.jl")
include("algebra/unitary.jl")
include("algebra/unitary_affine.jl")
include("algebra/unitary_constructors.jl")
include("algebra/unitary_displacement_frames.jl")
include("algebra/unitary_bogoliubov.jl")
include("algebra/unitary_generators.jl")
include("algebra/harmonics.jl")

include("superoperators/superterm.jl")
include("superoperators/superoperator.jl")
include("superoperators/scope.jl")
include("superoperators/channel.jl")
include("superoperators/lindbladian.jl")
include("superoperators/structural.jl")
include("superoperators/gksl.jl")
include("superoperators/superexpr.jl")
include("superoperators/frames.jl")
include("superoperators/harmonics.jl")

include("average.jl")

include("numeric/backend.jl")
include("numeric/matrix.jl")
include("numeric/coeff.jl")
include("numeric/core.jl")
include("numeric/indexed.jl")
include("numeric/api.jl")
include("numeric/qexpr.jl")
include("numeric/superoperator.jl")

include("printing/printing.jl")
include("printing/latexify_recipes.jl")
include("printing/qexpr.jl")
include("printing/superoperator.jl")

"""
    @qnumbers ops...

Define operators and bind each to a variable of the same name.

Each argument reads `name::Constructor(space, args...)` and stands for
`name = Constructor(space, :name, args...)`, so the operator name is written once.
Several operators can be declared in one call.

# Examples

```jldoctest
julia> h = FockSpace(:cavity) ⊗ NLevelSpace(:atom, 2);

julia> @qnumbers a::Destroy(h, 1) σ::Transition(h, 1, 2, 2)
(a, σ₁₂)

julia> a' * σ
a' * σ₁₂
```

See also [`Destroy`](@ref), [`Transition`](@ref), [`Pauli`](@ref), [`Spin`](@ref),
[`Position`](@ref), [`Momentum`](@ref), [`CollectiveTransition`](@ref).
"""
macro qnumbers(qs...)
    ex = Expr(:block)
    qnames = []
    for q in qs
        @assert q isa Expr && q.head == :(::)
        name = q.args[1]
        @assert name isa Symbol
        push!(qnames, name)
        f = q.args[2]
        @assert f isa Expr && f.head == :call
        op_type = f.args[1]
        op_args = f.args[2:end]
        name_quoted = Expr(:quote, name)
        construction = Expr(:call, esc(op_type), esc(op_args[1]), name_quoted, map(esc, op_args[2:end])...)
        push!(ex.args, :($(esc(name)) = $(construction)))
    end
    push!(ex.args, Expr(:tuple, map(esc, qnames)...))
    return ex
end

export FockSpace, ProductSpace,
    NLevelSpace, Transition, CollectiveNLevelSpace, CollectiveTransition,
    PauliSpace, Pauli,
    SpinSpace, Spin,
    PhaseSpace, Position, Momentum,
    Index, has_index, index_slot, index_range, index_name, index_sym, IndexedOperator,
    IndexedVariable, DoubleIndexedVariable,
    Σ, ∑, change_index, get_indices,
    ⊗, tensor, Destroy, Create,
    @qnumbers, @variables,
    average, undo_average, make_time_dependent,
    acts_on, is_average,
    fundamental_operators, find_operators, unique_up_to_adjoint,
    get_prefactor, get_operators, get_variables,
    substitute,
    normal_order, normal_to_symmetric, symmetric_to_normal,
    UnitaryTransform, RotatingFrame, Displace, DisplacementFrame, Rotation, Squeeze, Bogoliubov,
    transform, conjugate, gauge_term, generators, displacement,
    simplify, expand, taylor, expim, expand_completeness, assume_distinct_index, commutator, anticommutator,
    to_numeric, numeric_average, QuantumOpticsBackend, QuantumToolboxBackend,
    qadjoint, qconj, dagger, inner_adjoint,
    Op, operator_name, operator_index,
    Lindbladian, hamiltonian_action, dissipator, JumpBasis, kossakowski

@public HilbertSpace, QField, QSym, OpKind, optype,
    OpAlgebra, BuiltinAlgebras, algebras, space_algebra, algebra_id,
    ProductRule, product_rule, keep, contract, commute, anticommute,
    adjoint_rule, is_odd, named_sites, show_rule, latex_rule, generator_basis,
    with_kind, with_levels, op_levels,
    is_destroy, is_create, is_transition, is_collective_transition,
    is_pauli, is_spin, is_position, is_momentum,
    expect,
    OP_DESTROY, OP_CREATE, OP_TRANSITION, OP_PAULI, OP_SPIN, OP_POSITION, OP_MOMENTUM,
    OP_COLLECTIVE_TRANSITION,
    QAdd, QTerm, QExpr, Coeff, CNum, PhaseTerm,
    is_indexed_sum, has_sum_metadata, get_sum_indices, get_sum_non_equal, get_sum_body, indexed_sum,
    set_acts_on, rename, n_levels, ground_state, transition_levels, operator_axis,
    CoefficientTerm, coefficient_terms, has_coefficient_terms, coefficient,
    transition_superscript, constraint_pairs,
    to_num, canonical_isless, sorted_arguments,
    exponential_form, trigonometric_form, phase_terms, harmonic, harmonics, secular, map_coefficients,
    SuperOperator, SuperTerm, SuperExpr, Channel,
    spre, spost, sprepost, liouvillian, compose, left_operator, right_operator,
    hamiltonian, channels, jump, partner, scope,
    independent_basis, support_basis, GKSLFormError,
    to_numeric_master,
    NumericBackend, ForwardKron, ReverseKron,
    numeric_backend, numeric_basis, implicit_dimensions,
    numeric_subbases, numeric_dim, numeric_kron_order,
    numeric_wrap, numeric_wrap_superoperator, numeric_matrix,
    numeric_operator, numeric_lazy, numeric_time_dependent, numeric_scaled_td,
    numeric_expect

include("precompile.jl")

end
