module SecondQuantizedAlgebraQuantumOpticsBaseExt

import SecondQuantizedAlgebra as SQA
using SecondQuantizedAlgebra: QuantumOpticsBackend, Op
import QuantumOpticsBase as QOB
import SparseArrays: SparseMatrixCSC

const QOBState = Union{QOB.StateVector, QOB.AbstractOperator}
const QOBBuiltinAlgebra = Union{
    SQA.FockAlgebra, SQA.PhaseSpaceAlgebra, SQA.TransitionAlgebra,
    SQA.PauliAlgebra, SQA.SpinAlgebra, SQA.CollectiveAlgebra,
}

SQA.numeric_kron_order(::QuantumOpticsBackend) = SQA.ReverseKron()

SQA.numeric_basis(::QuantumOpticsBackend, ::SQA.FockSpace, N) = QOB.FockBasis(Int(N))
SQA.numeric_basis(::QuantumOpticsBackend, h::SQA.NLevelSpace, _) = QOB.NLevelBasis(h.n)
SQA.numeric_basis(::QuantumOpticsBackend, ::SQA.PauliSpace, _) = QOB.SpinBasis(1 // 2)
SQA.numeric_basis(::QuantumOpticsBackend, ::SQA.SpinSpace, s) = QOB.SpinBasis(s)
SQA.numeric_basis(::QuantumOpticsBackend, ::SQA.PhaseSpace, N) = QOB.FockBasis(Int(N))
function SQA.numeric_basis(be::QuantumOpticsBackend, h::SQA.ProductSpace, dims)
    SQA.check_product_dims(h, dims)
    subs = h.spaces
    return QOB.tensor(ntuple(i -> SQA.numeric_basis(be, subs[i], dims[i]), length(subs))...)
end
SQA.numeric_basis(b::QOB.Basis) = b

SQA.numeric_backend(::Union{QOB.Basis, QOBState}) = QuantumOpticsBackend()

SQA.numeric_subbases(::QuantumOpticsBackend, b::QOB.Basis) = (b,)
SQA.numeric_subbases(::QuantumOpticsBackend, b::QOB.CompositeBasis) = b.bases

SQA.numeric_wrap(::QuantumOpticsBackend, b::QOB.Basis, data::SparseMatrixCSC{ComplexF64, Int}) =
    QOB.Operator(b, b, data)
SQA.numeric_wrap_superoperator(::QuantumOpticsBackend, b::QOB.Basis, data::SparseMatrixCSC{ComplexF64, Int}) =
    QOB.SuperOperator((b, b), (b, b), data)
SQA.numeric_matrix(::QuantumOpticsBackend, op::QOB.AbstractOperator) = QOB.sparse(op).data

@noinline qob_basis_mismatch(op::Op, b::QOB.Basis) = throw(
    ArgumentError("no QuantumOpticsBase numeric_operator for role $(op.kind) on $(typeof(b))"),
)

function SQA.numeric_operator(::QuantumOpticsBackend, alg::SQA.FockAlgebra, op::Op, b::QOB.FockBasis)
    b.offset == 0 && return SQA.numeric_operator(alg, op, length(b))
    return (op.kind === SQA.OP_DESTROY ? QOB.destroy(b) : QOB.create(b)).data
end
function SQA.numeric_operator(::QuantumOpticsBackend, alg::SQA.PhaseSpaceAlgebra, op::Op, b::QOB.FockBasis)
    b.offset == 0 && return SQA.numeric_operator(alg, op, length(b))
    a, ad = QOB.destroy(b), QOB.create(b)
    return (op.kind === SQA.OP_POSITION ? (a + ad) / sqrt(2) : im * (ad - a) / sqrt(2)).data
end
SQA.numeric_operator(::QuantumOpticsBackend, alg::SQA.TransitionAlgebra, op::Op, b::QOB.NLevelBasis) =
    SQA.numeric_operator(alg, op, length(b))
function SQA.numeric_operator(::QuantumOpticsBackend, alg::SQA.PauliAlgebra, op::Op, b::QOB.SpinBasis)
    b.spinnumber == 1 // 2 ||
        throw(ArgumentError("Pauli operators require SpinBasis(1//2), got SpinBasis($(b.spinnumber))"))
    return SQA.numeric_operator(alg, op, length(b))
end
SQA.numeric_operator(::QuantumOpticsBackend, alg::SQA.SpinAlgebra, op::Op, b::QOB.SpinBasis) =
    SQA.numeric_operator(alg, op, length(b))

function SQA.numeric_operator(::QuantumOpticsBackend, ::SQA.CollectiveAlgebra, op::Op, b::QOB.ManyBodyBasis)
    onebody = b.onebodybasis
    onebody isa QOB.NLevelBasis || throw(
        ArgumentError(
            "CollectiveTransition requires a ManyBodyBasis with an NLevelBasis one-body basis; got $(typeof(onebody))",
        ),
    )
    onebody_op = QOB.transition(onebody, Int(op.l1), Int(op.l2))
    return QOB.sparse(QOB.manybodyoperator(b, onebody_op)).data
end
SQA.numeric_operator(::QuantumOpticsBackend, ::QOBBuiltinAlgebra, op::Op, b::QOB.Basis) =
    qob_basis_mismatch(op, b)
SQA.numeric_operator(::QuantumOpticsBackend, ::QOBBuiltinAlgebra, op::Op, ::QOB.ManyBodyBasis) =
    throw(ArgumentError("Op kind $(op.kind) does not act on a ManyBodyBasis"))
SQA.numeric_operator(::QuantumOpticsBackend, ::SQA.OpAlgebra, op::Op, ::QOB.ManyBodyBasis) =
    throw(ArgumentError("Op kind $(op.kind) does not act on a ManyBodyBasis"))

function SQA.numeric_lazy(::QuantumOpticsBackend, b::QOB.Basis, terms::Vector{SQA.LazyTerm})
    coeffs = ComplexF64[c for (c, _) in terms]
    ops = [lazy_term_op(b, factors) for (_, factors) in terms]
    return QOB.LazySum(ComplexF64, b, b, coeffs, ops)
end

function SQA.numeric_lazy(::QuantumOpticsBackend, b::QOB.CompositeBasis, terms::Vector{SQA.LazyTerm})
    coeffs = ComplexF64[c for (c, _) in terms]
    ops = QOB.AbstractOperator[lazy_term_op(b, factors) for (_, factors) in terms]
    return QOB.LazySum(ComplexF64, b, b, coeffs, ops)
end

function lazy_term_op(b::QOB.Basis, factors::Vector{SQA.NumericFactor})
    isempty(factors) && return QOB.sparse(one(b))
    m = factors[1][2]
    for k in 2:length(factors)
        m = m * factors[k][2]
    end
    return QOB.Operator(b, b, m)
end

function lazy_term_op(b::QOB.CompositeBasis, factors::Vector{SQA.NumericFactor})
    isempty(factors) && return QOB.LazyTensor(b, [1], (one(b.bases[1]),))
    length(factors) == 1 && return lazy_factor_op(b, factors[1])
    return foldl(*, QOB.AbstractOperator[lazy_factor_op(b, f) for f in factors])
end

function lazy_factor_op(b::QOB.CompositeBasis, factor::SQA.NumericFactor)
    slot, m = factor
    slot == 0 && return QOB.Operator(b, b, m)
    return SQA.with_subbasis(QuantumOpticsBackend(), b, slot) do sub
        QOB.LazyTensor(b, [slot], (QOB.Operator(sub, sub, m),))
    end
end

function SQA.numeric_time_dependent(
        ::QuantumOpticsBackend, b::QOB.Basis, coeffs::Vector{SQA.TDCoeff},
        ops::Vector{<:QOB.Operator},
    )
    fns = Function[td_function(c) for c in coeffs]
    return QOB.TimeDependentSum(ComplexF64, b, b, fns, ops)
end

td_function(c::ComplexF64) = t -> c
function td_function(@nospecialize(c::Function))
    SQA.tp_reads_p(c) && throw(
        ArgumentError(
            "solver-parameter (p, t) coefficients require the QuantumToolbox backend; " *
                "QuantumOptics time-dependent coefficients are functions of t only",
        ),
    )
    return c
end

SQA.numeric_expect(::QuantumOpticsBackend, numop::QOB.LazySum, state::QOB.LazyKet) =
    QOB.expect(numop, state)::ComplexF64
SQA.numeric_expect(::QuantumOpticsBackend, numop::QOB.AbstractOperator, states::AbstractVector) =
    QOB.expect(QOB.sparse(numop), states)

# QuantumOpticsBase exports these names; forwarding keeps `spre(a)` symbolic when both are loaded.
QOB.spre(A::SQA.QField) = SQA.spre(A)
QOB.spost(B::SQA.QField) = SQA.spost(B)
QOB.sprepost(A::SQA.QField, B::SQA.QField) = SQA.sprepost(A, B)
QOB.sprepost(A::SQA.QField, B::Number) = SQA.sprepost(A, B)
QOB.sprepost(A::Number, B::SQA.QField) = SQA.sprepost(A, B)
QOB.liouvillian(H::SQA.QField, J::AbstractVector{<:SQA.QField}; rates = nothing) =
    SQA.liouvillian(H, J; rates)

end
