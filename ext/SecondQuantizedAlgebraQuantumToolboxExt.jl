module SecondQuantizedAlgebraQuantumToolboxExt

import SecondQuantizedAlgebra as SQA
using SecondQuantizedAlgebra: QuantumToolboxBackend
import QuantumToolbox as QTB
import SciMLOperators as SO
import SparseArrays: SparseMatrixCSC, nonzeros, nzrange, rowvals
import LinearAlgebra: dot

const QTBDims = Union{Integer, AbstractVector{<:Integer}, Tuple{Vararg{T}} where {T <: Integer}}

qtb_dims(N::Integer) = Int(N)
qtb_dims(ds::Tuple{Integer}) = Int(ds[1])
qtb_dims(ds::Tuple{Vararg{Integer}}) = map(Int, ds)
qtb_dims(ds::AbstractVector{<:Integer}) = length(ds) == 1 ? Int(ds[1]) : Tuple(Int.(ds))
qtb_dims(ds::Tuple) = throw(ArgumentError("QuantumToolbox dimensions must be integers, got $ds"))
qtb_dims(ds) = qtb_dims(Tuple(ds))

super_dimensions(basis) = QTB.Dimensions(QTB.LiouvilleSpace(QTB.Dimensions(qtb_dims(basis))))

SQA.numeric_basis(::QuantumToolboxBackend, ::SQA.FockSpace, N) = Int(N) + 1
SQA.numeric_basis(::QuantumToolboxBackend, h::SQA.NLevelSpace, _) = Int(h.n)
SQA.numeric_basis(::QuantumToolboxBackend, ::SQA.PauliSpace, _) = 2
SQA.numeric_basis(::QuantumToolboxBackend, ::SQA.SpinSpace, s) = Int(2s + 1)
SQA.numeric_basis(::QuantumToolboxBackend, ::SQA.PhaseSpace, N) = Int(N) + 1
function SQA.numeric_basis(be::QuantumToolboxBackend, h::SQA.ProductSpace, dims)
    SQA.check_product_dims(h, dims)
    return ntuple(i -> Int(SQA.numeric_basis(be, h.spaces[i], dims[i])), length(h.spaces))
end

SQA.numeric_basis(d::QTBDims) = d
SQA.numeric_basis(o::QTB.AbstractQuantumObject{QTB.Bra}) = qtb_dims(o.dims[2])
SQA.numeric_basis(o::QTB.AbstractQuantumObject) = qtb_dims(o.dims[1])

SQA.numeric_backend(::Union{QTBDims, QTB.AbstractQuantumObject}) = QuantumToolboxBackend()

SQA.numeric_subbases(::QuantumToolboxBackend, N::Integer) = (Int(N),)
SQA.numeric_subbases(::QuantumToolboxBackend, ds::Tuple{Vararg{Integer}}) = map(Int, ds)
SQA.numeric_subbases(::QuantumToolboxBackend, ds::Vector{Int}) = ds
SQA.numeric_subbases(::QuantumToolboxBackend, ds::AbstractVector{<:Integer}) = Int.(ds)

SQA.numeric_wrap(::QuantumToolboxBackend, basis, data::SparseMatrixCSC{ComplexF64, Int}) =
    QTB.Qobj(data; type = QTB.Operator(), dims = qtb_dims(basis))
SQA.numeric_wrap_superoperator(::QuantumToolboxBackend, basis, data::SparseMatrixCSC{ComplexF64, Int}) =
    QTB.Qobj(data, QTB.SuperOperator(), super_dimensions(basis))
SQA.numeric_matrix(::QuantumToolboxBackend, op::QTB.QuantumObject) = op.data

SQA.numeric_lazy(be::QuantumToolboxBackend, basis, terms::Vector{SQA.LazyTerm}) =
    QTB.QobjEvo(SQA.numeric_wrap(be, basis, SQA.assemble_sparse(be, basis, terms)))

native_coefficient(c::Number) = (p, t) -> c
native_coefficient(f::Function) = SQA.lift_pt(f)

function native_time_operator(coefficients, operators)
    entries = Tuple((op, native_coefficient(c)) for (c, op) in zip(coefficients, operators))
    op = first(operators)
    return QTB.QobjEvo(entries)::QTB.QuantumObjectEvolution{typeof(op.type), typeof(op.dimensions)}
end

SQA.numeric_time_dependent(
    ::QuantumToolboxBackend, basis, coeffs::Vector{SQA.TDCoeff},
    ops::Vector{<:QTB.QuantumObject},
) = native_time_operator(coeffs, ops)

SQA.numeric_scaled_td(::QuantumToolboxBackend, op::QTB.QuantumObject, f) =
    QTB.QobjEvo(op, SQA.lift_pt(f))

SQA.auto_time_parameters(::QuantumToolboxBackend) = true
SQA.apply_op_type(::QuantumToolboxBackend, op::QTB.QuantumObject, ::typeof(SO.concretize)) = op.data

qtb_eager(op::QTB.QuantumObjectEvolution) =
    QTB.Qobj(SO.concretize(op.data), QTB.Operator(), op.dimensions)

function trace_product(A::SparseMatrixCSC, ρ::AbstractMatrix)
    value = 0.0im
    rows = rowvals(A)
    vals = nonzeros(A)
    for j in axes(A, 2), p in nzrange(A, j)
        value += vals[p] * ρ[j, rows[p]]
    end
    return value
end
function trace_product(A::AbstractMatrix, ρ::AbstractMatrix)
    value = 0.0im
    for j in axes(A, 2), i in axes(A, 1)
        value += A[i, j] * ρ[j, i]
    end
    return value
end

SQA.numeric_expect(
    be::QuantumToolboxBackend, numop::QTB.QuantumObjectEvolution, state::QTB.QuantumObject,
) = SQA.numeric_expect(be, qtb_eager(numop), state)
SQA.numeric_expect(
    be::QuantumToolboxBackend, numop::QTB.QuantumObjectEvolution,
    states::AbstractVector{<:QTB.QuantumObject},
) = SQA.numeric_expect(be, qtb_eager(numop), states)
SQA.numeric_expect(
    ::QuantumToolboxBackend, numop::QTB.QuantumObject{QTB.Operator}, state::QTB.QuantumObject{QTB.Ket},
) = ComplexF64(dot(state.data, numop.data, state.data))
SQA.numeric_expect(
    be::QuantumToolboxBackend, numop::QTB.QuantumObject{QTB.Operator}, state::QTB.QuantumObject{QTB.Bra},
) = SQA.numeric_expect(be, numop, adjoint(state))
SQA.numeric_expect(
    ::QuantumToolboxBackend, numop::QTB.QuantumObject{QTB.Operator}, state::QTB.QuantumObject{QTB.Operator},
) = ComplexF64(trace_product(numop.data, state.data))
SQA.numeric_expect(::QuantumToolboxBackend, numop, state::QTB.QuantumObject) =
    ComplexF64(QTB.expect(numop, state))

# QuantumToolbox exports these names; forwarding keeps `spre(a)` symbolic when both are loaded.
QTB.spre(A::SQA.QField) = SQA.spre(A)
QTB.spost(B::SQA.QField) = SQA.spost(B)
QTB.sprepost(A::SQA.QField, B::SQA.QField) = SQA.sprepost(A, B)
QTB.sprepost(A::SQA.QField, B::Number) = SQA.sprepost(A, B)
QTB.sprepost(A::Number, B::SQA.QField) = SQA.sprepost(A, B)
QTB.liouvillian(H::SQA.QField, c_ops::AbstractVector{<:SQA.QField}) = SQA.liouvillian(H, c_ops)
QTB.liouvillian(H::SQA.QField, c_ops::Tuple{Vararg{SQA.QField}}) = SQA.liouvillian(H, collect(c_ops))

end
