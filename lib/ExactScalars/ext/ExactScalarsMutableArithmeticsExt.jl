module ExactScalarsMutableArithmeticsExt

using ExactScalars: ExactScalar, ScalarAccumulator, CNUM_ZERO, accumulate!, accumulate_sum, to_cnum
import MutableArithmetics as MA

MA.mutability(::Type{ExactScalar}) = MA.IsNotMutable()

const RingOp = Union{typeof(+), typeof(-), typeof(*)}

MA.promote_operation(::RingOp, ::Type{ExactScalar}, ::Type{ExactScalar}) = ExactScalar
MA.promote_operation(::RingOp, ::Type{ExactScalar}, ::Type{<:Number}) = ExactScalar
MA.promote_operation(::RingOp, ::Type{<:Number}, ::Type{ExactScalar}) = ExactScalar

MA.promote_operation(::typeof(sum), ::Type{<:AbstractArray{ExactScalar}}) = ExactScalar

function MA.operate(::typeof(sum), a::AbstractArray{ExactScalar}; init = CNUM_ZERO)
    init === CNUM_ZERO && return sum(a)
    return accumulate_sum(identity, a, to_cnum(init))
end

MA.mutability(::Type{ScalarAccumulator}) = MA.IsMutable()

function MA.operate!(::typeof(MA.add_mul), acc::ScalarAccumulator, a::ExactScalar)
    return accumulate!(acc, a)
end
function MA.operate!(::typeof(MA.add_mul), acc::ScalarAccumulator, a::ExactScalar, b::ExactScalar)
    return accumulate!(acc, a, b)
end

end
