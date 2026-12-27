module ExactCoefficientsMutableArithmeticsExt

using ExactCoefficients: Coeff, CoeffAccumulator, CNUM_ZERO, accumulate!, build, to_cnum
import MutableArithmetics as MA

MA.mutability(::Type{Coeff}) = MA.IsNotMutable()

MA.promote_operation(::typeof(+), ::Type{Coeff}, ::Type{Coeff}) = Coeff
MA.promote_operation(::typeof(-), ::Type{Coeff}, ::Type{Coeff}) = Coeff
MA.promote_operation(::typeof(*), ::Type{Coeff}, ::Type{Coeff}) = Coeff
MA.promote_operation(::typeof(+), ::Type{Coeff}, ::Type{<:Number}) = Coeff
MA.promote_operation(::typeof(+), ::Type{<:Number}, ::Type{Coeff}) = Coeff
MA.promote_operation(::typeof(-), ::Type{Coeff}, ::Type{<:Number}) = Coeff
MA.promote_operation(::typeof(-), ::Type{<:Number}, ::Type{Coeff}) = Coeff
MA.promote_operation(::typeof(*), ::Type{Coeff}, ::Type{<:Number}) = Coeff
MA.promote_operation(::typeof(*), ::Type{<:Number}, ::Type{Coeff}) = Coeff

MA.promote_operation(::typeof(sum), ::Type{<:AbstractArray{Coeff}}) = Coeff

function MA.operate(::typeof(sum), a::AbstractArray{Coeff}; init = CNUM_ZERO)
    isempty(a) && return to_cnum(init)
    acc = CoeffAccumulator(min(length(a), 64))
    init === CNUM_ZERO || accumulate!(acc, to_cnum(init))
    @inbounds for x in a
        accumulate!(acc, x)
    end
    return build(acc)
end

MA.mutability(::Type{CoeffAccumulator}) = MA.IsMutable()

function MA.operate!(::typeof(MA.add_mul), acc::CoeffAccumulator, a::Coeff)
    return accumulate!(acc, a)
end
function MA.operate!(::typeof(MA.add_mul), acc::CoeffAccumulator, a::Coeff, b::Coeff)
    return accumulate!(acc, a, b)
end

end
