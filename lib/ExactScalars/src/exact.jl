"""
    ExactComplex
    BigExactComplex

The two tiers of exact numbers, `GaussianRational{Int}` and `GaussianRational{BigInt}`.

Exactness is a property of the type: an exact value is a `GaussianRational`, and a
`ComplexF64` is always inexact. Every function that can produce an exact scalar takes the
exact type `E` of its tier. Arithmetic in `ExactComplex` is checked and throws
`OverflowError`; `tiered` (`scalar.jl`) catches that and redoes the whole computation in
`BigExactComplex`, so the steps must not mutate their inputs. A result returns to
`ExactComplex` whenever every scalar fits.
"""
const ExactComplex = GaussianRational{Int}

"""
    BigExactComplex

Arbitrary-precision Gaussian rational tier `GaussianRational{BigInt}`, used automatically
when small-tier [`ExactComplex`](@ref) arithmetic overflows `Int`.
"""
const BigExactComplex = GaussianRational{BigInt}
const ExactGaussian = Union{ExactComplex, BigExactComplex}
const CoeffScalar = Union{ComplexF64, ExactComplex, BigExactComplex}
const NativeScalar = Union{ComplexF64, ExactComplex}
const RawExpression = SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}

const FLOAT_DENOMINATOR = 0

@inline holds_float(s::ExactGaussian) = s.den == FLOAT_DENOMINATOR

@inline pack_scalar(::Type{E}, z::E) where {E <: ExactGaussian} = z
@inline pack_scalar(::Type{GaussianRational{T}}, z::ComplexF64) where {T} = unsafe_gaussian(
    T(reinterpret(Int, real(z))), T(reinterpret(Int, imag(z))), T(FLOAT_DENOMINATOR),
)
@inline function unpack_scalar(s::ExactGaussian)
    holds_float(s) || return s
    return ComplexF64(reinterpret(Float64, Int(s.re)), reinterpret(Float64, Int(s.im)))
end

@inline rebind_slot(::Type{E}, s::E) where {E <: ExactGaussian} = s
@inline rebind_slot(::Type{E}, s::ExactGaussian) where {E <: ExactGaussian} =
    pack_scalar(E, as_tier(E, unpack_scalar(s)))
@inline slot_iszero(s::ExactGaussian) = holds_float(s) ? iszero(unpack_scalar(s)) : iszero(s)

@inline normalize_scalar(z::ComplexF64) = z + complex(0.0, 0.0)
@inline normalize_scalar(z::ExactGaussian) = z

@inline fits_small(x::Union{Int128, BigInt}) = typemin(Int) < x <= typemax(Int)
@inline fits_small(x::Union{Rational{Int128}, Rational{BigInt}}) =
    fits_small(numerator(x)) && fits_small(denominator(x))
@inline fits_small(z::BigExactComplex) = fits_small(z.re) && fits_small(z.im) && fits_small(z.den)

@inline as_tier(::Type{E}, z::E) where {E <: ExactGaussian} = z
@inline as_tier(::Type{BigExactComplex}, z::ExactComplex) = BigExactComplex(z)
@inline as_tier(::Type{<:ExactGaussian}, x) = x
@inline function as_tier(::Type{ExactComplex}, z::BigExactComplex)
    fits_small(z) || throw(OverflowError("exact scalar exceeds Int"))
    return unsafe_gaussian(Int(z.re), Int(z.im), Int(z.den))
end

@inline to_float_scalar(z::ComplexF64) = z
@inline to_float_scalar(z::ExactGaussian) = ComplexF64(z)

@inline scalar_mul(a::GaussianRational{T}, b::GaussianRational{T}) where {T} = a * b
@inline scalar_mul(a::ComplexF64, b::CoeffScalar) = normalize_scalar(a * to_float_scalar(b))
@inline scalar_mul(a::ExactGaussian, b::ComplexF64) = normalize_scalar(to_float_scalar(a) * b)
@inline scalar_add(a::GaussianRational{T}, b::GaussianRational{T}) where {T} = a + b
@inline scalar_add(a::ComplexF64, b::CoeffScalar) = normalize_scalar(a + to_float_scalar(b))
@inline scalar_add(a::ExactGaussian, b::ComplexF64) = normalize_scalar(to_float_scalar(a) + b)

@inline function scalar_isless(a::ExactComplex, b::ExactComplex)::Bool
    lhs_re, rhs_re = widemul(a.re, b.den), widemul(b.re, a.den)
    lhs_re != rhs_re && return lhs_re < rhs_re
    return widemul(a.im, b.den) < widemul(b.im, a.den)
end

@inline function scalar_isless(a::CoeffScalar, b::CoeffScalar)::Bool
    ra, rb = real(a), real(b)
    isequal(ra, rb) || return isless(ra, rb)
    return isless(imag(a), imag(b))
end

@inline function binary_pow(mul::F, one_val::T, base::T, n::Int)::T where {F, T}
    n == 0 && return one_val
    n == 1 && return base
    result = one_val
    b = base
    k = n
    while k > 0
        isodd(k) && (result = mul(result, b))
        k >>= 1
        k > 0 && (b = mul(b, b))
    end
    return result
end
