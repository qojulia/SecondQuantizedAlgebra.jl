struct Unchecked end

"""
    GaussianRational{T <: Union{Int, BigInt}}
    GaussianRational(re, im = 0)

Exact Gaussian rational ``(a + b i) / d`` in ``\\mathbb{Q}(i)`` with positive denominator
and ``\\gcd(a, b, d) = 1``.

The small tier (`T = Int`) uses checked arithmetic and overflows cleanly to `BigInt` when
constructed via `GaussianRational(re, im)` or inside [`ExactScalar`](@ref). It is a dedicated
storage type rather than a `Number` subtype so it avoids SymbolicUtils method invalidations.

# Examples

```jldoctest
julia> using ExactScalars: GaussianRational

julia> z = GaussianRational(1 // 2, 3 // 4)
1//2 + 3//4*im

julia> z * conj(z)
13//16 + 0//1*im
```

See also [`ExactScalar`](@ref), [`evaluate`](@ref).
"""
struct GaussianRational{T <: Union{Int, BigInt}}
    re::T
    im::T
    den::T

    GaussianRational{T}(::Unchecked, re::T, im::T, den::T) where {T <: Union{Int, BigInt}} =
        new{T}(re, im, den)
end

@inline unsafe_gaussian(re::T, im::T, den::T) where {T <: Union{Int, BigInt}} =
    GaussianRational{T}(Unchecked(), re, im, den)

@inline is_edge(x::Int) = x == typemin(Int)
@inline is_edge(::BigInt) = false

@inline function normalized(re::T, im::T, den::T) where {T}
    isone(den) && return unsafe_gaussian(re, im, den)
    g = gcd(gcd(re, im), den)
    isone(g) && return unsafe_gaussian(re, im, den)
    return unsafe_gaussian(div(re, g), div(im, g), div(den, g))
end

@inline overflow_result(z::GaussianRational, overflow::Bool) =
    overflow ? throw(OverflowError("Gaussian rational exceeds Int")) : z

@inline function field(::Type{Int}, x::Integer)
    typemin(Int) < x <= typemax(Int) || throw(OverflowError("Gaussian rational exceeds Int"))
    return Int(x)
end
@inline field(::Type{BigInt}, x::Integer) = BigInt(x)

GaussianRational{T}(re::Integer, im::Integer) where {T} =
    unsafe_gaussian(field(T, re), field(T, im), one(T))
function GaussianRational{T}(re::Rational, im::Rational) where {T}
    (iszero(denominator(re)) || iszero(denominator(im))) && throw(DivideError())
    a, b = field(T, denominator(re)), field(T, denominator(im))
    g = gcd(a, b)
    den, o1 = Base.mul_with_overflow(div(a, g), b)
    r, o2 = Base.mul_with_overflow(field(T, numerator(re)), div(b, g))
    i, o3 = Base.mul_with_overflow(field(T, numerator(im)), div(a, g))
    overflow = o1 | o2 | o3 | is_edge(den) | is_edge(r) | is_edge(i)
    return overflow_result(overflow ? unsafe_gaussian(r, i, den) : normalized(r, i, den), overflow)
end
GaussianRational{T}(re::Union{Integer, Rational}, im::Union{Integer, Rational}) where {T} =
    GaussianRational{T}(re // 1, im // 1)
GaussianRational{T}(re::Union{Integer, Rational}) where {T} =
    GaussianRational{T}(re, zero(re))
GaussianRational{T}(z::Complex{<:Union{Integer, Rational}}) where {T} =
    GaussianRational{T}(real(z), imag(z))
GaussianRational{BigInt}(z::GaussianRational{Int}) =
    unsafe_gaussian(BigInt(z.re), BigInt(z.im), BigInt(z.den))

GaussianRational(z::GaussianRational) = z
function GaussianRational(re::Union{Integer, Rational}, im::Union{Integer, Rational} = 0)
    if re isa BigInt || im isa BigInt || re isa Rational{BigInt} || im isa Rational{BigInt}
        return GaussianRational{BigInt}(re, im)
    end
    try
        return GaussianRational{Int}(re, im)
    catch err
        err isa OverflowError || rethrow()
        return GaussianRational{BigInt}(re, im)
    end
end
GaussianRational(z::Complex{<:Union{Integer, Rational}}) = GaussianRational(real(z), imag(z))

Base.zero(::Type{GaussianRational{T}}) where {T} = unsafe_gaussian(zero(T), zero(T), one(T))
Base.one(::Type{GaussianRational{T}}) where {T} = unsafe_gaussian(one(T), zero(T), one(T))
Base.zero(z::GaussianRational) = zero(typeof(z))
Base.one(z::GaussianRational) = one(typeof(z))
Base.iszero(z::GaussianRational) = iszero(z.re) && iszero(z.im)
Base.isone(z::GaussianRational) = isone(z.re) && iszero(z.im) && isone(z.den)
Base.isreal(z::GaussianRational) = iszero(z.im)
Base.real(z::GaussianRational) = z.re // z.den
Base.imag(z::GaussianRational) = z.im // z.den

@inline function reduce_int128(re::Int128, im::Int128, den::Int128)
    if den < 0
        re = -re
        im = -im
        den = -den
    end
    g = gcd(gcd(re, im), den)
    if !isone(g)
        re = div(re, g)
        im = div(im, g)
        den = div(den, g)
    end
    if typemin(Int) < re <= typemax(Int) && typemin(Int) < im <= typemax(Int) &&
            typemin(Int) < den <= typemax(Int)
        return (unsafe_gaussian(Int(re), Int(im), Int(den)), false)
    end
    return (unsafe_gaussian(0, 0, 1), true)
end

@inline function mul_checked(a::GaussianRational{Int}, b::GaussianRational{Int})
    rr, o1 = Base.mul_with_overflow(a.re, b.re)
    ii, o2 = Base.mul_with_overflow(a.im, b.im)
    ri, o3 = Base.mul_with_overflow(a.re, b.im)
    ir, o4 = Base.mul_with_overflow(a.im, b.re)
    re, o5 = Base.sub_with_overflow(rr, ii)
    im, o6 = Base.add_with_overflow(ri, ir)
    den, o7 = Base.mul_with_overflow(a.den, b.den)
    overflow = o1 | o2 | o3 | o4 | o5 | o6 | o7 | is_edge(re) | is_edge(im) | is_edge(den)
    overflow || return (normalized(re, im, den), false)
    return reduce_int128(
        widemul(a.re, b.re) - widemul(a.im, b.im),
        widemul(a.re, b.im) + widemul(a.im, b.re),
        widemul(a.den, b.den),
    )
end

@inline function mul_checked(a::GaussianRational{BigInt}, b::GaussianRational{BigInt})
    re = a.re * b.re - a.im * b.im
    im = a.re * b.im + a.im * b.re
    den = a.den * b.den
    return (normalized(re, im, den), false)
end

@inline function add_checked(a::GaussianRational{Int}, b::GaussianRational{Int})
    if a.den == b.den
        re, o1 = Base.add_with_overflow(a.re, b.re)
        im, o2 = Base.add_with_overflow(a.im, b.im)
        overflow = o1 | o2 | is_edge(re) | is_edge(im)
        overflow || return (normalized(re, im, a.den), false)
        return reduce_int128(Int128(a.re) + Int128(b.re), Int128(a.im) + Int128(b.im), Int128(a.den))
    end
    g = gcd(a.den, b.den)
    da, db = div(a.den, g), div(b.den, g)
    x1, o1 = Base.mul_with_overflow(a.re, db)
    x2, o2 = Base.mul_with_overflow(b.re, da)
    y1, o3 = Base.mul_with_overflow(a.im, db)
    y2, o4 = Base.mul_with_overflow(b.im, da)
    re, o5 = Base.add_with_overflow(x1, x2)
    im, o6 = Base.add_with_overflow(y1, y2)
    den, o7 = Base.mul_with_overflow(a.den, db)
    overflow = o1 | o2 | o3 | o4 | o5 | o6 | o7 | is_edge(re) | is_edge(im) | is_edge(den)
    overflow || return (normalized(re, im, den), false)
    return reduce_int128(
        widemul(a.re, db) + widemul(b.re, da),
        widemul(a.im, db) + widemul(b.im, da),
        widemul(a.den, db),
    )
end

@inline function add_checked(a::GaussianRational{BigInt}, b::GaussianRational{BigInt})
    if a.den == b.den
        return (normalized(a.re + b.re, a.im + b.im, a.den), false)
    end
    g = gcd(a.den, b.den)
    da, db = div(a.den, g), div(b.den, g)
    return (normalized(a.re * db + b.re * da, a.im * db + b.im * da, a.den * db), false)
end

@inline Base.:*(a::GaussianRational{T}, b::GaussianRational{T}) where {T} =
    overflow_result(mul_checked(a, b)...)
@inline Base.:+(a::GaussianRational{T}, b::GaussianRational{T}) where {T} =
    overflow_result(add_checked(a, b)...)
@inline Base.:-(z::GaussianRational) = unsafe_gaussian(-z.re, -z.im, z.den)
@inline Base.:-(a::GaussianRational{T}, b::GaussianRational{T}) where {T} = a + (-b)
@inline Base.conj(z::GaussianRational) = unsafe_gaussian(z.re, -z.im, z.den)

function Base.inv(z::GaussianRational{Int})
    iszero(z) && throw(DivideError())
    if iszero(z.im)
        return z.re > 0 ? unsafe_gaussian(z.den, 0, z.re) : unsafe_gaussian(-z.den, 0, -z.re)
    elseif iszero(z.re)
        return z.im > 0 ? unsafe_gaussian(0, -z.den, z.im) : unsafe_gaussian(0, z.den, -z.im)
    end
    r2, o1 = Base.mul_with_overflow(z.re, z.re)
    i2, o2 = Base.mul_with_overflow(z.im, z.im)
    den, o3 = Base.add_with_overflow(r2, i2)
    re, o4 = Base.mul_with_overflow(z.den, z.re)
    im, o5 = Base.mul_with_overflow(z.den, z.im)
    overflow = o1 | o2 | o3 | o4 | o5 | is_edge(den) | is_edge(re) | is_edge(im)
    overflow || return normalized(re, -im, den)
    res, still_overflow = reduce_int128(
        widemul(z.den, z.re),
        -widemul(z.den, z.im),
        widemul(z.re, z.re) + widemul(z.im, z.im),
    )
    return overflow_result(res, still_overflow)
end

function Base.inv(z::GaussianRational{BigInt})
    iszero(z) && throw(DivideError())
    if iszero(z.im)
        return z.re > 0 ? unsafe_gaussian(z.den, zero(BigInt), z.re) :
            unsafe_gaussian(-z.den, zero(BigInt), -z.re)
    elseif iszero(z.re)
        return z.im > 0 ? unsafe_gaussian(zero(BigInt), -z.den, z.im) :
            unsafe_gaussian(zero(BigInt), z.den, -z.im)
    end
    den = z.re * z.re + z.im * z.im
    return normalized(z.den * z.re, -(z.den * z.im), den)
end

function Base.:^(z::GaussianRational, n::Integer)
    if n < 0
        if n isa Base.BitSigned && n == typemin(n)
            throw(OverflowError("exact power with exponent typemin"))
        end
        return inv(z)^(-n)
    end
    n == 0 && return one(z)
    result = isodd(n) ? z : one(z)
    base = z
    n >>= 1
    while n > 0
        base *= base
        isodd(n) && (result *= base)
        n >>= 1
    end
    return result
end

Base.:(==)(a::GaussianRational, b::GaussianRational) =
    a.re == b.re && a.im == b.im && a.den == b.den
Base.isequal(a::GaussianRational, b::GaussianRational) = a == b
Base.:(==)(a::GaussianRational, b::ComplexF64) = Complex(real(a), imag(a)) == b
Base.:(==)(a::ComplexF64, b::GaussianRational) = b == a
Base.isequal(a::GaussianRational, b::ComplexF64) = isequal(Complex(real(a), imag(a)), b)
Base.isequal(a::ComplexF64, b::GaussianRational) = isequal(b, a)
Base.hash(z::GaussianRational, h::UInt) =
    isone(z.den) ? hash(Complex(z.re, z.im), h) : hash(Complex(real(z), imag(z)), h)

Base.abs2(z::GaussianRational{Int}) =
    (widemul(z.re, z.re) + widemul(z.im, z.im)) // widemul(z.den, z.den)
Base.abs2(z::GaussianRational{BigInt}) = (z.re^2 + z.im^2) // z.den^2
Base.abs(z::GaussianRational) = abs(ComplexF64(z))
Base.Complex{Float64}(z::GaussianRational) =
    ComplexF64(Float64(z.re // z.den), Float64(z.im // z.den))

Base.show(io::IO, z::GaussianRational) = show(io, Complex(real(z), imag(z)))
