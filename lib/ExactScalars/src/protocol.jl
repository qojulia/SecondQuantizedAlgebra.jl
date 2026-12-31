# Non-Number scalar protocol, direct printing, Symbolics verb boundary, and sealed
# behavioral APIs for `ExactScalars.ExactScalar`.

#########################
#  Non-Number Scalar Protocol (Zero SymbolicUtils Invalidations)
#########################

for T in (ExactGaussian, Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic)
    @eval Base.promote_rule(::Type{ExactScalar}, ::Type{<:$T}) = ExactScalar
end
for T in (Num, Complex{Num}, SymbolicUtils.BasicSymbolic)
    @eval Base.promote_rule(::Type{<:$T}, ::Type{ExactScalar}) = ExactScalar
end
for T in (Number, Num, Complex{Num}, SymbolicUtils.BasicSymbolic)
    @eval Base.promote_rule(::Type{<:ExactGaussian}, ::Type{<:$T}) = ExactScalar
    @eval Base.promote_rule(::Type{<:$T}, ::Type{<:ExactGaussian}) = ExactScalar
end

Base.eltype(::Type{ExactScalar}) = ExactScalar
Base.eltype(::ExactScalar) = ExactScalar
Base.isreal(c::ExactScalar) = cnum_is_real(c)

Base.isfinite(::GaussianRational) = true
function Base.isfinite(c::ExactScalar)
    t = coeff_tail(c)
    t isa Native && return isfinite(native_scalar(c))
    t isa Poly && return csr_isfinite(t)
    t isa RatFunc && return csr_isfinite(t.num)
    return !has_subterm(
        x -> x isa RawExpression && is_float_const(x) && !isfinite(const_complex(x)), t.expr,
    )
end

for op in (:isequal, :(==))
    @eval begin
        Base.$op(a::ExactScalar, b::GaussianRational) = isequal(a, scalar_coeff(b))
        Base.$op(a::GaussianRational, b::ExactScalar) = isequal(scalar_coeff(a), b)
    end
end

for op in (:+, :-)
    @eval begin
        Base.$op(c::ExactScalar, J::LinearAlgebra.UniformScaling) = $op(c, to_cnum(J.λ))
        Base.$op(J::LinearAlgebra.UniformScaling, c::ExactScalar) = $op(to_cnum(J.λ), c)
    end
end

function poly_den_lcm(scalars::Vector{E})::BigInt where {E <: ExactGaussian}
    d_lcm = one(BigInt)
    @inbounds for s in scalars
        d = s.den
        isone(d) || (d_lcm = lcm(d_lcm, BigInt(d)))
    end
    return d_lcm
end

function poly_clear_den(p::Poly)::ExactScalar
    nv = length(p.vars)
    min_exps = zeros(Rational{Int}, nv)
    @inbounds for k in eachindex(p.var_ids)
        vid = Int(p.var_ids[k])
        iszero(p.var_flags[vid] & (VAR_PHASE | VAR_RADICAL)) || continue
        e = p.exps[k]
        e < min_exps[vid] && (min_exps[vid] = e)
    end
    syms, exps = RawExpression[], Rational{Int}[]
    @inbounds for v in 1:nv
        e = min_exps[v]
        if e < 0 && isone(denominator(e))
            push!(syms, p.vars[v])
            push!(exps, -e)
        end
    end
    d_lcm = csr_has_float(p) ? one(BigInt) : poly_den_lcm(p.scalars)
    isempty(syms) && isone(d_lcm) && return CNUM_ONE
    d_scalar = isone(d_lcm) ? CNUM_ONE : scalar_coeff(unsafe_gaussian(d_lcm, zero(BigInt), one(BigInt)))
    isempty(syms) && return d_scalar
    mono = csr_single_term_coeff(EXACT_ONE, syms, exps)
    return isone(d_lcm) ? mono : d_scalar * mono
end

function Base.numerator(c::ExactScalar)::ExactScalar
    iszero(c) && return CNUM_ZERO
    t = coeff_tail(c)
    if t isa Native
        z = native_scalar(c)
        (z isa ComplexF64 || isone(z.den)) && return c
        return native(unsafe_gaussian(z.re, z.im, 1))
    elseif t isa Poly
        den = poly_clear_den(t)
        return isone(den) ? c : c * den
    elseif t isa RatFunc
        p_den = poly_clear_den(t.num)
        num_c = from_csr_poly(t.num)
        return isone(p_den) ? num_c : num_c * p_den
    end
    return c
end

function Base.denominator(c::ExactScalar)::ExactScalar
    iszero(c) && return CNUM_ONE
    t = coeff_tail(c)
    if t isa Native
        z = native_scalar(c)
        (z isa ComplexF64 || isone(z.den)) && return CNUM_ONE
        return native(unsafe_gaussian(z.den, 0, 1))
    elseif t isa Poly
        return poly_clear_den(t)
    elseif t isa RatFunc
        p_den = poly_clear_den(t.num)
        rf_den = from_csr_poly(den_product_poly(t.den))
        return isone(p_den) ? rf_den : p_den * rf_den
    end
    return CNUM_ONE
end

#########################
#  Direct Printing & Symbolic Projection
#########################

"""
    to_symbolic(c::ExactScalar) -> BasicSymbolic{SymReal}

Lower `c` to a single `SymbolicUtils.BasicSymbolic{SymReal}` expression without splitting
complex parameters into separate real and imaginary parts.

See also [`to_num`](@ref), [`ExactScalar`](@ref).
"""
to_symbolic(c::ExactScalar)::RawExpression = raw_tail(c)

print_exact_real(io::IO, num::Integer, den::Integer) =
    isone(den) ? print(io, num) : print(io, num, "//", den)

function print_exact_imag(io::IO, val::Integer, den::Integer)
    !isone(den) && return print(io, "(", val, "//", den, ")im")
    val == 1 && return print(io, "im")
    val == -1 && return print(io, "-im")
    return print(io, val, "im")
end

function print_native_coeff(io::IO, z::ExactComplex)
    iszero(z.im) && return print_exact_real(io, z.re, z.den)
    iszero(z.re) && return print_exact_imag(io, z.im, z.den)
    print_exact_real(io, z.re, z.den)
    print(io, z.im > 0 ? " + " : " - ")
    print_exact_imag(io, abs(z.im), z.den)
    return
end

function print_native_coeff(io::IO, z::ComplexF64)
    r, i = real(z), imag(z)
    iszero(i) && return print(io, r)
    iszero(r) && return print(io, i, "im")
    print(io, r, i < 0 ? " - " : " + ", abs(i), "im")
    return
end

@inline needs_im_parens_num(x::Num) =
    is_call_of(SymbolicUtils.unwrap(x), +) || is_call_of(SymbolicUtils.unwrap(x), /)

function print_num_part(io::IO, x::Num, brace::Bool)
    brace && write(io, "(")
    print(io, x)
    brace && write(io, ")")
    return
end

function print_complex_num(io::IO, c::Complex{Num})
    re, im_ = real(c), imag(c)
    iszero_num(im_) && return print(io, re)
    if iszero_num(re)
        isequal(im_, NUM_ONE) && return write(io, "im")
        isequal(im_, NUM_NEG_ONE) && return write(io, "-im")
        print_num_part(io, im_, needs_im_parens_num(im_))
        write(io, "im")
        return
    end
    print_num_part(io, re, is_call_of(SymbolicUtils.unwrap(re), +))
    write(io, " + ")
    print_num_part(io, im_, needs_im_parens_num(im_))
    write(io, "im")
    return
end

print_poly_coeff(io::IO, t::Poly) =
    csr_has_complex_atom(t) ? print(io, poly_to_raw(t)) : print_complex_num(io, poly_to_num(t))

@inline scalar_has_both_parts(z::ComplexF64)::Bool = !iszero(real(z)) && !iszero(imag(z))
@inline scalar_has_both_parts(z::ExactGaussian)::Bool = !iszero(z.re) && !iszero(z.im)

function print_ratfunc(io::IO, r::RatFunc)
    num_c = from_csr_poly(r.num)
    num_needs_parens = poly_nterms(r.num) > 1 ||
        (poly_nterms(r.num) == 1 && !csr_has_complex_atom(r.num) && scalar_has_both_parts(csr_term_scalar(r.num, 1)))
    num_needs_parens && write(io, "(")
    show(io, num_c)
    num_needs_parens && write(io, ")")
    write(io, " / ")
    multi_den = length(r.den) > 1
    multi_den && write(io, "(")
    for (idx, (f, e)) in enumerate(r.den)
        idx > 1 && write(io, " * ")
        write(io, "(")
        print_poly_coeff(io, f)
        write(io, ")")
        e > 1 && print(io, "^", e)
    end
    multi_den && write(io, ")")
    return
end

function Base.show(io::IO, c::ExactScalar)
    t = coeff_tail(c)
    t isa Native && return print_native_coeff(io, native_scalar(c))
    t isa RatFunc && return print_ratfunc(io, t)
    t isa RawSymbolicCoeff && return print(io, t.expr)
    return print_poly_coeff(io, t)
end

Base.show(io::IO, ::MIME"text/plain", c::ExactScalar) = show(io, c)

#########################
#  Symbolics Verb Boundary
#########################

Symbolics.expand(c::ExactScalar; kwargs...) =
    is_raw_coeff(c) ? cnum(Symbolics.expand(num_real(c)), Symbolics.expand(num_imag(c))) : c

function collect_get_variables!(vars, p::Poly, varlist...; kwargs...)
    for s in p.vars
        (is_radical_atom(s) || is_pi_atom(s)) && continue
        Symbolics.get_variables!(vars, s, varlist...; kwargs...)
    end
    return vars
end

function Symbolics.get_variables!(vars, c::ExactScalar, varlist...; kwargs...)
    t = coeff_tail(c)
    t isa Native && return vars
    t isa Poly && return collect_get_variables!(vars, t, varlist...; kwargs...)
    if t isa RatFunc
        collect_get_variables!(vars, t.num, varlist...; kwargs...)
        for (f, _) in t.den
            collect_get_variables!(vars, f, varlist...; kwargs...)
        end
        return vars
    end
    Symbolics.get_variables!(vars, t.expr, varlist...; kwargs...)
    return vars
end

Symbolics.get_variables(c::ExactScalar, varlist...; kwargs...) =
    Symbolics.get_variables!(RawExpression[], c, varlist...; kwargs...)

Symbolics.build_function(c::ExactScalar, args...; kwargs...) =
    Symbolics.build_function(isreal(c) ? num_real(c) : to_num(c), args...; kwargs...)

#########################
#  Sealed Behavioral Public APIs
#########################

"""
    has_symbolic_complex(c::ExactScalar) -> Bool

Whether `c` is a polynomial containing a non-real, non-phase symbolic atom (such as
`@variables z::Number`), whose single-tree symbolic form is `to_symbolic(c)` rather than
split `real(z) + im*imag(z)`.
"""
@inline function has_symbolic_complex(c::ExactScalar)::Bool
    t = coeff_tail(c)
    t isa Poly && return csr_has_complex_atom(t)
    t isa RatFunc && return ratfunc_has_complex_atom(t)
    return false
end

"""
    has_float(c::ExactScalar) -> Bool

Whether `c` contains any inexact floating-point scalar or literal constant.
"""
@inline function has_float(c::ExactScalar)::Bool
    t = coeff_tail(c)
    t isa Native && return holds_float(c.slot)
    t isa Poly && return csr_has_float(t)
    t isa RatFunc && return csr_has_float(t.num)
    return has_subterm(
        x -> x isa RawExpression && SymbolicUtils.isconst(x) && (x.val isa Float64 || x.val isa ComplexF64),
        t.expr,
    )
end

"""
    isexact(c::ExactScalar) -> Bool

Return `true` when `c` contains no inexact floating-point constants.

# Examples

```jldoctest
julia> using ExactScalars: isexact

julia> isexact(ExactScalar(1 // 3) + sqrt(ExactScalar(2))), isexact(ExactScalar(0.5))
(true, false)
```

See also [`ExactScalar`](@ref), [`GaussianRational`](@ref).
"""
@inline isexact(c::ExactScalar)::Bool = !has_float(c)

"""
    try_int(c::ExactScalar) -> Tuple{Bool, Int}

If `c` is an exact real integer fitting in `Int`, return `(true, value)`; otherwise
return `(false, 0)`.
"""
function try_int(c::ExactScalar)::Tuple{Bool, Int}
    is_native(c) || return (false, 0)
    z = native_scalar(c)
    if z isa ComplexF64
        return (iszero(imag(z)) && isinteger(real(z)) && abs(real(z)) < 2.0^62) ?
            (true, Int(real(z))) : (false, 0)
    end
    return (iszero(z.im) && isone(z.den)) ? (true, z.re) : (false, 0)
end

"""
    try_rational_sqrt(c::ExactScalar) -> Tuple{Int, Rational{Int}}

If `c` is a nonzero exact real rational whose magnitude is an exact rational square, return
`(sign, sqrt(abs(c)))`; otherwise return `(0, 0 // 1)`.
"""
function try_rational_sqrt(c::ExactScalar)::Tuple{Int, Rational{Int}}
    none = (0, 0 // 1)
    is_native(c) || return none
    z = native_scalar(c)
    iszero(imag(z)) || return none
    x = real(z)
    (x isa Rational{Int} && !iszero(x)) || return none
    exact, root = exact_rational_root(Rational{BigInt}(abs(x)), 1 // 2)
    return (exact && fits_small(root)) ? (Int(sign(x)), Rational{Int}(root)) : none
end

"""
    depends_on(c::ExactScalar, var) -> Bool

Return `true` when `c` syntactically depends on `var`.

# Examples

```jldoctest
julia> using ExactScalars: depends_on

julia> @variables g Δ;

julia> depends_on(ExactScalar(g^2 / Δ), g), depends_on(ExactScalar(g^2), Δ)
(true, false)
```

See also [`variables`](@ref).
"""
function depends_on(c::ExactScalar, var)::Bool
    variable = SymbolicUtils.unwrap(var)
    tail = coeff_tail(c)
    tail isa Native && return false
    tail isa Poly && return poly_depends_on(tail, variable)
    tail isa RatFunc && return poly_depends_on(tail.num, variable) ||
        any(p -> poly_depends_on(p.first, variable), tail.den)
    return raw_depends_on(tail.expr, variable)
end

function csr_term_factors(p::Poly, i::Int)::Tuple{Vector{RawExpression}, Vector{Rational{Int}}}
    lo, hi = Int(@inbounds p.offsets[i]), Int(@inbounds p.offsets[i + 1]) - 1
    len = hi - lo + 1
    len == 0 && return (RawExpression[], Rational{Int}[])
    syms = Vector{RawExpression}(undef, len)
    exps = Vector{Rational{Int}}(undef, len)
    @inbounds for k in 1:len
        idx = lo + k - 1
        syms[k] = p.vars[p.var_ids[idx]]
        exps[k] = p.exps[idx]
    end
    return (syms, exps)
end

function csr_collect_monomials!(
        out::Vector{Tuple{CoeffScalar, Vector{RawExpression}, Vector{Rational{Int}}}},
        p::Poly,
        scalars::Vector{E},
    ) where {E <: ExactGaussian}
    sizehint!(out, length(scalars))
    @inbounds for i in eachindex(scalars)
        z = unpack_scalar(scalars[i])
        iszero(z) && continue
        syms, exps = csr_term_factors(p, i)
        push!(out, (z, syms, exps))
    end
    return out
end

"""
    monomials(c::ExactScalar) -> Vector{Tuple{CoeffScalar, Vector{RawExpression}, Vector{Rational{Int}}}}

Return the nonzero `(scalar, atoms, exponents)` terms of a polynomial or native `ExactScalar`.
Returns an empty vector for `0` and for non-polynomial raw symbolic coefficients.
"""
function monomials(c::ExactScalar)
    out = Tuple{CoeffScalar, Vector{RawExpression}, Vector{Rational{Int}}}[]
    t = c.tail
    if t isa Native
        z = native_scalar(c)
        iszero(z) || push!(out, (z, RawExpression[], Rational{Int}[]))
    elseif t isa Poly
        csr_collect_monomials!(out, t, t.scalars)
    end
    return out
end

function csr_common_powers!(
        syms::Vector{RawExpression}, exps::Vector{Rational{Int}}, p::Poly,
    )
    nt = poly_nterms(p)
    for k in reverse(eachindex(syms))
        vid = find_var_id(p, syms[k])
        min_e = exps[k]
        present = !iszero(vid)
        @inbounds for i in 1:nt
            present || break
            pos = csr_find_var_in_term(p, i, vid)
            if iszero(pos)
                present = false
            else
                min_e = min(min_e, p.exps[pos])
            end
        end
        if present
            exps[k] = min_e
        else
            deleteat!(syms, k)
            deleteat!(exps, k)
        end
    end
    return syms
end

"""
    monomial_content(lead::ExactScalar, coeffs) -> ExactScalar

Leading scalar of `lead` times each atom's lowest power shared across all `coeffs`, so
dividing every coefficient in `coeffs` by the returned factor stays exact. Returns
`one(ExactScalar)` when `lead` has no canonical polynomial form.
"""
function monomial_content(lead::ExactScalar, coeffs)::ExactScalar
    is_native(lead) && return lead
    tail = lead.tail
    tail isa Poly || return CNUM_ONE
    syms, exps = csr_term_factors(tail, 1)
    for c in coeffs
        ctail = c.tail
        ctail isa Poly || (empty!(syms); break)
        csr_common_powers!(syms, exps, ctail)
        isempty(syms) && break
    end
    scalar = scalar_coeff(csr_term_scalar(tail, 1))
    return isempty(syms) ? scalar : scalar * csr_single_term_coeff(EXACT_ONE, syms, exps)
end

"""
    unit_scalar_content(c::ExactScalar) -> ExactScalar

Extract the scalar prefactor (and any unit-modulus phase factor when `c` is a single
monomial of unit modulus up to scalar) from `c`. Returns `one(ExactScalar)` for multi-term or
raw symbolic coefficients.
"""
function unit_scalar_content(c::ExactScalar)::ExactScalar
    is_native(c) && return c
    tail = c.tail
    if tail isa Poly && poly_nterms(tail) == 1
        s = scalar_coeff(csr_term_scalar(tail, 1))
        u = c * inv(s)
        return isequal(u * conj(u), CNUM_ONE) ? c : s
    end
    return CNUM_ONE
end

@inline scalar_magnitude_f64(z::ComplexF64) = abs(z)
@inline scalar_magnitude_f64(z::GaussianRational) = hypot(Float64(real(z)), Float64(imag(z)))

"""
    monomial_magnitude(c::ExactScalar) -> ExactScalar

Replace the scalar of every monomial in `c` by its floating-point magnitude `abs(scalar)`.
Returns `zero(ExactScalar)` for non-polynomial raw coefficients.
"""
function monomial_magnitude(c::ExactScalar)::ExactScalar
    is_native(c) && return native(ComplexF64(scalar_magnitude_f64(native_scalar(c))))
    return is_poly(c) ? csr_magnitude_poly(c.tail::Poly) : CNUM_ZERO
end

"""
    is_negative_real(c::ExactScalar) -> Bool

Whether `c` has purely real negative numeric sign across all its terms (used to decide
whether a sum prints `+` or `-`).
"""
function is_negative_real(c::ExactScalar)::Bool
    is_native(c) && return iszero(imag(native_scalar(c))) && real(native_scalar(c)) < 0
    t = c.tail
    t isa Poly && return csr_all_negative_real(t)
    re, im_ = realimag(c)
    return iszero_num(im_) && const_sign(SymbolicUtils.unwrap(re)) < 0
end
