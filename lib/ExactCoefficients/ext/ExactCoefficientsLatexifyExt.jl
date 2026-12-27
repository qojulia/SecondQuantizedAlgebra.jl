module ExactCoefficientsLatexifyExt

using ExactCoefficients: Coeff, GaussianRational, Poly, RatFunc, coeff_tail, expim,
    has_complex_atom, is_call_of, is_native, iszero_num, native_scalar, poly_to_raw,
    ratfunc_has_complex_atom, ratfunc_to_raw, realimag, split_phase_sign
using LaTeXStrings: LaTeXString
using Latexify: Latexify, @latexrecipe, latexify
using SymbolicUtils: SymbolicUtils
using Symbolics: Symbolics

latex_real(x::Int) = x
latex_real(x::Float64) = x
latex_real(x::Rational{Int}) = isone(denominator(x)) ? numerator(x) : x

function latex_native_coeff(z::Union{ComplexF64, GaussianRational{Int}})
    r = latex_real(real(z))
    i = latex_real(imag(z))
    iszero(imag(z)) && return r
    iszero(real(z)) && return complex(false, i)
    return complex(r, i)
end

@latexrecipe function f(c::Coeff)
    is_native(c) && return Expr(:latexifymerge, latex_native_coeff(native_scalar(c)))
    tail = coeff_tail(c)
    tail isa Poly && has_complex_atom(tail) && return Expr(:latexifymerge, poly_to_raw(tail))
    tail isa RatFunc && ratfunc_has_complex_atom(tail) &&
        return Expr(:latexifymerge, ratfunc_to_raw(tail))
    re, im = realimag(c)
    iszero_num(im) && return Expr(:latexifymerge, SymbolicUtils.unwrap(re))
    return Expr(:latexifymerge, Complex(re, im))
end

function latex_string(@nospecialize(tex))
    tex isa LaTeXString || throw(ArgumentError("Latexify returned a $(typeof(tex)), not a LaTeXString"))
    return tex
end

latex_body(@nospecialize(tex)) = String(strip(latex_string(tex), '$'))
latex_inline(x) = latex_body(latexify(x; env = :inline))

function Symbolics._toexpr_op(::typeof(expim), args; kwargs...)
    neg, body = split_phase_sign(only(args))
    tex = latex_inline(body)
    if is_call_of(body, +)
        tex = "\\left( $(tex) \\right)"
    end
    return "e^{$(neg ? "-" : "")i $(tex)}"
end

Base.show(io::IO, ::MIME"text/latex", x::Coeff) = write(io, latex_string(latexify(x)))
Base.show(io::IO, ::MIME"text/markdown", x::Coeff) = show(io, MIME"text/latex"(), x)
Base.show(io::IO, ::MIME"text/latex", x::AbstractArray{Coeff}) =
    print(io, "\$\$ ", latex_string(latexify(x; env = :raw)), " \$\$")

end
