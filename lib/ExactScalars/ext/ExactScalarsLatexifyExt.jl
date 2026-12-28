module ExactScalarsLatexifyExt

using ExactScalars: ExactScalar, GaussianRational, expim, has_symbolic_complex, is_call_of,
    is_native, iszero_num, native_scalar, realimag, split_phase_sign, to_symbolic
using LaTeXStrings: LaTeXString
using Latexify: Latexify, @latexrecipe, latexify
using SymbolicUtils: SymbolicUtils
using Symbolics: Symbolics

latex_real(x::Float64) = x
latex_real(x::Rational{Int}) = isone(denominator(x)) ? numerator(x) : x

function latex_native_coeff(z::Union{ComplexF64, GaussianRational{Int}})
    r = latex_real(real(z))
    i = latex_real(imag(z))
    iszero(imag(z)) && return r
    iszero(real(z)) && return complex(false, i)
    return complex(r, i)
end

@latexrecipe function f(c::ExactScalar)
    is_native(c) && return Expr(:latexifymerge, latex_native_coeff(native_scalar(c)))
    has_symbolic_complex(c) && return Expr(:latexifymerge, to_symbolic(c))
    re, im = realimag(c)
    iszero_num(im) && return Expr(:latexifymerge, SymbolicUtils.unwrap(re))
    return Expr(:latexifymerge, Complex(re, im))
end

function latex_string(@nospecialize(tex))
    tex isa LaTeXString || throw(ArgumentError("Latexify returned a $(typeof(tex)), not a LaTeXString"))
    return tex
end

function Symbolics._toexpr_op(::typeof(expim), args; kwargs...)
    neg, body = split_phase_sign(only(args))
    tex = String(strip(latex_string(latexify(body; env = :inline)), '$'))
    if is_call_of(body, +)
        tex = "\\left( $(tex) \\right)"
    end
    return "e^{$(neg ? "-" : "")i $(tex)}"
end

Base.show(io::IO, ::MIME"text/latex", x::ExactScalar) = write(io, latex_string(latexify(x)))
Base.show(io::IO, ::MIME"text/markdown", x::ExactScalar) = show(io, MIME"text/latex"(), x)
Base.show(io::IO, ::MIME"text/latex", x::AbstractArray{ExactScalar}) =
    print(io, "\$\$ ", latex_string(latexify(x; env = :raw)), " \$\$")

end
