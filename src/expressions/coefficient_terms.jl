"""
    CoefficientTerm

One term `scalar * ∏ xᵢ^eᵢ` of a coefficient, as returned by [`coefficient_terms`](@ref). The
`scalar` is a `Complex{Rational{BigInt}}` when exact and a `ComplexF64` when inexact. `powers`
holds the `atom => exponent` pairs with nonzero rational exponents, possibly negative. An atom is
a parameter, a prime under a radical (`√2` is `2 => 1//2`), or a symbolic subexpression the
coefficient keeps whole, such as `sin(g)`. The order of `powers` is not specified.

# Examples

```jldoctest
julia> using SecondQuantizedAlgebra: coefficient_terms, CoefficientTerm

julia> using Symbolics: @variables

julia> @variables p;

julia> only(coefficient_terms(3p^2))
CoefficientTerm(3//1 + 0//1*im, Pair{Symbolics.Num, Rational{Int64}}[p => 2])
```

See also [`coefficient_terms`](@ref).
"""
struct CoefficientTerm
    scalar::Union{Complex{Rational{BigInt}}, ComplexF64}
    powers::Vector{Pair{Num, Rational{Int}}}
end

public_scalar(z::GaussianRational) = Complex{Rational{BigInt}}(real(z), imag(z))
public_scalar(z::ComplexF64) = z

function public_powers(syms::Vector{RawExpression}, exps::Vector{Rational{Int}})
    return Pair{Num, Rational{Int}}[Num(s) => e for (s, e) in zip(syms, exps)]
end

"""
    has_coefficient_terms(c) -> Bool

Whether the coefficient `c` is stored as a sum of [`CoefficientTerm`](@ref)s, so that
[`coefficient_terms`](@ref) can read it. Numbers and Laurent polynomials in parameters, radicals
and function calls such as `sin(q)` are. A quotient by a sum or a root of a sum, such as
`p / (1 + q)` or `sqrt(p + q)`, is kept as one symbolic expression and is not.

# Examples

```jldoctest
julia> using SecondQuantizedAlgebra: has_coefficient_terms

julia> using Symbolics: @variables

julia> @variables p q;

julia> has_coefficient_terms(2p^2 + sin(q)), has_coefficient_terms(p / (1 + q))
(true, false)
```

See also [`coefficient_terms`](@ref).
"""
has_coefficient_terms(c::Coeff) = is_polynomial(c)
has_coefficient_terms(x::Coefficient) = has_coefficient_terms(to_cnum(x))

"""
    coefficient_terms(c) -> Vector{CoefficientTerm}

The terms of the coefficient `c`, without a zero term. A number gives one term with no powers,
and zero gives no term. Throws an `ArgumentError` when `c` has no
[`has_coefficient_terms`](@ref) form.

# Examples

```jldoctest
julia> using SecondQuantizedAlgebra: coefficient_terms

julia> using Symbolics: @variables

julia> @variables p;

julia> [(t.scalar, t.powers) for t in coefficient_terms(2p^2 + 1 // 3)]
2-element Vector{Tuple{Complex{Rational{BigInt}}, Vector{Pair{Symbolics.Num, Rational{Int64}}}}}:
 (1//3 + 0//1*im, [])
 (2//1 + 0//1*im, [p => 2])
```

See also [`CoefficientTerm`](@ref), [`has_coefficient_terms`](@ref).
"""
function coefficient_terms(c::Coeff)
    has_coefficient_terms(c) || throw(
        ArgumentError("coefficient `$(to_num(c))` is not stored as a sum of terms")
    )
    return CoefficientTerm[
        CoefficientTerm(public_scalar(scalar), public_powers(syms, exps))
            for (scalar, syms, exps) in monomials(c)
    ]
end
coefficient_terms(x::Coefficient) = coefficient_terms(to_cnum(x))
