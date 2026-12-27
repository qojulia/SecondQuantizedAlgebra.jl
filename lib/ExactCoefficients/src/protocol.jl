# Non-Number scalar protocol, direct printing, Symbolics verb boundary, and sealed
# behavioral APIs for `ExactCoefficients.Coeff`.

#########################
#  Non-Number Scalar Protocol (Zero SymbolicUtils Invalidations)
#########################

Base.convert(::Type{Coeff}, x::GaussianRational) = scalar_coeff(x)
Base.convert(::Type{Coeff}, x::SymbolicUtils.BasicSymbolic) = to_cnum(x)

Base.promote_rule(::Type{Coeff}, ::Type{<:ExactScalar}) = Coeff
Base.promote_rule(::Type{Coeff}, ::Type{<:Number}) = Coeff
Base.promote_rule(::Type{Coeff}, ::Type{Num}) = Coeff
Base.promote_rule(::Type{Num}, ::Type{Coeff}) = Coeff
Base.promote_rule(::Type{Coeff}, ::Type{Complex{Num}}) = Coeff
Base.promote_rule(::Type{Complex{Num}}, ::Type{Coeff}) = Coeff
Base.promote_rule(::Type{Coeff}, ::Type{<:SymbolicUtils.BasicSymbolic}) = Coeff
Base.promote_rule(::Type{<:SymbolicUtils.BasicSymbolic}, ::Type{Coeff}) = Coeff

Base.eltype(::Type{Coeff}) = Coeff
Base.eltype(::Coeff) = Coeff

Base.isreal(c::Coeff) = cnum_is_real(c)

Base.isfinite(::GaussianRational) = true
function Base.isfinite(c::Coeff)
    t = coeff_tail(c)
    t isa Native && return isfinite(native_scalar(c))
    t isa Poly && return all(m -> isfinite(monomial_scalar(m)), t.terms)
    t isa RatFunc && return all(m -> isfinite(monomial_scalar(m)), t.num.terms)
    return !has_subterm(is_nonfinite_const, t.expr)
end

@inline is_nonfinite_const(x) =
    x isa RawExpression && is_float_const(x) && !isfinite(const_complex(x))

for op in (:isequal, :(==))
    @eval begin
        Base.$op(a::Coeff, b::GaussianRational) = isequal(a, scalar_coeff(b))
        Base.$op(a::GaussianRational, b::Coeff) = isequal(scalar_coeff(a), b)
    end
end

for op in (:+, :-)
    @eval begin
        Base.$op(c::Coeff, J::LinearAlgebra.UniformScaling) = $op(c, to_cnum(J.λ))
        Base.$op(J::LinearAlgebra.UniformScaling, c::Coeff) = $op(to_cnum(J.λ), c)
    end
end

"""
    real_part(c::Coeff) -> Coeff

The real part of `c`, closed in [`Coeff`](@ref). Unlike `real(c)::Num` (which lowers to
Symbolics), `real_part(c)` stays in the exact `Coeff` representation.
"""
function real_part(c::Coeff)::Coeff
    isreal(c) && return c
    t = c.tail
    if t isa Native
        z = native_scalar(c)
        return z isa ComplexF64 ? native(ComplexF64(real(z), 0.0)) :
            native(normalized(z.re, 0, z.den))
    end
    return to_cnum(real(c))
end

"""
    imag_part(c::Coeff) -> Coeff

The imaginary part of `c`, closed in [`Coeff`](@ref). Unlike `imag(c)::Num` (which lowers to
Symbolics), `imag_part(c)` stays in the exact `Coeff` representation.
"""
function imag_part(c::Coeff)::Coeff
    isreal(c) && return CNUM_ZERO
    t = c.tail
    if t isa Native
        z = native_scalar(c)
        return z isa ComplexF64 ? native(ComplexF64(imag(z), 0.0)) :
            native(normalized(z.im, 0, z.den))
    end
    return to_cnum(imag(c))
end

#########################
#  Direct Printing & Symbolic Projection
#########################

"""
    to_symbolic(c::Coeff) -> BasicSymbolic{SymReal}

Lower `c` to a single `SymbolicUtils.BasicSymbolic{SymReal}` expression without splitting
complex atoms into separate real and imaginary slots.
"""
function to_symbolic(c::Coeff)::RawExpression
    t = coeff_tail(c)
    t isa Native && return raw_tail(c)
    t isa Poly && return poly_to_raw(t)
    t isa RatFunc && return ratfunc_to_raw(t)
    return t.expr
end

function print_exact_real(io::IO, num::Integer, den::Integer)
    if isone(den)
        print(io, num)
    else
        print(io, num, "//", den)
    end
    return
end

function print_native_coeff(io::IO, z::ExactComplex)
    if iszero(z.im)
        print_exact_real(io, z.re, z.den)
    elseif iszero(z.re)
        if isone(z.den)
            if isone(z.im)
                print(io, "im")
            elseif z.im == -1
                print(io, "-im")
            else
                print(io, z.im, "im")
            end
        else
            print(io, "(", z.im, "//", z.den, ")im")
        end
    else
        print_exact_real(io, z.re, z.den)
        if z.im > 0
            print(io, " + ")
            if isone(z.den)
                z.im == 1 ? print(io, "im") : print(io, z.im, "im")
            else
                print(io, "(", z.im, "//", z.den, ")im")
            end
        else
            print(io, " - ")
            aim = -z.im
            if isone(z.den)
                aim == 1 ? print(io, "im") : print(io, aim, "im")
            else
                print(io, "(", aim, "//", z.den, ")im")
            end
        end
    end
    return
end

function print_native_coeff(io::IO, z::ComplexF64)
    r, i = real(z), imag(z)
    if iszero(i)
        print(io, r)
    elseif iszero(r)
        print(io, i, "im")
    elseif i < 0
        print(io, r, " - ", -i, "im")
    else
        print(io, r, " + ", i, "im")
    end
    return
end

@inline is_loose_num(x::Num) = is_call_of(SymbolicUtils.unwrap(x), +)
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
    if iszero_num(im_)
        print(io, re)
    elseif iszero_num(re)
        if isequal(im_, NUM_ONE)
            write(io, "im")
        elseif isequal(im_, NUM_NEG_ONE)
            write(io, "-im")
        else
            print_num_part(io, im_, needs_im_parens_num(im_))
            write(io, "im")
        end
    else
        print_num_part(io, re, is_loose_num(re))
        write(io, " + ")
        print_num_part(io, im_, needs_im_parens_num(im_))
        write(io, "im")
    end
    return
end

function print_poly_coeff(io::IO, t::Poly)
    if has_complex_atom(t)
        print(io, poly_to_raw(t))
    else
        print_complex_num(io, poly_to_num(t))
    end
    return
end

function print_ratfunc(io::IO, r::RatFunc)
    num_c = from_poly(r.num.terms)
    num_needs_parens = length(r.num.terms) > 1 ||
        (is_native(num_c) && !iszero(real(native_scalar(num_c))) && !iszero(imag(native_scalar(num_c))))
    num_needs_parens && write(io, "(")
    if is_native(num_c)
        print_native_coeff(io, native_scalar(num_c))
    else
        print_poly_coeff(io, num_c.tail::Poly)
    end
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

function Base.show(io::IO, c::Coeff)
    t = coeff_tail(c)
    if t isa Native
        print_native_coeff(io, native_scalar(c))
    elseif t isa RatFunc
        print_ratfunc(io, t)
    elseif t isa RawSymbolicCoeff
        print(io, t.expr)
    else
        print_poly_coeff(io, t)
    end
    return
end

Base.show(io::IO, ::MIME"text/plain", c::Coeff) = show(io, c)

#########################
#  Symbolics Verb Boundary
#########################

function Symbolics.expand(c::Coeff; kwargs...)
    (is_native(c) || is_poly(c) || is_ratfunc(c) || iszero(c)) && return c
    return cnum(Symbolics.expand(real(c)), Symbolics.expand(imag(c)))
end

function collect_get_variables!(vars, p::Poly; kwargs...)
    for m in p.terms, s in m.syms
        is_radical_atom(s) && continue
        is_pi_atom(s) && continue
        Symbolics.get_variables!(vars, s; kwargs...)
    end
    return vars
end

function Symbolics.get_variables!(vars, c::Coeff; kwargs...)
    t = coeff_tail(c)
    t isa Native && return vars
    if t isa Poly
        return collect_get_variables!(vars, t; kwargs...)
    elseif t isa RatFunc
        collect_get_variables!(vars, t.num; kwargs...)
        for (f, _) in t.den
            collect_get_variables!(vars, f; kwargs...)
        end
        return vars
    end
    return Symbolics.get_variables!(vars, t.expr; kwargs...)
end

function Symbolics.get_variables(c::Coeff; kwargs...)
    vars = RawExpression[]
    return Symbolics.get_variables!(vars, c; kwargs...)
end

function Symbolics.build_function(c::Coeff, args...; kwargs...)
    expr = isreal(c) ? real(c) : to_num(c)
    return Symbolics.build_function(expr, args...; kwargs...)
end

#########################
#  Sealed Behavioral Public APIs
#########################

"""
    is_polynomial(c::Coeff) -> Bool

Whether `c` is represented as a native scalar or an exact/float Laurent polynomial in
parameters and radicals (as opposed to an unfactored raw symbolic expression).
"""
@inline is_polynomial(c::Coeff)::Bool = is_polynomial_coeff(c)

"""
    has_symbolic_complex(c::Coeff) -> Bool

Whether `c` is a polynomial containing a non-real, non-phase symbolic atom (such as
`@variables z::Number`), whose single-tree symbolic form is `to_symbolic(c)` rather than
split `real(z) + im*imag(z)`.
"""
@inline function has_symbolic_complex(c::Coeff)::Bool
    t = coeff_tail(c)
    t isa Poly && return has_complex_atom(t)
    t isa RatFunc && return ratfunc_has_complex_atom(t)
    return false
end

@inline is_float_literal(x) =
    x isa RawExpression && SymbolicUtils.isconst(x) &&
    (x.val isa Float64 || x.val isa ComplexF64)

"""
    has_float(c::Coeff) -> Bool

Whether `c` contains any inexact floating-point scalar or literal constant.
"""
function has_float(c::Coeff)::Bool
    t = coeff_tail(c)
    t isa Native && return holds_float(c.slot)
    t isa Poly && return any(m -> holds_float(m.slot), t.terms)
    t isa RatFunc && return any(m -> holds_float(m.slot), t.num.terms)
    return has_subterm(is_float_literal, t.expr)
end

"""
    is_exact(c::Coeff) -> Bool

Whether `c` contains no floating-point constants (`!has_float(c)`).
"""
@inline is_exact(c::Coeff)::Bool = !has_float(c)

"""
    try_int(c::Coeff) -> Tuple{Bool, Int}

If `c` is an exact real integer fitting in `Int`, return `(true, value)`; otherwise
return `(false, 0)`.
"""
function try_int(c::Coeff)::Tuple{Bool, Int}
    is_native(c) || return (false, 0)
    z = native_scalar(c)
    if z isa ComplexF64
        iszero(imag(z)) && isinteger(real(z)) && abs(real(z)) < 2.0^62 || return (false, 0)
        return (true, Int(real(z)))
    end
    (iszero(z.im) && isone(z.den)) || return (false, 0)
    return (true, z.re)
end

"""
    try_rational_sqrt(c::Coeff) -> Tuple{Int, Rational{Int}}

If `c` is a nonzero exact real rational whose magnitude is an exact rational square, return
`(sign, sqrt(abs(c)))`; otherwise return `(0, 0 // 1)`.
"""
function try_rational_sqrt(c::Coeff)::Tuple{Int, Rational{Int}}
    none = (0, 0 // 1)
    is_native(c) || return none
    z = native_scalar(c)
    iszero(imag(z)) || return none
    x = real(z)
    (x isa Rational{Int} && !iszero(x)) || return none
    exact, root = exact_rational_root(Rational{BigInt}(abs(x)), 1 // 2)
    (exact && fits_small(root)) || return none
    return (Int(sign(x)), Rational{Int}(root))
end

"""
    depends_on(c::Coeff, var) -> Bool

Whether `c` syntactically depends on `var`.
"""
depends_on(c::Coeff, var)::Bool = coefficient_depends_on(c, SymbolicUtils.unwrap(var))

"""
    monomials(c::Coeff) -> Vector{Tuple{CoeffScalar, Vector{RawExpression}, Vector{Rational{Int}}}}

Return the nonzero `(scalar, atoms, exponents)` terms of a polynomial or native `Coeff`.
Returns an empty vector for `0` and for non-polynomial raw symbolic coefficients.
"""
function monomials(c::Coeff)
    out = Tuple{CoeffScalar, Vector{RawExpression}, Vector{Rational{Int}}}[]
    t = c.tail
    if t isa Native
        z = native_scalar(c)
        iszero(z) || push!(out, (z, EMPTY_SYMS, EMPTY_EXPS))
    elseif t isa Poly
        sizehint!(out, length(t.terms))
        for m in t.terms
            z = monomial_scalar(m)
            iszero(z) || push!(out, (z, m.syms, m.exps))
        end
    end
    return out
end

function common_powers_in_place!(
        syms::Vector{RawExpression}, exps::Vector{Rational{Int}}, term::Monomial,
    )
    for k in reverse(eachindex(syms))
        j = find_factor(term, syms[k])
        if iszero(j)
            deleteat!(syms, k)
            deleteat!(exps, k)
        else
            exps[k] = min(exps[k], term.exps[j])
        end
    end
    return syms
end

"""
    monomial_content(lead::Coeff, coeffs) -> Coeff

Leading scalar of `lead` times each atom's lowest power shared across all `coeffs`, so
dividing every coefficient in `coeffs` by the returned factor stays exact. Returns
`one(Coeff)` when `lead` has no canonical polynomial form.
"""
function monomial_content(lead::Coeff, coeffs)::Coeff
    is_native(lead) && return lead
    tail = lead.tail
    tail isa Poly || return CNUM_ONE
    m = first(tail.terms)
    syms = copy(m.syms)
    exps = copy(m.exps)
    for c in coeffs
        ctail = c.tail
        ctail isa Poly || (empty!(syms); break)
        for term in ctail.terms
            common_powers_in_place!(syms, exps, term)
        end
        isempty(syms) && break
    end
    scalar = scalar_coeff(monomial_scalar(m))
    isempty(syms) && return scalar
    return scalar * tiered(monomial_terms, EXACT_ONE, syms, exps)
end

"""
    unit_scalar_content(c::Coeff) -> Coeff

Extract the scalar prefactor (and any unit-modulus phase factor when `c` is a single
monomial of unit modulus up to scalar) from `c`. Returns `one(Coeff)` for multi-term or
raw symbolic coefficients.
"""
function unit_scalar_content(c::Coeff)::Coeff
    is_native(c) && return c
    tail = c.tail
    if tail isa Poly && length(tail.terms) == 1
        s = scalar_coeff(monomial_scalar(only(tail.terms)))
        u = c * inv(s)
        return isequal(u * conj(u), CNUM_ONE) ? c : s
    end
    return CNUM_ONE
end

@inline scalar_magnitude_f64(z::ComplexF64) = abs(z)
@inline scalar_magnitude_f64(z::GaussianRational) = hypot(Float64(real(z)), Float64(imag(z)))

function magnitude_monomials(terms::Vector{Monomial{E}}) where {E}
    return Monomial{E}[
        Monomial{E}(ComplexF64(scalar_magnitude_f64(monomial_scalar(m))), m.syms, m.exps)
            for m in terms
    ]
end

"""
    monomial_magnitude(c::Coeff) -> Coeff

Replace the scalar of every monomial in `c` by its floating-point magnitude `abs(scalar)`.
Returns `zero(Coeff)` for non-polynomial raw coefficients.
"""
function monomial_magnitude(c::Coeff)::Coeff
    is_native(c) && return native(ComplexF64(scalar_magnitude_f64(native_scalar(c))))
    is_poly(c) && return poly_coeff(Poly(magnitude_monomials((c.tail::Poly).terms)))
    return CNUM_ZERO
end

function all_monomials_negative_real(terms::Vector{<:Monomial})::Bool
    return all(terms) do m
        s = monomial_scalar(m)
        iszero(imag(s)) && real(s) < 0
    end
end

"""
    is_negative_real(c::Coeff) -> Bool

Whether `c` has purely real negative numeric sign across all its terms (used to decide
whether a sum prints `+` or `-`).
"""
function is_negative_real(c::Coeff)::Bool
    is_native(c) && return iszero(imag(native_scalar(c))) && real(native_scalar(c)) < 0
    t = c.tail
    t isa Poly && return all_monomials_negative_real(t.terms)
    re, im_ = realimag(c)
    iszero_num(im_) || return false
    return const_sign(SymbolicUtils.unwrap(re)) < 0
end

@inline is_usable_relation(r::ParamRelation)::Bool = is_usable_rel(r)

"""
    reduce_relations(c::Coeff, rels::AbstractVector{ParamRelation}; gated::Bool = true) -> Coeff

Reduce `c` modulo the quadratic [`ParamRelation`](@ref)s in `rels` (plus any built-in
trigonometric or hyperbolic Pythagorean identities present in `c`).
"""
function reduce_relations(
        c::Coeff, rels::AbstractVector{ParamRelation}; gated::Bool = true,
    )::Coeff
    rel_vec = rels isa Vector{ParamRelation} ? rels : collect(ParamRelation, rels)
    return reduce_all(c, rel_vec, gated, ParamRelation[])
end

"""
    CompiledRules

Pre-parsed scalar substitution rules together with their non-real phase validation table.
Build with [`compile_rules`](@ref) and apply via `SymbolicUtils.substitute(c, rules)`.
"""
struct CompiledRules
    scalars::ScalarRules
    phases::PhaseRules
end

const EMPTY_COMPILED_RULES = CompiledRules(ScalarRules(), EMPTY_PHASE_SUBSTITUTIONS)

"""
    compile_rules(rules) -> CompiledRules

Pre-compile a dictionary or collection of `from => to` pairs for repeated substitution on
[`Coeff`](@ref) values.
"""
compile_rules(r::CompiledRules) = r
function compile_rules(d::AbstractDict)
    isempty(d) && return EMPTY_COMPILED_RULES
    scalars = scalar_substitution_rules(d)
    return CompiledRules(scalars, nonreal_phase_substitutions(scalars))
end
function compile_rules(pairs::Pair...)
    isempty(pairs) && return EMPTY_COMPILED_RULES
    scalars = ScalarRules()
    for (from, to) in pairs
        add_scalar_rule!(scalars, from, to)
    end
    return CompiledRules(scalars, nonreal_phase_substitutions(scalars))
end

Base.isempty(r::CompiledRules) = isempty(r.scalars)
Base.iterate(r::CompiledRules) = iterate(r.scalars)
Base.iterate(r::CompiledRules, state) = iterate(r.scalars, state)
Base.length(r::CompiledRules) = length(r.scalars)

SymbolicUtils.substitute(c::Coeff, r::CompiledRules) = substitute_cnum(c, r.scalars, r.phases)
SymbolicUtils.substitute(x::RawExpression, r::CompiledRules) = SymbolicUtils.substitute(x, r.scalars)

function with_conjugate_rules(r::CompiledRules)
    isempty(r) && return r
    closed = copy(r.scalars)
    for (from, to) in r.scalars
        conjugated_from = raw_conj(from)
        isequal(conjugated_from, from) && continue
        haskey(closed, conjugated_from) && continue
        closed[conjugated_from] = raw_conj(to)
    end
    return CompiledRules(closed, nonreal_phase_substitutions(closed))
end
