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
Base.promote_rule(::Type{<:ExactScalar}, ::Type{<:Number}) = Coeff
Base.promote_rule(::Type{Num}, ::Type{<:ExactScalar}) = Coeff
Base.promote_rule(::Type{Complex{Num}}, ::Type{<:ExactScalar}) = Coeff
Base.promote_rule(::Type{<:SymbolicUtils.BasicSymbolic}, ::Type{<:ExactScalar}) = Coeff

Base.eltype(::Type{Coeff}) = Coeff
Base.eltype(::Coeff) = Coeff

Base.isreal(c::Coeff) = cnum_is_real(c)

Base.isfinite(::GaussianRational) = true
function Base.isfinite(c::Coeff)
    t = coeff_tail(c)
    t isa Native && return isfinite(native_scalar(c))
    t isa Poly && return csr_isfinite(t)
    t isa RatFunc && return csr_isfinite(t.num)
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

Return the real part of `c` as a [`Coeff`](@ref). Unlike `real(c)` (which lowers to
`Symbolics.Num`), `real_part(c)` stays in the exact `Coeff` representation.

# Examples

```jldoctest
julia> using ExactCoefficients: real_part, imag_part

julia> @variables ω t;

julia> real_part(Coeff(1 // 2 + 3im))
1//2
```

See also [`imag_part`](@ref), [`Coeff`](@ref).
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

Return the imaginary part of `c` as a [`Coeff`](@ref). Unlike `imag(c)` (which lowers to
`Symbolics.Num`), `imag_part(c)` stays in the exact `Coeff` representation.

# Examples

```jldoctest
julia> using ExactCoefficients: imag_part

julia> imag_part(Coeff(1 // 2 + 3im))
3
```

See also [`real_part`](@ref), [`Coeff`](@ref).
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
complex parameters into separate real and imaginary parts.

See also [`to_num`](@ref), [`Coeff`](@ref).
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
    num_c = from_csr_poly(r.num)
    num_needs_parens = poly_nterms(r.num) > 1 ||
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
    for s in p.vars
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
    t isa Poly && return csr_has_float(t)
    t isa RatFunc && return csr_has_float(t.num)
    return has_subterm(is_float_literal, t.expr)
end

"""
    is_exact(c::Coeff) -> Bool

Return `true` when `c` contains no inexact floating-point constants.

# Examples

```jldoctest
julia> using ExactCoefficients: is_exact

julia> is_exact(Coeff(1 // 3) + sqrt(Coeff(2))), is_exact(Coeff(0.5))
(true, false)
```

See also [`Coeff`](@ref), [`GaussianRational`](@ref).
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

Return `true` when `c` syntactically depends on `var`.

# Examples

```jldoctest
julia> using ExactCoefficients: depends_on

julia> @variables g Δ;

julia> depends_on(Coeff(g^2 / Δ), g), depends_on(Coeff(g^2), Δ)
(true, false)
```

See also [`variables`](@ref).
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
        iszero(z) || push!(out, (z, RawExpression[], Rational{Int}[]))
    elseif t isa Poly
        terms = poly_to_terms(t)
        sizehint!(out, length(terms))
        for m in terms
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
    m = poly_term(tail, 1)
    syms = copy(m.syms)
    exps = copy(m.exps)
    for c in coeffs
        ctail = c.tail
        ctail isa Poly || (empty!(syms); break)
        for term in poly_to_terms(ctail)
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
    if tail isa Poly && poly_nterms(tail) == 1
        s = scalar_coeff(monomial_scalar(poly_term(tail, 1)))
        u = c * inv(s)
        return isequal(u * conj(u), CNUM_ONE) ? c : s
    end
    return CNUM_ONE
end

@inline scalar_magnitude_f64(z::ComplexF64) = abs(z)
@inline scalar_magnitude_f64(z::GaussianRational) = hypot(Float64(real(z)), Float64(imag(z)))

"""
    monomial_magnitude(c::Coeff) -> Coeff

Replace the scalar of every monomial in `c` by its floating-point magnitude `abs(scalar)`.
Returns `zero(Coeff)` for non-polynomial raw coefficients.
"""
function monomial_magnitude(c::Coeff)::Coeff
    is_native(c) && return native(ComplexF64(scalar_magnitude_f64(native_scalar(c))))
    is_poly(c) && return csr_magnitude_poly(c.tail::Poly)
    return CNUM_ZERO
end

"""
    is_negative_real(c::Coeff) -> Bool

Whether `c` has purely real negative numeric sign across all its terms (used to decide
whether a sum prints `+` or `-`).
"""
function is_negative_real(c::Coeff)::Bool
    is_native(c) && return iszero(imag(native_scalar(c))) && real(native_scalar(c)) < 0
    t = c.tail
    t isa Poly && return csr_all_negative_real(t)
    re, im_ = realimag(c)
    iszero_num(im_) || return false
    return const_sign(SymbolicUtils.unwrap(re)) < 0
end

"""
    is_usable_relation(r::ParamRelation) -> Bool

Whether both `r.hi` and `r.lo` are symbolic atoms or calls that can be matched inside
polynomial [`Coeff`](@ref) expressions.
"""
@inline is_usable_relation(r::ParamRelation)::Bool = is_usable_rel(r)

"""
    reduce_relations(c::Coeff, rel::AlgebraicRelation; gated::Bool = true) -> Coeff
    reduce_relations(c::Coeff, rels::AbstractVector{AlgebraicRelation}; gated::Bool = true, complete::Bool = true, max_rels::Int = 8, max_degree::Int = 4) -> Coeff

Reduce `c` modulo one or more polynomial [`AlgebraicRelation`](@ref)s (optionally completed
via [`complete_relations`](@ref)). When `gated = true`, a reduction is kept only if it
simplifies to zero or strictly reduces term count.

# Examples

```jldoctest
julia> using ExactCoefficients: AlgebraicRelation, reduce_relations

julia> @variables u v;

julia> rel = AlgebraicRelation(u^2 - v^2, 1);

julia> reduce_relations(Coeff(u^2 - v^2), rel)
1
```

See also [`AlgebraicRelation`](@ref), [`complete_relations`](@ref).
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

See also [`compile_rules`](@ref).
"""
struct CompiledRules
    scalars::ScalarRules
    phases::PhaseRules
end

const EMPTY_COMPILED_RULES = CompiledRules(ScalarRules(), EMPTY_PHASE_SUBSTITUTIONS)

"""
    compile_rules(rules; conjugates::Bool = false) -> CompiledRules
    compile_rules(pairs::Pair...; conjugates::Bool = false) -> CompiledRules

Pre-compile a dictionary or `from => to` pairs for repeated substitution on [`Coeff`](@ref)
values via `SymbolicUtils.substitute(c, rules)`.

When `conjugates = true`, automatically adds `conj(from) => conj(to)` for every non-real
key not already present.

# Examples

```jldoctest
julia> using ExactCoefficients: compile_rules

julia> using SymbolicUtils: substitute

julia> @variables g Δ;

julia> rules = compile_rules(g => 1 // 2, Δ => 2);

julia> substitute(Coeff(g^2 / Δ), rules)
1//8
```

See also [`CompiledRules`](@ref).
"""
compile_rules(r::CompiledRules; conjugates::Bool = false) =
    conjugates ? with_conjugate_rules(r) : r
function compile_rules(d::AbstractDict; conjugates::Bool = false)
    isempty(d) && return EMPTY_COMPILED_RULES
    scalars = scalar_substitution_rules(d)
    compiled = CompiledRules(scalars, nonreal_phase_substitutions(scalars))
    return conjugates ? with_conjugate_rules(compiled) : compiled
end
function compile_rules(pairs::Pair...; conjugates::Bool = false)
    isempty(pairs) && return EMPTY_COMPILED_RULES
    scalars = ScalarRules()
    for (from, to) in pairs
        add_scalar_rule!(scalars, from, to)
    end
    compiled = CompiledRules(scalars, nonreal_phase_substitutions(scalars))
    return conjugates ? with_conjugate_rules(compiled) : compiled
end

Base.isempty(r::CompiledRules) = isempty(r.scalars)
Base.iterate(r::CompiledRules) = iterate(r.scalars)
Base.iterate(r::CompiledRules, state) = iterate(r.scalars, state)
Base.length(r::CompiledRules) = length(r.scalars)

SymbolicUtils.substitute(c::Coeff, r::CompiledRules) = substitute_cnum(c, r.scalars, r.phases)
SymbolicUtils.substitute(x::RawExpression, r::CompiledRules) = SymbolicUtils.substitute(x, r.scalars)

"""
    with_conjugate_rules(r::CompiledRules) -> CompiledRules

Return a copy of `r` augmented with conjugate counterparts `conj(from) => conj(to)` for
every non-real rule key not already present in `r`.
"""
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
