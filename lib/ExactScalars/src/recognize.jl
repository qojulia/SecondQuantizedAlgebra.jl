const RAW_ZERO = SymbolicUtils.Const{SymbolicUtils.SymReal}(0)
const RAW_ONE = SymbolicUtils.Const{SymbolicUtils.SymReal}(1)

const ConstInt = Union{Int, Bool}
const ConstRational = Union{Int, BigInt, Bool, Rational{Int}, Rational{BigInt}}
const ConstReal = Union{ConstRational, Float64, BigFloat}
const ConstNumber = Union{
    ConstReal, Complex{Int}, Complex{BigInt}, ComplexF64, Complex{Bool},
    Complex{Rational{Int}}, Complex{Rational{BigInt}},
}
const ConstIrrational = Union{
    Irrational{:π}, Irrational{:ℯ}, Irrational{:γ}, Irrational{:φ}, Irrational{:catalan},
}

@inline is_const_zero(x::RawExpression) = SymbolicUtils.isconst(x) && SymbolicUtils._iszero(x)
@inline const_payload_isa(x::RawExpression, ::Type{T}) where {T} =
    SymbolicUtils.isconst(x) && x.val isa T

"""
    with_const(f, x)

`f` applied to the payload of the constant `x`, with the payload's concrete type, so that
every reader splits the untyped `x.val` the same way.
"""
function with_const(f::F, x::SymbolicUtils.BasicSymbolic) where {F}
    v = x.val
    v isa Int && return f(v)
    v isa Float64 && return f(v)
    v isa Rational{Int} && return f(v)
    v isa BigInt && return f(v)
    v isa Rational{BigInt} && return f(v)
    v isa BigFloat && return f(v)
    v isa Bool && return f(v)
    v isa Complex{Int} && return f(v)
    v isa Complex{BigInt} && return f(v)
    v isa ComplexF64 && return f(v)
    v isa Complex{Bool} && return f(v)
    v isa Complex{Rational{Int}} && return f(v)
    v isa Complex{Rational{BigInt}} && return f(v)
    v isa Irrational{:π} && return f(v)
    v isa Irrational{:ℯ} && return f(v)
    v isa Irrational{:γ} && return f(v)
    v isa Irrational{:φ} && return f(v)
    v isa Irrational{:catalan} && return f(v)
    throw(ArgumentError("not a literal constant: $x"))
end

@inline is_const_int(x::RawExpression) = const_payload_isa(x, ConstInt)
const_int(x::RawExpression) = Int(x.val::ConstInt)
@inline is_rational_exponent(x::RawExpression) = const_payload_isa(x, Rational{Int})
rational_exponent(x::RawExpression) = x.val::Rational{Int}
@inline is_exact_number(x::RawExpression) = const_payload_isa(x, ConstRational)
exact_number(x::RawExpression) = with_const(Rational{BigInt}, x)
@inline is_real_const(x::RawExpression) = const_payload_isa(x, ConstReal)
real_const_float(x::RawExpression) = with_const(Float64, x)
@inline exact_real_sign(x::Real) = x > 0 ? 1 : (x < 0 ? -1 : 0)
@inline exact_real_sign(_) = 0
const_sign(x::RawExpression) = is_real_const(x) ? with_const(exact_real_sign, x) : 0
is_const_minus_one(x::SymbolicUtils.BasicSymbolic) =
    SymbolicUtils.isconst(x) && x.val isa ConstReal && with_const(==(-1), x)
@inline is_numeric_const(x::RawExpression) = const_payload_isa(x, ConstNumber)
const_coeff(x::RawExpression) = with_const(to_cnum, x)
@inline is_float_const(x::RawExpression) = const_payload_isa(x, Union{ConstNumber, ConstIrrational})
const_complex(x::RawExpression) = with_const(ComplexF64, x)

"""
    raw_coeff(x, known_real)

The coefficient of the raw expression `x`: a number when `x` is a numeric constant, the raw
expression otherwise.
"""
@inline raw_coeff(x::RawExpression, known_real::Bool) =
    is_numeric_const(x) ? const_coeff(x) : symbolic_coeff(x, known_real)

"""
    raw_leaf(x, known_real = false)

The coefficient of a raw expression that has no polynomial form. Unlike `raw_coeff`, it
also recognizes a real expression and a lone unit phase.
"""
@noinline function raw_leaf(x::RawExpression, known_real::Bool = false)
    is_phase(x) && return phase_coeff(phase_argument(x))
    real_part, imaginary_part = raw_realimag(x)
    is_const_zero(imaginary_part) && return raw_coeff(real_part, true)
    return raw_coeff(x, known_real)
end

@inline function is_atom(b)
    b isa SymbolicUtils.BasicSymbolic || return false
    SymbolicUtils.issym(b) && return true
    SymbolicUtils.iscall(b) || return false
    op, args = SymbolicUtils.operation(b), SymbolicUtils.arguments(b)
    op === getindex && return true
    op === expim && return length(args) == 1 && SymbolicUtils.symtype(only(args)) <: Real
    (op === (+) || op === (*) || op === (^) || op === (/) || op === complex || length(args) != 1) &&
        return false
    argument = only(args)
    is_atom(argument) && return true
    (is_call_of(argument, *) && SymbolicUtils.symtype(argument) <: Real) || return false
    mul_args = SymbolicUtils.arguments(argument)
    if op === cos || op === sin || op === cosh || op === sinh
        return any(is_atom, mul_args) &&
            all(a -> is_atom(a) || (is_exact_number(a) && exact_number(a) > 0), mul_args)
    end
    return all(is_atom, mul_args)
end

@inline atom_coeff(x::RawExpression) = unit_monomial_coeff(x, 1 // 1)

@noinline function rational_power(basearg, r::Rational{Int}, x, real_root::Bool)
    if is_exact_number(basearg)
        value = exact_number(basearg)
        value >= 0 && return numeric_radical(value, r, x)
        (real_root || denominator(r) == 2) && return negative_radical(value, r, x, real_root)
    end
    return real_root ? raw_leaf(x) : pow_cnum_rational(to_cnum(basearg), r, x)
end

function to_cnum(x::RawExpression)
    is_numeric_const(x) && return const_coeff(x)
    is_pi_atom(x) && return atom_coeff(PI_ATOM)
    is_imaginary_unit(x) && return CNUM_IM
    SymbolicUtils.issym(x) && return atom_coeff(x)
    SymbolicUtils.iscall(x) || return raw_leaf(x)
    op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
    op === (+) && return recognize_sum(args)
    op === (*) && return recognize_prod(args)
    op === getindex && return atom_coeff(x)
    if op === (^) || op === sqrt || op === cbrt
        op === (^) && length(args) == 2 && is_const_int(args[2]) &&
            return pow_cnum_integer(to_cnum(args[1]), const_int(args[2]))
        base, r = radical_form(x)
        return iszero(r) ? raw_leaf(x) : rational_power(base, r, x, op === cbrt)
    elseif op === expim
        return length(args) == 1 ? phase_coeff(only(args)) : raw_leaf(x)
    elseif op === conj
        inner = to_cnum(args[1])
        return (is_native(inner) || is_phase(args[1])) ? conj(inner) :
            (is_atom(x) ? atom_coeff(x) : raw_leaf(x))
    elseif op === (/)
        length(args) == 2 || return raw_leaf(x)
        num = to_cnum(args[1])
        if is_const_int(args[2])
            d = const_int(args[2])
            return is_edge(d) ? (num / exact_coeff(d)) : (num * to_cnum(1 // d))
        end
        return num / to_cnum(args[2])
    elseif op === complex
        return length(args) == 2 ? cnum(Num(args[1]), Num(args[2])) : raw_leaf(x)
    end
    if length(args) == 1
        arg = only(args)
        if is_const_zero(arg)
            (op === exp || op === cos || op === cosh) && return CNUM_ONE
            (op === sin || op === tan || op === sinh || op === tanh) && return CNUM_ZERO
        end
        if (op === cos || op === sin || op === cosh || op === sinh) &&
                SymbolicUtils.symtype(arg) <: Real && leading_sign(arg) < 0
            normalized = op(SymbolicUtils.unwrap(scale_expanded(Num(arg), -1)))
            c = is_atom(normalized) ? atom_coeff(normalized) : raw_leaf(normalized)
            return (op === sin || op === sinh) ? -c : c
        end
    end
    return is_atom(x) ? atom_coeff(x) : raw_leaf(x)
end

function has_subterm(pred::F, x) where {F}
    x isa SymbolicUtils.BasicSymbolic || return false
    pred(x) && return true
    return SymbolicUtils.iscall(x) && any(a -> has_subterm(pred, a), SymbolicUtils.arguments(x))
end

function fold_tree(leaf::F, x::RawExpression) where {F}
    SymbolicUtils.iscall(x) || return leaf(x)
    op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
    if op === (+) || op === (*)
        result = fold_tree(leaf, args[1])
        for k in 2:lastindex(args)
            result = op(result, fold_tree(leaf, args[k]))
        end
        return result
    elseif op === (/) && length(args) == 2
        return fold_tree(leaf, args[1]) / fold_tree(leaf, args[2])
    elseif op === (^) && length(args) == 2 && is_const_int(args[2])
        return fold_tree(leaf, args[1])^const_int(args[2])
    end
    return leaf(x)
end

@noinline function recognize_sum(args)
    polys, znative, sym, have_sym = Poly[], CNUM_ZERO, CNUM_ZERO, false
    for a in args
        ca = to_cnum(a)
        t = ca.tail
        if t isa Native
            znative = znative + ca
            if znative.tail isa Poly
                push!(polys, znative.tail)
                znative = CNUM_ZERO
            end
        elseif t isa Poly
            push!(polys, t)
        else
            sym = sym + ca
            have_sym = true
        end
    end
    poly = if isempty(polys)
        znative
    elseif length(polys) == 1
        iszero(znative) ? poly_coeff(polys[1]) : csr_add_native(polys[1], native_scalar(znative))
    elseif length(polys) == 2 && iszero(znative)
        csr_poly_add(polys[1], polys[2])
    else
        csr_tiered_polys(csr_sum_polys_in_tier, polys, native_scalar(znative))
    end
    return have_sym ? poly + sym : poly
end

function csr_sum_polys_in_tier(
        ::Type{E}, polys::Vector{Poly}, constant::CoeffScalar,
    )::ExactScalar where {E <: ExactGaussian}
    builder = CSRBuilder{E}()
    for p in polys
        csr_builder_add_poly!(builder, p)
    end
    iszero(constant) || csr_builder_push_key!(builder, pack_scalar(E, as_tier(E, constant)), EMPTY_CSR_KEY)
    return csr_builder_finish!(builder)
end

@noinline function recognize_prod(args)
    factors, znative, other, have_other = Poly[], CNUM_ONE, CNUM_ONE, false
    for a in args
        ca = to_cnum(a)
        t = ca.tail
        if t isa Native
            znative = znative * ca
            if znative.tail isa Poly
                push!(factors, znative.tail)
                znative = CNUM_ONE
            end
        elseif t isa Poly && poly_nterms(t) == 1
            push!(factors, t)
        else
            other = mul_coeff_slow(other, ca)
            have_other = true
        end
    end
    mono = isempty(factors) ? znative :
        csr_tiered_polys(csr_product_monomials_in_tier, factors, native_scalar(znative))
    return have_other ? mul_coeff_slow(mono, other) : mono
end

function csr_product_monomials_in_tier(
        ::Type{E}, factors::Vector{Poly}, constant::CoeffScalar,
    )::ExactScalar where {E <: ExactGaussian}
    scalar::Union{ComplexF64, E} = as_tier(E, constant)
    syms, exps = RawExpression[], Rational{Int}[]
    for p in factors
        scalar = scalar_mul(scalar, as_tier(E, csr_term_scalar(p, 1)))
        @inbounds for k in Int(p.offsets[1]):(Int(p.offsets[2]) - 1)
            push!(syms, p.vars[p.var_ids[k]])
            push!(exps, p.exps[k])
        end
    end
    return iszero(scalar) ? CNUM_ZERO : from_csr_poly(csr_single_term(E, scalar, syms, exps))
end

function raw_product(x::RawExpression, y::RawExpression)
    rx, restx = split_radicals(x)
    ry, resty = split_radicals(y)
    (is_native(rx) && is_native(ry)) && return x * y
    return foldl(*, resty; init = foldl(*, restx; init = raw_tail(rx * ry)))
end
