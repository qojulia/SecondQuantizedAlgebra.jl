@enum QExprKind::UInt8 begin
    QEXPR_ADD
    QEXPR_MUL
    QEXPR_SIN
    QEXPR_COS
    QEXPR_EXPIM
end

"""
    QExpr <: QField

Type of operator expressions that contain formal functions such as `sin`, `cos` or `expim`.

Polynomials in the operators are kept in canonical form, with products reordered and like
terms collected. An expression containing a formal function cannot be brought into that
form, so it is held as written: products keep the order of factors on a shared subsystem,
factors on different subsystems are sorted, and products are not multiplied out over sums.
Exact operations act on the arguments: `adjoint`, [`substitute`](@ref),
[`change_index`](@ref), [`normal_order`](@ref), [`simplify`](@ref), [`expand`](@ref),
[`expand_completeness`](@ref), [`assume_distinct_index`](@ref), and frame changes with
[`conjugate`](@ref). A commutator with a formal function stays formal. Identities
between functions, including sine/cosine completeness and inverse exponential products,
are not applied automatically.

[`taylor`](@ref) turns a `QExpr` back into an ordinary polynomial. A symbolic [`Σ`](@ref)
over a formal function, [`normal_to_symmetric`](@ref), and [`symmetric_to_normal`](@ref)
require polynomial lowering. Static [`to_numeric`](@ref) instead evaluates the complete
arguments as finite matrices. [`average`](@ref), [`numeric_average`](@ref), `expect`, and
formal superoperator conversion require polynomial lowering. The type is public but
not exported.

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: QExpr

julia> a = Destroy(FockSpace(:cavity), :a);

julia> x = (a + a') * cos(a' * a);

julia> x isa QExpr, taylor(x, 0:0) isa QExpr
(true, false)

julia> x'
cos(a' * a) * (a + a')
```

See also [`sin`](@ref sin(::QField)), [`cos`](@ref cos(::QField)), [`expim`](@ref expim(::QField)), [`taylor`](@ref).
"""
struct QExpr{A} <: QField
    kind::QExprKind
    coeff::CNum
    args::Vector{Union{QAdd{A}, QExpr{A}}}
    function QExpr(kind::QExprKind, coeff::CNum, args::Vector{Union{QAdd{A}, QExpr{A}}}) where {A}
        iszero(coeff) && throw(
            ArgumentError("QExpr outer coefficient must be nonzero; use the canonical zero"),
        )
        if kind == QEXPR_ADD
            isequal(coeff, CNUM_ONE) || throw(
                ArgumentError("QExpr additive nodes require a unit outer coefficient"),
            )
        elseif kind == QEXPR_MUL
            length(args) == 1 && only(args) isa QAdd && !isequal(coeff, CNUM_ONE) &&
                throw(ArgumentError("a single-polynomial product requires a unit outer coefficient"))
        else
            length(args) == 1 || throw(
                ArgumentError("formal function nodes take exactly one argument"),
            )
        end
        return new{A}(kind, coeff, args)
    end
end

const QExprArg{A} = Union{QAdd{A}, QExpr{A}}

algebras(::QExpr{A}) where {A} = A

QExpr(kind::QExprKind, coeff::CNum, arg::QExprArg{A}) where {A} =
    QExpr(kind, coeff, QExprArg{A}[arg])

qexpr_zero(::Type{A}) where {A} = QExpr(QEXPR_ADD, CNUM_ONE, QExprArg{A}[])
qexpr_one(::Type{A}) where {A} = QExpr(QEXPR_MUL, CNUM_ONE, QExprArg{A}[])
qexpr_zero() = qexpr_zero(BuiltinAlgebras)
qexpr_one() = qexpr_one(BuiltinAlgebras)
qexpr_is_scalar(q::QExpr) = q.kind == QEXPR_MUL && isempty(q.args)

Base.zero(::Type{QExpr}) = qexpr_zero()
Base.zero(::Type{QExpr{A}}) where {A} = qexpr_zero(A)
Base.zero(q::QExpr) = qexpr_zero(algebras(q))
Base.one(::Type{QExpr}) = qexpr_one()
Base.one(::Type{QExpr{A}}) where {A} = qexpr_one(A)
Base.one(q::QExpr) = qexpr_one(algebras(q))
Base.iszero(q::QExpr) = q.kind == QEXPR_ADD && isempty(q.args)
Base.isone(q::QExpr) = qexpr_is_scalar(q) && isequal(q.coeff, CNUM_ONE)

qexpr_arg(q::QSym) = to_qadd(q)
qexpr_arg(q::QExprArg) = q

function with_algebras(::Type{A}, x::QExpr) where {A}
    args = QExprArg{A}[with_algebras(A, arg) for arg in x.args]
    return QExpr(x.kind, x.coeff, args)
end
with_algebras(::Type{A}, x::QExpr{A}) where {A} = x

function is_scalar_qadd(q::QAdd)
    isempty(q.indices) || return false
    length(q.arguments) == 1 || return false
    term = first(keys(q.arguments))
    return isempty(term.ops) && isempty(term.ne)
end
scalar_qadd_coeff(q::QAdd) = first(values(q.arguments))

function qexpr_from_qadd(q::QAdd{A}) where {A}
    iszero(q) && return qexpr_zero(A)
    is_scalar_qadd(q) && return QExpr(QEXPR_MUL, scalar_qadd_coeff(q), QExprArg{A}[])
    return QExpr(QEXPR_MUL, CNUM_ONE, QExprArg{A}[q])
end

function polynomial_body(q::QExpr{A}) where {A}
    (q.kind == QEXPR_MUL && length(q.args) == 1) || return (false, zero_qadd(A))
    body = only(q.args)
    body isa QAdd || return (false, zero_qadd(A))
    return (true, body)
end

function polynomial_qadd(q::QExpr{A}) where {A}
    qexpr_is_scalar(q) && return (true, single_qadd(q.coeff, no_ops(A)))
    iszero(q) && return (true, zero_qadd(A))
    return polynomial_body(q)
end

qexpr_same_body(a::QExpr, b::QExpr) = a.kind == b.kind && isequal(a.args, b.args)

function qexpr_scale(q::QExpr{A}, c::CNum) where {A}
    iszero(c) && return qexpr_zero(A)
    isequal(c, CNUM_ONE) && return q
    polynomial, body = polynomial_body(q)
    polynomial && return qexpr_from_qadd(body * c)
    if q.kind == QEXPR_ADD
        args = QExprArg{A}[]
        sizehint!(args, length(q.args))
        for arg in q.args
            push!(args, arg isa QAdd ? arg * c : qexpr_scale(arg, c))
        end
        return qexpr_sum(args)
    end
    new_c = q.coeff * c
    iszero(new_c) && return qexpr_zero(A)
    return QExpr(q.kind, new_c, copy(q.args))
end

function qexpr_collect_sum!(formal::Vector{QExpr{A}}, polynomial::QAddBuilder{A}, arg::QAdd{A}) where {A}
    iszero(arg) || accumulate!(polynomial, arg)
    return polynomial
end

function qexpr_collect_sum!(formal::Vector{QExpr{A}}, polynomial::QAddBuilder{A}, arg::QExpr{A}) where {A}
    iszero(arg) && return polynomial
    if arg.kind == QEXPR_ADD
        for child in arg.args
            qexpr_collect_sum!(formal, polynomial, child)
        end
    else
        is_polynomial, body = polynomial_qadd(arg)
        is_polynomial ? accumulate!(polynomial, body) : push!(formal, arg)
    end
    return polynomial
end

function qexpr_coalesce_formal(formal::Vector{QExpr{A}}) where {A}
    length(formal) <= 1 && return formal
    if length(formal) == 2
        a, b = formal
        if qexpr_same_body(a, b)
            new_c = a.coeff + b.coeff
            return iszero(new_c) ? QExpr{A}[] : QExpr{A}[QExpr(a.kind, new_c, copy(a.args))]
        end
        qexpr_body_less(b, a) && ((formal[1], formal[2]) = (b, a))
        return formal
    end
    sort!(formal; lt = qexpr_body_less)
    n = 0
    for arg in formal
        if n > 0 && qexpr_same_body(formal[n], arg)
            new_c = formal[n].coeff + arg.coeff
            iszero(new_c) ? (n -= 1) : (formal[n] = QExpr(arg.kind, new_c, copy(arg.args)))
        else
            n += 1
            formal[n] = arg
        end
    end
    return resize!(formal, n)
end

function qexpr_sum(raw::Vector{QExprArg{A}}) where {A}
    polynomial = QAddBuilder(A)
    formal = QExpr{A}[]
    sizehint!(formal, length(raw))
    for arg in raw
        qexpr_collect_sum!(formal, polynomial, arg)
    end

    formal = qexpr_coalesce_formal(formal)
    polynomial_value = build(polynomial)
    args = QExprArg{A}[]
    iszero(polynomial_value) || push!(args, polynomial_value)
    append!(args, formal)

    isempty(args) && return qexpr_zero(A)
    if length(args) == 1
        arg = only(args)
        return arg isa QExpr ? arg : qexpr_from_qadd(arg)
    end
    return QExpr(QEXPR_ADD, CNUM_ONE, args)
end

"""
    monomial_content(lead, coeffs)

Leading scalar of `lead` times each parameter's lowest power across `coeffs`, so dividing
every coefficient by it stays exact. A raw symbolic lead has no canonical scalar and
yields `CNUM_ONE`, which extracts nothing.
"""
function monomial_content(lead::CNum, coeffs)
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
            common_powers!(syms, exps, term)
        end
        isempty(syms) && break
    end
    scalar = scalar_coeff(monomial_scalar(m))
    isempty(syms) && return scalar
    return scalar * tiered(monomial_terms, EXACT_ONE, syms, exps)
end

function common_powers!(
        syms::Vector{RawExpression}, exps::Vector{Rational{Int}}, term::Monomial,
    )
    for k in reverse(eachindex(syms))
        j = position_of(t -> t === syms[k], term.syms)
        if iszero(j)
            deleteat!(syms, k)
            deleteat!(exps, k)
        else
            exps[k] = min(exps[k], term.exps[j])
        end
    end
    return syms
end

function depends_on_any_index(c::CNum, indices::Vector{Index})
    for idx in indices
        depends_on_index_term(c, no_ops(BuiltinAlgebras), idx) && return true
    end
    return false
end

function qexpr_split_content(q::QAdd{A}) where {A}
    uniform = allequal(values(q.arguments))
    content = if uniform
        first(values(q.arguments))
    else
        lead = argmin(term_order_key, keys(q.arguments))
        monomial_content(q.arguments[lead], values(q.arguments))
    end
    isequal(content, CNUM_ONE) && return (CNUM_ONE, q)
    depends_on_any_index(content, q.indices) && return (CNUM_ONE, q)
    scale = uniform ? CNUM_ONE : inv(content)
    if !uniform && is_native(scale)
        z = native_scalar(scale)
        z isa ComplexF64 && !isfinite(z) && return (CNUM_ONE, q)
    end
    d = QTermDict{A}()
    sizehint!(d, length(q.arguments))
    for (term, c) in q.arguments
        normalized = uniform ? CNUM_ONE : c * scale
        isequal(content * normalized, c) || return (CNUM_ONE, q)
        d[copy_key(term)] = normalized
    end
    return (content, QAdd(d, q.indices))
end

function split_term(term::QTerm, partition::Vector{Int})
    inside = filter(op -> op.space_index in partition, term.ops)
    outside = filter(op -> op.space_index ∉ partition, term.ops)
    return (QTerm(inside, EMPTY_NE), QTerm(outside, EMPTY_NE))
end

function qexpr_tensor_factors(q::QAdd{A})::Vector{QAdd{A}} where {A}
    spaces = acts_on(q)
    length(spaces) > 1 || return QAdd{A}[q]
    isempty(q.indices) || return QAdd{A}[q]
    any(term -> !isempty(term.ne), keys(q.arguments)) && return QAdd{A}[q]
    pivot = argmin(term_order_key, keys(q.arguments))
    pivot_coeff = q.arguments[pivot]
    for n in 1:div(length(spaces), 2), partition in combinations(spaces, n)
        left_key, right_key = split_term(pivot, partition)
        left = QTermDict{A}()
        right = QTermDict{A}()
        for (term, c) in q.arguments
            l, r = split_term(term, partition)
            if isequal(r, right_key)
                left[l] = isequal(c, pivot_coeff) ? CNUM_ONE : c / pivot_coeff
            end
            isequal(l, left_key) && (right[r] = c)
        end
        lpoly = QAdd(left, EMPTY_INDICES)
        rpoly = QAdd(right, EMPTY_INDICES)
        if isequal(lpoly * rpoly, q)
            return vcat(
                qexpr_tensor_factors(lpoly)::Vector{QAdd{A}}, qexpr_tensor_factors(rpoly)::Vector{QAdd{A}},
            )
        end
    end
    return QAdd{A}[q]
end

function qexpr_push_product!(factors::Vector{QExprArg{A}}, coeff::CNum, arg::QAdd{A}) where {A}
    iszero(arg) && return (CNUM_ZERO, true)
    if is_scalar_qadd(arg)
        coeff = coeff * scalar_qadd_coeff(arg)
        return (coeff, iszero(coeff))
    end
    parts = qexpr_tensor_factors(arg)
    if length(parts) > 1
        for part in parts
            coeff, stopped = qexpr_push_product!(factors, coeff, part)
            stopped && return (CNUM_ZERO, true)
        end
        return (coeff, false)
    end
    left = isempty(factors) ? arg : last(factors)
    if !isempty(factors) && left isa QAdd && !isdisjoint(acts_on(left), acts_on(arg))
        pop!(factors)
        merged = left * arg
        iszero(merged) && return (CNUM_ZERO, true)
        is_scalar_qadd(merged) || return qexpr_push_product!(factors, coeff, merged)
        coeff = coeff * scalar_qadd_coeff(merged)
    else
        content, normalized = qexpr_split_content(arg)
        coeff = coeff * content
        push!(factors, normalized)
    end
    return (coeff, iszero(coeff))
end

function qexpr_push_product!(factors::Vector{QExprArg{A}}, coeff::CNum, arg::QExpr{A}) where {A}
    iszero(arg) && return (CNUM_ZERO, true)
    coeff = coeff * arg.coeff
    iszero(coeff) && return (CNUM_ZERO, true)
    if arg.kind == QEXPR_MUL
        for factor in arg.args
            coeff, stopped = qexpr_push_product!(factors, coeff, factor)
            stopped && return (CNUM_ZERO, true)
        end
        return (coeff, false)
    end
    bare = isequal(arg.coeff, CNUM_ONE) ? arg :
        QExpr(arg.kind, CNUM_ONE, copy(arg.args))
    push!(factors, bare)
    return (coeff, false)
end

function qexpr_lex_order(factors::Vector{QExprArg{A}})::Vector{Int} where {A}
    spaces = [acts_on(f) for f in factors]
    odd = [qexpr_has_odd(f) for f in factors]
    remaining = collect(eachindex(factors))
    order = Int[]
    sizehint!(order, length(factors))
    while !isempty(remaining)
        best = 0
        for (pos, j) in enumerate(remaining)
            movable = true
            for k in view(remaining, 1:(pos - 1))
                (isdisjoint(spaces[k], spaces[j]) && !(odd[k] & odd[j])) || (movable = false; break)
            end
            movable || continue
            if best == 0 || qexpr_arg_less(factors[j], factors[remaining[best]])
                best = pos
            end
        end
        push!(order, remaining[best])
        deleteat!(remaining, best)
    end
    return order
end

qexpr_has_odd(q::QAdd) = any(t -> has_odd(t.ops), keys(q.arguments))
qexpr_has_odd(q::QExpr) = any(qexpr_has_odd, q.args)

function qexpr_commuting_order(factors::Vector{QExprArg{A}}, coeff::CNum) where {A}
    while length(factors) > 1
        order = qexpr_lex_order(factors)
        issorted(order) && break
        reordered = QExprArg{A}[]
        sizehint!(reordered, length(factors))
        for i in order
            coeff, stopped = qexpr_push_reordered!(reordered, coeff, factors[i])
            stopped && return (factors, CNUM_ZERO, true)
        end
        factors = reordered
    end
    return (factors, coeff, false)
end

function qexpr_push_reordered!(factors::Vector{QExprArg{A}}, coeff::CNum, arg::QExprArg{A}) where {A}
    if arg isa QAdd && !isempty(factors) && last(factors) isa QAdd &&
            !isdisjoint(acts_on(last(factors)), acts_on(arg))
        return qexpr_push_product!(factors, coeff, arg)
    end
    push!(factors, arg)
    return (coeff, false)
end

function qexpr_product(raw::Vector{QExprArg{A}}, coefficient::CNum = CNUM_ONE) where {A}
    factors = QExprArg{A}[]
    sizehint!(factors, length(raw))
    coeff = coefficient
    for arg in raw
        coeff, stopped = qexpr_push_product!(factors, coeff, arg)
        stopped && return qexpr_zero(A)
    end
    iszero(coeff) && return qexpr_zero(A)
    factors, coeff, stopped = qexpr_commuting_order(factors, coeff)
    stopped && return qexpr_zero(A)

    isempty(factors) && return QExpr(QEXPR_MUL, coeff, QExprArg{A}[])
    if all(factor -> factor isa QAdd, factors)
        polynomial = single_qadd(coeff, no_ops(A))
        for factor in factors
            factor isa QAdd && (polynomial = polynomial * factor)
        end
        return qexpr_from_qadd(polynomial)
    end
    if length(factors) == 1
        factor = only(factors)
        factor isa QExpr && return qexpr_scale(factor, coeff)
    end
    return QExpr(QEXPR_MUL, coeff, factors)
end

function qexpr_call(kind::QExprKind, arg::QExprArg{A}) where {A}
    if iszero(arg)
        kind == QEXPR_SIN && return qexpr_zero(A)
        (kind == QEXPR_COS || kind == QEXPR_EXPIM) && return qexpr_one(A)
    end
    return QExpr(kind, CNUM_ONE, arg)
end

function qexpr_rebuild(kind::QExprKind, coeff::CNum, args::Vector{QExprArg{A}}) where {A}
    if kind == QEXPR_ADD
        return qexpr_scale(qexpr_sum(args), coeff)
    elseif kind == QEXPR_MUL
        return qexpr_product(args, coeff)
    end
    return qexpr_scale(qexpr_call(kind, only(args)), coeff)
end

"""
    sin(A)

Sine of an operator expression, kept as a formal function.

No series is expanded. The function enters sums and products like any other operator, and
keeps its position relative to operators on the same subsystem. `A` may be any operator
expression. Use [`taylor`](@ref) to turn the function into a polynomial.

# Examples
```jldoctest
julia> a = Destroy(FockSpace(:cavity), :a);

julia> sin(a + a') * a
sin(a + a') * a

julia> taylor(sin(a + a'), 0:3)
1//2 * a + 1//2 * a' - 1//6 * a * a * a - 1//2 * a' * a * a - 1//2 * a' * a' * a - 1//6 * a' * a' * a'
```

See also [`cos`](@ref cos(::QField)), [`expim`](@ref expim(::QField)), [`taylor`](@ref).
"""
Base.sin(q::QField) = qexpr_call(QEXPR_SIN, qexpr_arg(q))

"""
    cos(A)

Cosine of an operator expression, kept as a formal function.

No series is expanded. The function enters sums and products like any other operator, and
keeps its position relative to operators on the same subsystem; a commutator with it stays
formal. `A` may be any operator expression. Use [`taylor`](@ref) to turn the function into a
polynomial.

# Examples
```jldoctest
julia> a = Destroy(FockSpace(:cavity), :a);

julia> commutator(cos(a + a'), a)
-a * cos(a + a') + cos(a + a') * a

julia> taylor(cos(a + a'), 0:2)
1//2 - 1//2 * a * a - a' * a - 1//2 * a' * a'
```

See also [`sin`](@ref sin(::QField)), [`expim`](@ref expim(::QField)), [`taylor`](@ref).
"""
Base.cos(q::QField) = qexpr_call(QEXPR_COS, qexpr_arg(q))

qexpr_provably_hermitian(q::Union{QSym, QAdd}) = iszero(simplify(q - adjoint(q)))
qexpr_provably_hermitian(q::QExpr) = isequal(q, adjoint(q))

"""
    expim(A)

Exponential of `im` times a Hermitian operator expression, kept as a formal function.

The result is the unitary ``e^{iA}``. `A` must be Hermitian as written, meaning that
`A - A'` simplifies to zero; parameters in it must therefore be real. Otherwise an
`ArgumentError` is thrown. No series is expanded until [`taylor`](@ref) is called, and
products such as ``e^{iA} e^{-iA}`` are not combined. General operator `exp(A)` is
unsupported; use `expim(A)` for this unitary exponential. To change the frame of an expression
by such a unitary, use a [`UnitaryTransform`](@ref), which applies ``e^{iA} X e^{-iA}``
exactly.

# Examples
```jldoctest
julia> a = Destroy(FockSpace(:cavity), :a);

julia> @variables θ;

julia> U = expim(θ * a' * a)
exp(im*(θ * a' * a))

julia> taylor(U, 0:1)
1 + θim * a' * a

julia> expim(a)
ERROR: ArgumentError: `expim(::QField)` requires a provably Hermitian argument
[...]
```

See also [`taylor`](@ref), [`UnitaryTransform`](@ref), [`expim(::Real)`](@ref expim(::Real)).
"""
function expim(q::QField)
    qexpr_provably_hermitian(q) || throw(
        ArgumentError("`expim(::QField)` requires a provably Hermitian argument"),
    )
    return qexpr_call(QEXPR_EXPIM, qexpr_arg(q))
end

Base.:+(a::QExpr) = a
Base.:+(a::QExpr{A}, b::QExprArg{A}) where {A} = qexpr_sum(QExprArg{A}[a, b])
Base.:+(a::QAdd{A}, b::QExpr{A}) where {A} = qexpr_sum(QExprArg{A}[a, b])
Base.:+(a::QExpr{A}, b::Op{A}) where {A} = qexpr_sum(QExprArg{A}[a, to_qadd(b)])
Base.:+(a::Op{A}, b::QExpr{A}) where {A} = qexpr_sum(QExprArg{A}[to_qadd(a), b])
Base.:+(a::QExpr{A}, b::Coefficient) where {A} =
    qexpr_sum(QExprArg{A}[a, single_qadd(to_cnum(b), no_ops(A))])
Base.:+(a::Coefficient, b::QExpr) = b + a
Base.:+(a::QExpr, b::Union{Op, QAdd, QExpr}) =
    with_algebras(joint_algebras(a, b), a) + with_algebras(joint_algebras(a, b), b)
Base.:+(a::Union{Op, QAdd}, b::QExpr) =
    with_algebras(joint_algebras(a, b), a) + with_algebras(joint_algebras(a, b), b)

Base.:-(a::QExpr) = qexpr_scale(a, CNUM_NEG1)

Base.:*(a::QExpr{A}, b::QExprArg{A}) where {A} = qexpr_product(QExprArg{A}[a, b])
Base.:*(a::QAdd{A}, b::QExpr{A}) where {A} = qexpr_product(QExprArg{A}[a, b])
Base.:*(a::QExpr{A}, b::Op{A}) where {A} = qexpr_product(QExprArg{A}[a, to_qadd(b)])
Base.:*(a::Op{A}, b::QExpr{A}) where {A} = qexpr_product(QExprArg{A}[to_qadd(a), b])
Base.:*(a::QExpr, b::Coefficient) = qexpr_scale(a, to_cnum(b))
Base.:*(a::Coefficient, b::QExpr) = qexpr_scale(b, to_cnum(a))
Base.:*(a::QExpr, b::Union{Op, QAdd, QExpr}) =
    with_algebras(joint_algebras(a, b), a) * with_algebras(joint_algebras(a, b), b)
Base.:*(a::Union{Op, QAdd}, b::QExpr) =
    with_algebras(joint_algebras(a, b), a) * with_algebras(joint_algebras(a, b), b)

Base.:/(a::QExpr, b::Number) =
    b isa Integer && !(b isa Bool) && !iszero(b) ? a * (1 // b) : a * inv(b)
Base.:/(a::QExpr, b::Coefficient) = qexpr_scale(a, inv(to_cnum(b)))
Base.://(a::QExpr, b::Integer) = a * (1 // b)
Base.://(a::QExpr, b::Coefficient) = a / b
Base.inv(::QExpr) = throw(ArgumentError("Negative powers not supported"))

function Base.:^(a::QExpr{A}, n::Integer) where {A}
    n >= 0 || throw(ArgumentError("Negative powers not supported"))
    n == 0 && return qexpr_one(A)
    n == 1 && return a
    n <= typemax(Int) || throw(ArgumentError("Power is too large for this platform"))
    factors = Vector{QExprArg{A}}(undef, Int(n))
    fill!(factors, a)
    return qexpr_product(factors)
end

function Base.isequal(a::QExpr, b::QExpr)
    return a.kind == b.kind && isequal(a.coeff, b.coeff) && isequal(a.args, b.args)
end
Base.:(==)(a::QExpr, b::QExpr) = isequal(a, b)
Base.hash(q::QExpr, h::UInt) = hash(q.args, hash(q.coeff, hash(q.kind, hash(:QExpr, h))))

function qexpr_arg_less(a::QExprArg, b::QExprArg)
    if a isa QAdd
        b isa QAdd || return true
        return !isequal(a, b) && canonical_isless(a, b)
    end
    b isa QAdd && return false
    return !isequal(a, b) && canonical_isless(a, b)
end

function qexpr_args_less(a::Vector{QExprArg{A}}, b::Vector{QExprArg{A}}) where {A}
    n = min(length(a), length(b))
    @inbounds for i in 1:n
        isequal(a[i], b[i]) && continue
        return qexpr_arg_less(a[i], b[i])
    end
    return length(a) < length(b)
end

qexpr_body_less(a::QExpr, b::QExpr) =
    a.kind == b.kind ? qexpr_args_less(a.args, b.args) : a.kind < b.kind

function canonical_isless(a::QExpr, b::QExpr)
    a.kind != b.kind && return a.kind < b.kind
    isequal(a.args, b.args) || return qexpr_args_less(a.args, b.args)
    return isless(coeff_key(a.coeff), coeff_key(b.coeff))
end

function Base.adjoint(q::QExpr{A})::QExpr{A} where {A}
    q.kind == QEXPR_EXPIM && return qexpr_scale(qexpr_call(q.kind, -adjoint(only(q.args))), conj(q.coeff))
    q.kind == QEXPR_MUL || return map_args(adjoint, q, conj(q.coeff))
    return qexpr_product(QExprArg{A}[adjoint(arg) for arg in Iterators.reverse(q.args)], conj(q.coeff))
end
