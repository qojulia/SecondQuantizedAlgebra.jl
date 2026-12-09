"""
    map_args(f, q::QExpr, coeff = q.coeff, args...; kwargs...)

`q` with each argument `x` replaced by `f(x, args...; kwargs...)` and its coefficient by
`coeff`. `f` must reach its `QAdd` and `QExpr` arguments through different methods, as a
generic function does and a closure does not: inference widens a method that a recursion
calls with both, and the widened `QAdd` loses its algebras.
"""
function map_args(f::F, q::QExpr{A}, coeff::CNum = q.coeff, args...; kwargs...)::QExpr{A} where {F, A}
    q.kind == QEXPR_ADD || q.kind == QEXPR_MUL ||
        return qexpr_scale(qexpr_call(q.kind, f(only(q.args), args...; kwargs...)), coeff)
    return qexpr_rebuild(q.kind, coeff, QExprArg{A}[f(arg, args...; kwargs...) for arg in q.args])
end

function substitute_with(q::QExpr{A}, r::SubstitutionRules) where {A}
    (iszero(q) || isempty(r)) && return q
    new_coeff = substitute_cnum(q.coeff, r)
    iszero(new_coeff) && return qexpr_zero(A)
    q.kind == QEXPR_EXPIM || return map_args(substitute_with, q, new_coeff, r)
    new_arg = substitute_with(only(q.args), r)
    qexpr_provably_hermitian(new_arg) || throw(
        ArgumentError("substitution made the argument of `expim(::QField)` non-Hermitian"),
    )
    return qexpr_scale(qexpr_call(q.kind, new_arg), new_coeff)
end

SymbolicUtils.substitute(q::QExpr, rules::AbstractDict; replace_adjoint::Bool = true) =
    substitute_with(q, SubstitutionRules(rules, replace_adjoint))

function change_index(q::QExpr, m::IndexMap)
    renames_nothing(m) && return q
    return map_args(change_index, q, change_index(q.coeff, m), m)
end

get_indices(q::QExpr) = sort!(unique!(mapreduce(get_indices, vcat, q.args; init = Index[])))

get_operators(q::QExpr{A}) where {A} =
    sort!(unique!(mapreduce(get_operators, vcat, q.args; init = Op{A}[])); by = order_key)

function acts_on(q::QExpr)
    spaces = Int[]
    for arg in q.args
        append!(spaces, acts_on(arg))
    end
    return unique!(sort!(spaces))
end

function Symbolics.get_variables(q::QExpr, varlist...; kwargs...)
    vars = Symbolics.get_variables!(SymbolicUtils.BasicSymbolic[], q, varlist...; kwargs...)
    unique!(vars)
    sort!(vars; by = string)
    return vars
end

function Symbolics.get_variables!(buffer, q::QExpr, varlist...; kwargs...)
    Symbolics.get_variables!(buffer, real(q.coeff), varlist...; kwargs...)
    Symbolics.get_variables!(buffer, imag(q.coeff), varlist...; kwargs...)
    for arg in q.args
        Symbolics.get_variables!(buffer, arg, varlist...; kwargs...)
    end
    return buffer
end

normal_order(q::QExpr) = map_args(normal_order, q)

SymbolicUtils.simplify(q::QExpr; kwargs...) =
    map_args(SymbolicUtils.simplify, q, simplify_prefactor(q.coeff; kwargs...); kwargs...)

Symbolics.expand(q::QExpr; kwargs...) =
    map_args(Symbolics.expand, q, expand_prefactor(q.coeff; kwargs...); kwargs...)

expand_completeness(q::QExpr) = map_args(expand_completeness, q)

assume_distinct_index(q::QExpr, pairs::Vector{Tuple{Index, Index}}) =
    map_args(assume_distinct_index, q, q.coeff, pairs)

commutator(a::QExpr, b::Union{QSym, QAdd, QExpr}) = a * b - b * a
commutator(a::Union{QSym, QAdd}, b::QExpr) = a * b - b * a
commutator(::QExpr{A}, ::Number) where {A} = qexpr_zero(A)
commutator(::Number, ::QExpr{A}) where {A} = qexpr_zero(A)
