const NO_SUBS = Dict{QSym, Union{}}()
const EMPTY_SITES = Dict{Int, Vector{Int}}()

"""
    NumericContext(backend, basis, op_subs, sites)

Settings of one numeric conversion, passed through the numeric core.

It holds the backend singleton, the opaque per-backend `basis`, the operator-substitution
dict `op_subs`, and the indexed `sites` map (empty for the non-indexed path). All fields are concrete via the type parameters, so the context never
widens inference.
"""
struct NumericContext{BE <: NumericBackend, B, SUBS <: AbstractDict}
    backend::BE
    basis::B
    op_subs::SUBS
    sites::Dict{Int, Vector{Int}}
end

NumericContext(be::NumericBackend, basis, op_subs::AbstractDict = NO_SUBS) =
    NumericContext(be, basis, op_subs, EMPTY_SITES)

function numeric_leaf(op::Op, ctx::NumericContext)
    haskey(ctx.op_subs, op) && return ctx.op_subs[op]
    return embedded_leaf(op, resolve_slot(op, ctx.sites), ctx)
end

@noinline odd_numeric_error(op::Op) = throw(
    ArgumentError(
        "numeric conversion of the odd operator $op is not supported: embedding it in a " *
            "tensor product would drop its anticommutation with other odd operators",
    ),
)

function site_numeric_operator(be::NumericBackend, op::Op, subbasis)
    op_is_odd(op) && odd_numeric_error(op)
    return with_algebra(alg -> numeric_operator(be, alg, op, subbasis), algebras(op), op.kind)
end

function embedded_leaf(op::Op, slot::Int, ctx::NumericContext)
    subbasis = numeric_subbasis(ctx.backend, ctx.basis, slot)
    leaf = site_numeric_operator(ctx.backend, op, subbasis)
    return numeric_embed(ctx.backend, ctx.basis, slot, leaf)
end

leaf_cache(::Type{A}, ::C) where {A, C <: NumericContext} = Dict{Tuple{Op{A}, Int}, Base.promote_op(numeric_leaf, Op{A}, C)}()

function term_factors(ops::Vector{Op{A}}, ctx::NumericContext, leaves::Dict{Tuple{Op{A}, Int}, L}) where {A, L}
    factors = Vector{L}(undef, length(ops))
    for (k, op) in enumerate(ops)
        factors[k] = cached_leaf(op, ctx, leaves)
    end
    return factors
end

function cached_leaf(op::Op{A}, ctx::NumericContext, leaves::Dict{Tuple{Op{A}, Int}, L}) where {A, L}
    haskey(ctx.op_subs, op) && return ctx.op_subs[op]
    slot = resolve_slot(op, ctx.sites)
    return get!(() -> embedded_leaf(op, slot, ctx), leaves, (op, slot))
end

const OpTerm{A} = Tuple{ComplexF64, Vector{Op{A}}}

op_terms(q::QAdd{A}) where {A} = OpTerm{A}[(to_complex(c), term.ops) for (term, c) in q.arguments]

function assemble_op_terms(terms::Vector{OpTerm{A}}, ctx::NumericContext) where {A}
    leaves = leaf_cache(A, ctx)
    numeric_terms = [(c, term_factors(ops, ctx, leaves)) for (c, ops) in terms]
    isempty(numeric_terms) && push!(numeric_terms, (0.0im, term_factors(no_ops(A), ctx, leaves)))
    return numeric_assemble(ctx.backend, ctx.basis, numeric_terms)
end

static_operator(terms::Vector{OpTerm{A}}, ctx::NumericContext, op_type) where {A} =
    numeric_materialize(ctx.backend, assemble_op_terms(terms, ctx), op_type)
function static_operator(q::QAdd, ctx::NumericContext, op_type)
    isempty(q.indices) && return static_operator(op_terms(q), ctx, op_type)
    return streamed_sum(q, ctx, op_type)
end

to_numeric_lazy(op::Op, ctx::NumericContext) = numeric_leaf(op, ctx)
to_numeric_lazy(q::QAdd, ctx::NumericContext) = assemble_op_terms(op_terms(q), ctx)

const TDCoeff = Union{ComplexF64, Function}

function td_coeff(c::Complex{Num}, basevars::Vector{Num}, @nospecialize(valuefuncs), p_aware::Bool)
    coeff_is_const(c) && return to_complex(c)
    for (k, variable) in enumerate(basevars)
        isequal(real(c), variable) && iszero(imag(c)) && return valuefuncs[k]::Function
    end
    check_time_variables(c, basevars)
    pref = compile_coeff(c, basevars...)
    return at_time((t, vals) -> pref(vals...), valuefuncs, p_aware)
end

to_numeric_td(q::QAdd, ctx::NumericContext, time_parameter) =
    to_numeric_td(coeff_terms(q), ctx, time_parameter)

function to_numeric_td(terms::Vector{CoeffTerm{A}}, ctx::NumericContext, time_parameter) where {A}
    basevars, valuefuncs, p_aware = time_basis(time_parameter)
    leaves = leaf_cache(A, ctx)
    no_factors = term_factors(no_ops(A), ctx, leaves)
    td_terms = Tuple{TDCoeff, typeof(no_factors)}[]
    for (c_, ops) in terms
        coef = td_coeff(to_num(c_), basevars, valuefuncs, p_aware)
        push!(td_terms, (coef, term_factors(ops, ctx, leaves)))
    end
    isempty(td_terms) && push!(td_terms, (0.0im, no_factors))
    return numeric_assemble_td(ctx.backend, ctx.basis, td_terms)
end

numeric_operator_dict(::NumericBackend, operators::Dict{QSym, Union{}}, ::Bool) = operators
function numeric_operator_dict(be::NumericBackend, operators::AbstractDict, adjoint_ops::Bool)
    explicit = Dict(operator_key(k) => v for (k, v) in operators)
    adjoints = Dict(Base.adjoint(k) => operator_adjoint(be, v) for (k, v) in explicit if adjoint_ops)
    out = Dict{keytype(explicit), Union{valtype(explicit), valtype(adjoints)}}()
    return merge!(out, adjoints, explicit)
end

operator_adjoint(::NumericBackend, v) = Base.adjoint(v)

operator_key(k::Op) = k
operator_key(k) = throw(ArgumentError("operator substitution key `$k` is not a QSym"))

function to_numeric_kw(
        be::NumericBackend, op, b; parameter, time_parameter, operators, adjoint_ops, op_type,
        default_time_dependence::Bool = true, sites::AbstractDict = EMPTY_SITES,
    )
    rules = expand_parameter(parameter)
    tp = normalize_time_parameter(time_parameter)
    ops = numeric_operator_dict(be, operators, adjoint_ops)
    site_map = sites === EMPTY_SITES ? EMPTY_SITES : Dict{Int, Vector{Int}}(sites)
    ctx = NumericContext(be, b, ops, site_map)
    tp = numeric_time_parameters(op, ctx, rules, tp, default_time_dependence)
    if op isa QAdd && !isempty(op.indices)
        return indexed_result(apply_parameter(op, rules), ctx, rules.scalars, tp, op_type)
    end
    return to_numeric_translated(op, ctx, rules, tp, op_type)
end

numeric_time_parameters(op, ctx::NumericContext, rules::SubstitutionRules, tp, ::Bool) = tp

apply_parameter(q::QAdd, r::SubstitutionRules) = substitute_with(q, r)

apply_parameter(x::Complex{Num}, r::SubstitutionRules) =
    isempty(r.scalars) ? x : Complex{Num}(
        Num(SymbolicUtils.substitute(raw_rule(real(x)), r.scalars)),
        Num(SymbolicUtils.substitute(raw_rule(imag(x)), r.scalars)),
    )
apply_parameter(x::Number, r::SubstitutionRules) =
    isempty(r.scalars) ? x : SymbolicUtils.substitute(raw_rule(x), r.scalars)
apply_parameter(x::SymbolicUtils.BasicSymbolic, r::SubstitutionRules) =
    isempty(r.scalars) ? x : SymbolicUtils.substitute(x, r.scalars)

to_numeric_translated(op::QSym, ctx::NumericContext, parameter, time_parameter, op_type) =
    to_numeric_translated(to_qadd(op), ctx, parameter, time_parameter, op_type)

function to_numeric_translated(op::QAdd, ctx::NumericContext, parameter, time_parameter, op_type)
    op_ = apply_parameter(op, parameter)
    isempty(time_parameter) && return static_operator(op_, ctx, op_type)
    check_td_op_type(op_type)
    if !isempty(op_.indices)
        ctx = sum_context(op_, ctx)
        terms = unrolled_terms(op_, ctx.sites, split_scalar_subs(NO_SCALAR_SUBS))
        return to_numeric_td(terms, ctx, time_parameter)
    end
    return to_numeric_td(op_, ctx, time_parameter)
end

function to_numeric_translated(
        arg::Union{Number, SymbolicUtils.BasicSymbolic}, ctx::NumericContext, parameter, time_parameter, op_type,
    )
    arg_sub = apply_parameter(arg, parameter)
    c = as_cnum(arg_sub)
    if isempty(time_parameter)
        coeff_is_const(c) || throw(
            ArgumentError(
                "cannot translate symbolic scalar `$arg_sub` without a value: supply it via " *
                    "`parameter` or `time_parameter`.",
            ),
        )
        return numeric_materialize(ctx.backend, to_complex(c) * numeric_identity(ctx.backend, ctx.basis), op_type)
    end
    check_td_op_type(op_type)
    return to_numeric_td(single_qadd(to_cnum(c), no_ops(BuiltinAlgebras)), ctx, time_parameter)
end

function check_td_op_type(op_type)
    (op_type isa EagerOperator || op_type === identity) && return op_type
    throw(
        ArgumentError(
            "op_type is not supported when time_parameter is non-empty; native " *
                "time-dependent operators cannot be materialized once at conversion time",
        ),
    )
end
