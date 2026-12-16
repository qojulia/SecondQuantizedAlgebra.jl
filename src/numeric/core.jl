const NO_SUBS = Dict{QSym, Union{}}()
const EMPTY_SITES = Dict{Int, Vector{Int}}()

"""
    NumericContext(backend, basis, op_subs, sites)

Settings of one numeric conversion, passed through the numeric core.

Holds the backend singleton, opaque per-backend `basis`, sparse operator-substitution dict
`op_subs`, and indexed `sites` map (empty for the non-indexed path). All fields are concrete
via type parameters so the context never widens inference.
"""
struct NumericContext{BE <: NumericBackend, B, SUBS <: AbstractDict}
    backend::BE
    basis::B
    op_subs::SUBS
    sites::Dict{Int, Vector{Int}}
end

NumericContext(be::NumericBackend, basis, op_subs::AbstractDict = NO_SUBS) =
    NumericContext(be, basis, op_subs, EMPTY_SITES)

@noinline odd_numeric_error(op::Op) = throw(
    ArgumentError(
        "numeric conversion of the odd operator $op is not supported: embedding it in a " *
            "tensor product would drop its anticommutation with other odd operators",
    ),
)

@noinline sub_size_error(op::Op, sz::Tuple{Int, Int}, n::Int) = throw(
    DimensionMismatch(
        "operator substitution for `$op` has size $sz, expected ($n, $n) for the full basis",
    ),
)

@noinline leaf_size_error(op::Op, sz::Tuple{Int, Int}, n::Int) = throw(
    DimensionMismatch("`numeric_operator` for `$op` returned size $sz, expected ($n, $n) for its subsystem"),
)

function local_leaf_matrix(op::Op, slot::Int, ctx::NumericContext)
    op_is_odd(op) && odd_numeric_error(op)
    return with_subbasis(ctx.backend, ctx.basis, slot) do subbasis
        with_algebra(algebras(op), op.kind) do alg
            m = to_sparse_complex(numeric_operator(ctx.backend, alg, op, subbasis))
            n = numeric_dim(ctx.backend, subbasis)
            size(m) == (n, n) || leaf_size_error(op, size(m), n)
            m
        end
    end
end

@inline is_substituted(::NumericContext{<:NumericBackend, <:Any, Dict{QSym, Union{}}}, ::Op) = false
@inline is_substituted(ctx::NumericContext, op::Op) = haskey(ctx.op_subs, op)

struct NoLeafCache end

@inline fetch_leaf_matrix(op::Op, slot::Int, ctx::NumericContext, ::NoLeafCache) =
    local_leaf_matrix(op, slot, ctx)
@inline fetch_leaf_matrix(op::Op, slot::Int, ctx::NumericContext, cache::Dict) =
    get!(() -> local_leaf_matrix(op, slot, ctx), cache, (op, slot))

"""
    find_local_slot(factors, slot) -> Int

Position of the last factor on `slot` that a new factor can contract with, or `0`. Distinct
local slots commute, so the scan only stops at a full-space substitution (`slot == 0`).
"""
function find_local_slot(factors::Vector{NumericFactor}, slot::Int)
    for k in length(factors):-1:1
        sk = factors[k][1]
        sk == 0 && return 0
        sk == slot && return k
    end
    return 0
end

function contract_local_factors(ops::Vector{Op{A}}, ctx::NumericContext, cache = NoLeafCache()) where {A}
    factors = NumericFactor[]
    sizehint!(factors, length(ops))
    for op in ops
        if is_substituted(ctx, op)
            push!(factors, (0, ctx.op_subs[op]))
        else
            slot = resolve_slot(op, ctx.sites)
            m = fetch_leaf_matrix(op, slot, ctx, cache)
            pos = find_local_slot(factors, slot)
            if pos > 0
                factors[pos] = (slot, factors[pos][2] * m)
            else
                push!(factors, (slot, m))
            end
        end
    end
    return factors
end

op_product_matrix(ops::Vector{<:Op}, ctx::NumericContext, dims, cache) =
    term_sparse_matrix(contract_local_factors(ops, ctx, cache), ctx.backend, dims)

const OpTerm{A} = Tuple{ComplexF64, Vector{Op{A}}}

op_terms(q::QAdd{A}) where {A} = OpTerm{A}[(to_complex(c), term.ops) for (term, c) in q.arguments]

function lazy_terms(terms::Vector{OpTerm{A}}, ctx::NumericContext) where {A}
    cache = Dict{Tuple{Op{A}, Int}, SparseMat}()
    out = LazyTerm[(c, contract_local_factors(ops, ctx, cache)) for (c, ops) in terms]
    isempty(out) && push!(out, (0.0im, NumericFactor[]))
    return out
end

function single_op_factor(op::Op, ctx::NumericContext)
    is_substituted(ctx, op) && return (0, ctx.op_subs[op])
    slot = resolve_slot(op, ctx.sites)
    return (slot, local_leaf_matrix(op, slot, ctx))
end

function single_op_sparse(op::Op, ctx::NumericContext)
    dims = subbasis_dims(ctx.backend, ctx.basis)
    return embed_factor(numeric_kron_order(ctx.backend), dims, single_op_factor(op, ctx))
end

function assemble_op_terms_sparse(terms::Vector{OpTerm{A}}, ctx::NumericContext) where {A}
    dims = subbasis_dims(ctx.backend, ctx.basis)
    n = prod(dims)
    if length(terms) == 1 && length(last(only(terms))) <= 2
        return weighted_sum(((_, ops),) -> op_product_matrix(ops, ctx, dims, NoLeafCache()), terms, n)
    end
    cache = Dict{Tuple{Op{A}, Int}, SparseMat}()
    return weighted_sum(((_, ops),) -> op_product_matrix(ops, ctx, dims, cache), terms, n)
end

eager_operator(m::SparseMat, ctx::NumericContext, op_type) =
    apply_op_type(ctx.backend, numeric_wrap(ctx.backend, ctx.basis, m), op_type)

function static_operator(terms::Vector{OpTerm{A}}, ctx::NumericContext, op_type) where {A}
    op_type === identity && return numeric_lazy(ctx.backend, ctx.basis, lazy_terms(terms, ctx))
    return eager_operator(assemble_op_terms_sparse(terms, ctx), ctx, op_type)
end

function static_operator(op::Op, ctx::NumericContext, op_type)
    op_type === identity && return to_numeric_lazy(op, ctx)
    return eager_operator(single_op_sparse(op, ctx), ctx, op_type)
end

function static_operator(q::QAdd, ctx::NumericContext, op_type)
    isempty(q.indices) && return static_operator(op_terms(q), ctx, op_type)
    return streamed_sum(q, checked_sum_context(q, ctx), op_type, EMPTY_SPLIT_SCALAR_RULES)
end

to_numeric_lazy(op::Op, ctx::NumericContext) =
    numeric_lazy(ctx.backend, ctx.basis, LazyTerm[(1.0 + 0.0im, NumericFactor[single_op_factor(op, ctx)])])
to_numeric_lazy(q::QAdd, ctx::NumericContext) = static_operator(q, ctx, identity)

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

const SparseCoeffTerm = Tuple{CNum, SparseMat}

function sparse_coeff_terms(terms::Vector{CoeffTerm{A}}, ctx::NumericContext) where {A}
    dims = subbasis_dims(ctx.backend, ctx.basis)
    cache = Dict{Tuple{Op{A}, Int}, SparseMat}()
    out = SparseCoeffTerm[(c, op_product_matrix(ops, ctx, dims, cache)) for (c, ops) in terms]
    isempty(out) && push!(out, (CNUM_ZERO, sparse_identity(prod(dims))))
    return out
end

function time_coefficients(terms::Vector{SparseCoeffTerm}, time_parameter)
    basevars, valuefuncs, p_aware = time_basis(time_parameter)
    coeffs = TDCoeff[td_coeff(to_num(c), basevars, valuefuncs, p_aware) for (c, _) in terms]
    return coeffs, SparseMat[m for (_, m) in terms], p_aware
end

to_numeric_td(q::QAdd, ctx::NumericContext, time_parameter) =
    to_numeric_td(coeff_terms(q), ctx, time_parameter)
to_numeric_td(terms::Vector{<:CoeffTerm}, ctx::NumericContext, time_parameter) =
    to_numeric_td(sparse_coeff_terms(terms, ctx), ctx, time_parameter)

function to_numeric_td(terms::Vector{SparseCoeffTerm}, ctx::NumericContext, time_parameter)
    coeffs, mats, _ = time_coefficients(terms, time_parameter)
    return time_dependent_operator(coeffs, mats, ctx)
end

function time_dependent_operator(coeffs::Vector{TDCoeff}, mats::Vector{SparseMat}, ctx::NumericContext)
    ops = [numeric_wrap(ctx.backend, ctx.basis, m) for m in mats]
    return numeric_time_dependent(ctx.backend, ctx.basis, coeffs, ops)
end

numeric_operator_dict(::NumericBackend, ::Any, operators::Dict{QSym, Union{}}, ::Bool) = operators
function numeric_operator_dict(be::NumericBackend, basis, operators::AbstractDict, adjoint_ops::Bool)
    isempty(operators) && return NO_SUBS
    n = total_dim(be, basis)
    out = Dict{Op, SparseMat}()
    sizehint!(out, adjoint_ops ? 2 * length(operators) : length(operators))
    for (k, v) in operators
        op = operator_key(k)
        source = numeric_matrix(be, v)
        size(source) == (n, n) || sub_size_error(op, size(source), n)
        m = to_sparse_complex(source)
        out[op] = m === source ? copy(m) : m
        if adjoint_ops
            adj = Base.adjoint(op)
            haskey(operators, adj) || (out[adj] = copy(adjoint(m)))
        end
    end
    return out
end

operator_key(k::Op) = k
@noinline operator_key(k) = throw(ArgumentError("operator substitution key `$k` is not a QSym"))

function parameter_variables!(variables::Vector{Num}, c::CNum)
    is_native(c) && return variables
    append!(variables, Num.(coefficient_variables(to_num(c))))
    return variables
end

function parameter_variables!(variables::Vector{Num}, q::QAdd, ctx::NumericContext, rules::SubstitutionRules)
    all(is_native, values(q.arguments)) && return variables
    if isempty(q.indices)
        for c in values(q.arguments)
            parameter_variables!(variables, c)
        end
    else
        sctx = sum_context(q, ctx, rules.scalars)
        foreach_unrolled(q, sctx.sites, split_scalar_subs(rules.scalars)) do _, c, _
            parameter_variables!(variables, c)
        end
    end
    return variables
end

function parameter_variables!(variables::Vector{Num}, q::QExpr, ctx::NumericContext, rules::SubstitutionRules)
    parameter_variables!(variables, q.coeff)
    if q.kind == QEXPR_ADD || q.kind == QEXPR_MUL
        for arg in q.args
            parameter_variables!(variables, arg, ctx, rules)
        end
    end
    return variables
end

numeric_time_parameters(op, ::NumericContext, ::SubstitutionRules, tp, ::Bool) = tp
numeric_time_parameters(
    x::Union{Number, SymbolicUtils.BasicSymbolic}, ctx::NumericContext, rules::SubstitutionRules, tp, default_time_dependence::Bool,
) = numeric_time_parameters(scalar_qadd(x), ctx, rules, tp, default_time_dependence)

function numeric_time_parameters(
        q::Union{QAdd, QExpr}, ctx::NumericContext, rules::SubstitutionRules, tp, default_time_dependence::Bool,
    )
    auto_time_parameters(ctx.backend) || return tp
    vars = parameter_variables!(Num[], q, ctx, rules)
    isempty(vars) && return tp
    result = isempty(tp) ? Dict{Num, Any}() : copy(tp)
    specified = isempty(result) ? Num[] : first(time_basis(result))
    for key in vars
        (haskey(result, key) || any(v -> isequal(v, key), specified)) && continue
        result[key] = let key = key
            default_time_dependence ? ((p, t) -> p[key](t)) : ((p, t) -> p[key])
        end
    end
    return result
end

numeric_sites(sites::AbstractDict) =
    sites === EMPTY_SITES ? EMPTY_SITES : Dict{Int, Vector{Int}}(sites)

function to_numeric_kw(
        be::NumericBackend, op, b; parameter = NO_PARAMETER, time_parameter = NO_TIME_PARAMETER,
        operators = NO_SUBS, adjoint_ops = true, op_type = EagerOperator(),
        default_time_dependence::Bool = true, sites::AbstractDict = EMPTY_SITES,
    )
    rules = expand_parameter(parameter)
    tp = normalize_time_parameter(time_parameter)
    ctx = NumericContext(be, b, numeric_operator_dict(be, b, operators, adjoint_ops), numeric_sites(sites))
    return convert_numeric(op, ctx, parameter, rules, tp, op_type, default_time_dependence)
end

convert_numeric(
    ops::AbstractVector, ctx::NumericContext, parameter, rules::SubstitutionRules, tp, op_type, default_time_dependence::Bool,
) = [convert_numeric(op, ctx, parameter, rules, tp, op_type, default_time_dependence) for op in ops]
function convert_numeric(
        op, ctx::NumericContext, parameter, rules::SubstitutionRules, tp, op_type, default_time_dependence::Bool,
    )
    op_ = apply_parameter(op, parameter, rules)
    tp_ = numeric_time_parameters(op_, ctx, rules, tp, default_time_dependence)
    return to_numeric_translated(op_, ctx, rules, tp_, op_type)
end

"""
    apply_parameter(op, parameter, rules)

`op` with the expanded `rules` of `parameter` applied. A single operator without parameters
keeps its type, so its conversion stays inferable.
"""
apply_parameter(op::Op, ::Tuple{}, ::SubstitutionRules) = op
apply_parameter(op, parameter, rules::SubstitutionRules) = apply_parameter(op, rules)

apply_parameter(op::Op, r::SubstitutionRules) = isempty(r.ops) ? op : substitute_with(to_qadd(op), r)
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

function to_numeric_translated(op::Op, ctx::NumericContext, parameter, time_parameter, op_type)
    isempty(time_parameter) && return static_operator(op, ctx, op_type)
    return to_numeric_translated(to_qadd(op), ctx, parameter, time_parameter, op_type)
end

function to_numeric_translated(op::QAdd, ctx::NumericContext, parameter, time_parameter, op_type)
    !isempty(op.indices) && return indexed_result(op, ctx, parameter.scalars, time_parameter, op_type)
    isempty(time_parameter) && return static_operator(op, ctx, op_type)
    check_td_op_type(op_type)
    return to_numeric_td(op, ctx, time_parameter)
end

scalar_qadd(x) = single_qadd(to_cnum(as_cnum(x)), no_ops(BuiltinAlgebras))

function to_numeric_translated(
        arg::Union{Number, SymbolicUtils.BasicSymbolic}, ctx::NumericContext, parameter, time_parameter, op_type,
    )
    c = as_cnum(arg)
    if isempty(time_parameter)
        coeff_is_const(c) || symbolic_scalar_error(arg)
        val = to_complex(c)
        if op_type === identity
            return numeric_lazy(ctx.backend, ctx.basis, LazyTerm[(val, NumericFactor[])])
        end
        return eager_operator(sparse_identity(total_dim(ctx.backend, ctx.basis), val), ctx, op_type)
    end
    check_td_op_type(op_type)
    return to_numeric_td(scalar_qadd(c), ctx, time_parameter)
end

@noinline symbolic_scalar_error(arg) = throw(
    ArgumentError(
        "cannot translate symbolic scalar `$arg` without a value: supply it via " *
            "`parameter` or `time_parameter`.",
    ),
)

@noinline td_op_type_error() = throw(
    ArgumentError(
        "op_type is not supported when time_parameter is non-empty; native " *
            "time-dependent operators cannot be materialized once at conversion time",
    ),
)

function check_td_op_type(op_type)
    (op_type isa EagerOperator || op_type === identity) && return op_type
    return td_op_type_error()
end
