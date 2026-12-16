@noinline qexpr_numeric_error() = throw(
    ArgumentError(
        "this operation does not support formal operator functions; " *
            "call `taylor(expr, 0:n)` first and convert the resulting `QAdd`",
    ),
)

to_numeric_lazy(::QExpr, ::NumericContext) = qexpr_numeric_error()

function to_numeric_translated(
        q::QExpr, ctx::NumericContext, parameter, time_parameter, op_type,
    )
    q_sub = substitute_with(q, parameter)
    if !isempty(time_parameter)
        check_td_op_type(op_type)
        terms = formal_td_terms(q_sub, ctx, parameter)
        return formal_td_operator(terms, ctx, time_parameter)
    end
    vars = get_variables(q_sub)
    (has_numeric_sum(q_sub) || isempty(vars)) || throw(
        ArgumentError(
            "numeric conversion requires static QExpr with no free parameters; " *
                "supply values for $(join(vars, ", ")) via `parameter`.",
        )
    )
    return formal_static_operator(q_sub, ctx, op_type, parameter)
end

function formal_td_operator(terms::Vector{Tuple{CNum, SparseMat}}, ctx::NumericContext, time_parameter)
    basevars, valuefuncs, p_aware = time_basis(time_parameter)
    coeffs = TDCoeff[td_coeff(to_num(c), basevars, valuefuncs, p_aware) for (c, _) in terms]
    ops = [numeric_wrap(ctx.backend, ctx.basis, mat) for (_, mat) in terms]
    return wrap_time_dependent(ctx.backend, ctx.basis, coeffs, ops)
end

function formal_td_terms(q::QAdd{A}, ctx::NumericContext, rules::SubstitutionRules) where {A}
    if isempty(q.indices)
        terms = coeff_terms(q)
    else
        ctx = sum_context(q, ctx, rules.scalars)
        validate_sites(ctx.backend, ctx.basis, ctx.sites)
        terms = unrolled_terms(q, ctx.sites, split_scalar_subs(rules.scalars))
    end
    dims = subbasis_dims(ctx.backend, ctx.basis)
    cache = Dict{Tuple{Op{A}, Int}, SparseMat}()
    result = Tuple{CNum, SparseMat}[]
    sizehint!(result, length(terms))
    for (c, ops) in terms
        push!(result, (c, term_sparse_matrix(contract_local_factors(ops, ctx, cache), ctx.backend, dims)))
    end
    isempty(result) && push!(result, (CNUM_ZERO, sparse_identity(prod_range(dims, 1, length(dims)))))
    return result
end

function formal_td_terms(q::QExpr, ctx::NumericContext, rules::SubstitutionRules)
    result = Tuple{CNum, SparseMat}[]
    if q.kind == QEXPR_ADD
        for arg in q.args
            append!(result, formal_td_terms(arg, ctx, rules))
        end
        isempty(result) && push!(result, (CNUM_ZERO, sparse_identity(total_dim(ctx.backend, ctx.basis))))
    elseif q.kind == QEXPR_MUL
        if isempty(q.args)
            push!(result, (q.coeff, sparse_identity(total_dim(ctx.backend, ctx.basis))))
        else
            first_terms = formal_td_terms(first(q.args), ctx, rules)
            result = Tuple{CNum, SparseMat}[(q.coeff * c, mat) for (c, mat) in first_terms]
            for arg in Iterators.drop(q.args, 1)
                children = formal_td_terms(arg, ctx, rules)
                result = Tuple{CNum, SparseMat}[(c * d, left * right) for (c, left) in result for (d, right) in children]
            end
        end
    else
        # Only coefficients outside matrix functions may vary during a solve.
        arg_mat = formal_numeric_argument(only(q.args), ctx, rules)
        push!(result, (q.coeff, formal_function(q.kind, arg_mat)))
    end
    return result
end

has_numeric_sum(q::QAdd) = !isempty(q.indices)
has_numeric_sum(q::QExpr) = any(has_numeric_sum, q.args)

function formal_numeric_argument(q::QAdd, ctx::NumericContext, rules::SubstitutionRules)
    isempty(q.indices) && return assemble_op_terms_sparse(op_terms(apply_parameter(q, rules)), ctx)
    sctx = sum_context(q, ctx, rules.scalars)
    validate_sites(sctx.backend, sctx.basis, sctx.sites)
    return streamed_sum_sparse_validated(q, sctx, split_scalar_subs(rules.scalars))
end
formal_numeric_argument(q::QExpr, ctx::NumericContext, rules::SubstitutionRules) =
    formal_static_sparse(q, ctx, rules)

function formal_static_sparse(q::QExpr, ctx::NumericContext, rules::SubstitutionRules)
    if q.kind == QEXPR_ADD || q.kind == QEXPR_MUL
        if isempty(q.args)
            n = total_dim(ctx.backend, ctx.basis)
            result = q.kind == QEXPR_ADD ? spzeros(ComplexF64, n, n) : sparse_identity(n)
        else
            result = formal_numeric_argument(first(q.args), ctx, rules)
            for arg in Iterators.drop(q.args, 1)
                child = formal_numeric_argument(arg, ctx, rules)
                result = q.kind == QEXPR_ADD ? result + child : result * child
            end
        end
    else
        result = formal_function(q.kind, formal_numeric_argument(only(q.args), ctx, rules))
    end
    c = to_complex(q.coeff)
    return isone(c) ? result : c * result
end

function formal_static_operator(q::QExpr, ctx::NumericContext, op_type, rules::SubstitutionRules)
    wrapped = numeric_wrap(ctx.backend, ctx.basis, formal_static_sparse(q, ctx, rules))
    return apply_op_type(ctx.backend, wrapped, op_type)
end

function formal_function(kind::QExprKind, argument::SparseMat)
    dense_arg = Matrix{ComplexF64}(argument)
    kind == QEXPR_SIN && return sparse(sin(dense_arg))
    kind == QEXPR_COS && return sparse(cos(dense_arg))
    return sparse(numeric_expim(dense_arg))
end
