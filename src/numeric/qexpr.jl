@noinline qexpr_numeric_error() = throw(
    ArgumentError(
        "this operation does not support formal operator functions; " *
            "call `taylor(expr, 0:n)` first and convert the resulting `QAdd`",
    ),
)

apply_parameter(q::QExpr, r::SubstitutionRules) = substitute_with(q, r)

to_numeric_lazy(::QExpr, ::NumericContext) = qexpr_numeric_error()

function to_numeric_translated(
        q::QExpr, ctx::NumericContext, parameter, time_parameter, op_type,
    )
    if !isempty(time_parameter)
        check_td_op_type(op_type)
        return to_numeric_td(formal_td_terms(q, ctx, parameter), ctx, time_parameter)
    end
    vars = get_variables(q)
    (has_numeric_sum(q) || isempty(vars)) || throw(
        ArgumentError(
            "numeric conversion requires static QExpr with no free parameters; " *
                "supply values for $(join(vars, ", ")) via `parameter`.",
        )
    )
    return eager_operator(formal_static_sparse(q, ctx, parameter), ctx, op_type)
end

function formal_td_terms(q::QAdd, ctx::NumericContext, rules::SubstitutionRules)
    isempty(q.indices) && return sparse_coeff_terms(coeff_terms(q), ctx)
    sctx = checked_sum_context(q, ctx, rules.scalars)
    return sparse_coeff_terms(unrolled_terms(q, sctx.sites, split_scalar_subs(rules.scalars)), sctx)
end

function formal_td_terms(q::QExpr, ctx::NumericContext, rules::SubstitutionRules)
    result = SparseCoeffTerm[]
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
            result = SparseCoeffTerm[(q.coeff * c, mat) for (c, mat) in first_terms]
            for arg in Iterators.drop(q.args, 1)
                children = formal_td_terms(arg, ctx, rules)
                result = SparseCoeffTerm[(c * d, left * right) for (c, left) in result for (d, right) in children]
            end
        end
    else
        arg_mat = formal_numeric_argument(only(q.args), ctx, rules)
        push!(result, (q.coeff, formal_function(q.kind, arg_mat)))
    end
    return result
end

has_numeric_sum(q::QAdd) = !isempty(q.indices)
has_numeric_sum(q::QExpr) = any(has_numeric_sum, q.args)

function formal_numeric_argument(q::QAdd, ctx::NumericContext, rules::SubstitutionRules)
    isempty(q.indices) && return assemble_op_terms_sparse(op_terms(q), ctx)
    sctx = checked_sum_context(q, ctx, rules.scalars)
    return streamed_sum_sparse(q, sctx, split_scalar_subs(rules.scalars))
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

function formal_function(kind::QExprKind, argument::SparseMat)
    dense_arg = Matrix{ComplexF64}(argument)
    kind == QEXPR_SIN && return sparse(sin(dense_arg))
    kind == QEXPR_COS && return sparse(cos(dense_arg))
    return sparse(numeric_expim(dense_arg))
end

"""
    numeric_expim(matrix) -> Matrix{ComplexF64}

`exp(im * matrix)`. A matrix that is Hermitian up to round-off (backward-error scale `n * eps`)
is replaced by the nearest Hermitian one, so the dropped anti-Hermitian part never exceeds
round-off.
"""
function numeric_expim(matrix::Matrix{ComplexF64})
    isapprox(matrix, matrix'; rtol = size(matrix, 1) * eps()) || return exp(im * matrix)
    return cis(LinearAlgebra.Hermitian((matrix + matrix') / 2))
end
