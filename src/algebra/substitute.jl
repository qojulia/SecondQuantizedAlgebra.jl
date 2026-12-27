"""
    substitute(expr::QField, rules::AbstractDict; replace_adjoint=true)

Replace parameters and operators in `expr` according to `rules`.

Keys may be parameters or operators, mixed freely. Operator rules act on the
original expression all at once, so a rule whose replacement contains its own
key, such as the shift `a => a + α`, is applied exactly once. A rule for `a` also
covers `a'`, unless `a'` has a rule of its own or `replace_adjoint = false`.

# Examples

```jldoctest
julia> a = Destroy(FockSpace(:cavity), :a);

julia> @variables Δ α::Number;

julia> substitute(Δ * a' * a, Dict(Δ => 2))
2 * a' * a

julia> substitute(a' * a, Dict(a => a + α))
conj(α)*α + conj(α) * a + α * a' + a' * a
```

See also [`change_index`](@ref), [`Displace`](@ref).
"""
function SymbolicUtils.substitute(op::QSym, rules::AbstractDict; replace_adjoint::Bool = true)
    return substitute_with(to_qadd(op), SubstitutionRules(rules, replace_adjoint))
end

function SymbolicUtils.substitute(q::QAdd, rules::AbstractDict; replace_adjoint::Bool = true)
    return substitute_with(q, SubstitutionRules(rules, replace_adjoint))
end

const OpRules{A} = Dict{Op{A}, QAdd{A}}

"""
    SubstitutionRules

The rules of one substitution: operator rules, scalar rules, and the scalar rules whose
replacement is not provably real, which must not reach the argument of a phase.
"""
struct SubstitutionRules{A}
    ops::OpRules{A}
    scalars::ScalarRules
    phases::PhaseRules
end
SubstitutionRules(
    ops::OpRules{A} = OpRules{BuiltinAlgebras}(), scalars::ScalarRules = ScalarRules(),
) where {A} = SubstitutionRules(ops, scalars, nonreal_phase_substitutions(scalars))

algebras(::SubstitutionRules{A}) where {A} = A

function SubstitutionRules(rules::AbstractDict, replace_adjoint::Bool)
    A = algebra_union(pair_algebras, rules)
    return substitution_rules(A, rules, replace_adjoint)
end

function substitution_rules(::Type{A}, rules::AbstractDict, replace_adjoint::Bool) where {A}
    op_rules = OpRules{A}()
    scalar_rules = ScalarRules()
    for (k, v) in rules
        add_substitution_rule!(op_rules, scalar_rules, k, v)
    end
    replace_adjoint && add_adjoint_rules!(op_rules)
    return SubstitutionRules(op_rules, scalar_rules)
end

with_algebras(::Type{A}, r::SubstitutionRules{A}) where {A} = r
function with_algebras(::Type{A}, r::SubstitutionRules) where {A}
    check_algebras(A)
    ops = OpRules{A}()
    for (k, v) in r.ops
        ops[retag(A, k)] = with_algebras(A, v)
    end
    return SubstitutionRules(ops, r.scalars, r.phases)
end

Base.isempty(r::SubstitutionRules) = isempty(r.ops) && isempty(r.scalars)

substitute_cnum(c::CNum, r::SubstitutionRules) = substitute_cnum(c, r.scalars, r.phases)

substitute_with(q::QAdd, r::SubstitutionRules) = with_joint(substitute_with, q, r)

function substitute_with(q::QAdd{A}, r::SubstitutionRules{A}) where {A}
    (iszero(q) || isempty(r)) && return q
    out = QTermDict{A}()
    indices = copy(q.indices)
    for (t, c) in q
        temp = QTermDict{A}()
        replacement_indices = substitute_term!(temp, t.ops, c, t.ne, r)
        settle_scope!(out, temp, bound_indices(t, c, q.indices))
        indices = merge_unique(indices, replacement_indices)
    end
    return QAdd(out, drop_unused_indices(out, indices))
end

function add_substitution_rule!(op_rules::OpRules{A}, scalar_rules::ScalarRules, k::Op, v) where {A}
    op_rules[retag(A, k)] = with_algebras(A, replacement_qadd(k, v))
    return op_rules
end
function add_substitution_rule!(op_rules::OpRules, scalar_rules::ScalarRules, k, v)
    add_scalar_rule!(scalar_rules, k, v)
    return op_rules
end

function add_adjoint_rules!(op_rules::OpRules)
    for (k, v) in collect(op_rules)
        k_adj = Base.adjoint(k)
        haskey(op_rules, k_adj) || (op_rules[k_adj] = qadjoint(v))
    end
    return op_rules
end

function substitute_term!(
        out::QTermDict{A}, ops::Vector{Op{A}}, c::CNum, ne::Vector{NonEqualPair},
        r::SubstitutionRules{A},
    ) where {A}
    if !any(op -> haskey(r.ops, op), ops)
        new_c = substitute_cnum(c, r)
        iszero(new_c) || stream!(out, copy(ops), new_c, ne)
        return EMPTY_INDICES
    end
    indices = EMPTY_INDICES
    for op in ops
        haskey(r.ops, op) && (indices = merge_unique(indices, r.ops[op].indices))
    end
    substitute_ops(Op{A}[], c, ne, ops, 1, r.ops) do new_ops, new_c, new_ne
        new_c = substitute_cnum(new_c, r)
        iszero(new_c) || canonicalize!(out, new_ops, new_c, new_ne)
    end
    return indices
end

function substitute_ops(
        sink::F, prefix::Vector{Op{A}}, c::CNum, ne::Vector{NonEqualPair},
        ops::Vector{Op{A}}, k::Int, op_rules::OpRules{A},
    ) where {F, A}
    k > length(ops) && (sink(prefix, c, ne); return)
    if !haskey(op_rules, ops[k])
        push!(prefix, ops[k])
        substitute_ops(sink, prefix, c, ne, ops, k + 1, op_rules)
        return
    end
    for (rt, rc) in op_rules[ops[k]]
        branch = append!(copy(prefix), rt.ops)
        substitute_ops(sink, branch, c * rc, merge_ne(ne, rt.ne), ops, k + 1, op_rules)
    end
    return
end

replacement_qadd(::Op, v::QAdd) = v
replacement_qadd(::Op, v::Op) = to_qadd(v)
replacement_qadd(::Op{A}, v::Union{Number, SymbolicUtils.BasicSymbolic, Coeff}) where {A} =
    single_qadd(to_cnum(v), no_ops(A))
replacement_qadd(op::Op, v) =
    throw(ArgumentError("operator replacement for `$op` has unsupported value `$v`"))
