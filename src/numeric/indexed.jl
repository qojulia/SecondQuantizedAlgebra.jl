function validate_sites(be::NumericBackend, basis, sites)
    nsubsystems = subbasis_count(be, basis)
    seen = Set{Int}()
    for (space, slots) in sites
        for slot in slots
            1 <= slot <= nsubsystems || throw(
                ArgumentError(
                    "sites[$space] contains slot $slot, but the numeric basis has " *
                        "$nsubsystems subsystem$(nsubsystems == 1 ? "" : "s")",
                ),
            )
            slot in seen && throw(
                ArgumentError(
                    "numeric subsystem slot $slot occurs more than once in the sites layout",
                ),
            )
            push!(seen, slot)
        end
    end
    return sites
end

function for_each_assignment(f::F, dep::Vector{Index}, ne::Vector{NonEqualPair}, sites::Dict{Int, Vector{Int}}) where {F}
    if isempty(dep)
        f(Dict{Index, Index}(), Dict{Index, Index}())
        return nothing
    end
    lens = Int[length(get(sites, Int(idx.space_index), Int[])) for idx in dep]
    any(iszero, lens) && missing_sites_error()
    sub_op = Dict{Index, Index}()
    sub_coef = Dict{Index, Index}()
    for combo in 1:prod(lens)
        empty!(sub_op)
        empty!(sub_coef)
        rem = combo - 1
        for k in eachindex(dep)
            kpos = (rem % lens[k]) + 1
            rem ÷= lens[k]
            idx = dep[k]
            sub_op[idx] = Index(idx.name_id, idx.range_id, idx.space_index, Int32(kpos))
            sub_coef[idx] = Index(Int32(0), idx.range_id, idx.space_index, Int32(kpos))
        end
        violates_ne(ne, sub_op) && continue
        f(sub_op, sub_coef)
    end
    return nothing
end

@noinline missing_sites_error() = throw(
    ArgumentError("no sites supplied for the space of a bound summation index"),
)

function foreach_unrolled(f::F, X::Union{QAdd, SuperOperator}, sites::Dict{Int, Vector{Int}}, s::SplitScalarRules) where {F}
    for (t, c) in X.arguments
        for_each_assignment(bound_indices(t, c, X.indices), t.ne, sites) do sub_op, sub_coef
            f(t, apply_scalar_subs(change_index(c, sub_coef), s), sub_op)
        end
    end
    return nothing
end

relabel(ops::Vector{Op{A}}, sub::Dict{Index, Index}) where {A} = Op{A}[change_index(o, sub) for o in ops]

function unrolled_terms(q::QAdd{A}, sites::Dict{Int, Vector{Int}}, s::SplitScalarRules) where {A}
    terms = CoeffTerm{A}[]
    foreach_unrolled(q, sites, s) do t, c, sub_op
        push!(terms, (c, relabel(t.ops, sub_op)))
    end
    return terms
end

function violates_ne(ne::Vector{NonEqualPair}, sub::Dict{Index, Index})
    for (a, b) in ne
        ra = get(sub, a, a)
        rb = get(sub, b, b)
        va = index_slot(ra)
        vb = index_slot(rb)
        iszero(va) && continue
        iszero(vb) && continue
        ra.space_index == rb.space_index || continue
        va == vb && return true
    end
    return false
end

@noinline unresolved_slot_error(op::QSym, si::Int, nslots::Int) = throw(
    ArgumentError(
        "cannot resolve slot for operator $(op): index is not a concrete integer site, " *
            "and sites[$si] has $nslots candidates",
    ),
)

@noinline site_range_error(op::QSym, si::Int, v::Int, nslots::Int) = throw(
    ArgumentError("operator $op is on site $v, but sites[$si] has $nslots"),
)

function resolve_slot(op::QSym, sites::AbstractDict{Int, Vector{Int}})
    si = Int(op.space_index)
    isempty(sites) && return si
    haskey(sites, si) || return si
    slots = sites[si]
    isempty(slots) && return si
    if has_index(op.index)
        v = index_slot(op.index)
        1 <= v <= length(slots) && return slots[v]
        iszero(v) || site_range_error(op, si, v, length(slots))
    end
    length(slots) == 1 && return slots[1]
    return unresolved_slot_error(op, si, length(slots))
end

function static_index_range(index::Index, rules::SubstitutionRules)
    try
        return to_complex(apply_parameter(index_range(index), rules))
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
end

@noinline infer_sites_error() = throw(
    ArgumentError("cannot infer summed sites; supply an explicit sites mapping"),
)

function sum_context(q::QAdd, ctx::NumericContext, parameter::Union{AbstractDict, ScalarSubstitutionRules} = NO_SCALAR_SUBS)
    isempty(q.indices) && return ctx
    !isempty(ctx.sites) && return ctx
    n = subbasis_count(ctx.backend, ctx.basis)
    rules = expand_parameter(parameter)
    all(i -> i.space_index == 1 && static_index_range(i, rules) == n, q.indices) &&
        all(t -> all(op -> op.space_index == 1, t.ops), keys(q.arguments)) || infer_sites_error()
    return NumericContext(ctx.backend, ctx.basis, ctx.op_subs, Dict(1 => collect(1:n)))
end

function checked_sum_context(q::QAdd, ctx::NumericContext, parameter::Union{AbstractDict, ScalarSubstitutionRules} = NO_SCALAR_SUBS)
    ctx = sum_context(q, ctx, parameter)
    validate_sites(ctx.backend, ctx.basis, ctx.sites)
    return ctx
end

function add_triplets(acc::SparseMat, rows::Vector{Int}, cols::Vector{Int}, vals::Vector{ComplexF64})
    batch = sparse(rows, cols, vals, size(acc)...)
    return nnz(acc) == 0 ? batch : acc + batch
end

"""
    streamed_sum_sparse(q, ctx, rules) -> SparseMat

Sparse matrix of an indexed sum, written out term by term. Triplets are flushed into the
accumulator in bounded batches, which caps memory without a sparse addition per term.
"""
function streamed_sum_sparse(q::QAdd, ctx::NumericContext, rules::SplitScalarRules)
    dims = subbasis_dims(ctx.backend, ctx.basis)
    N = prod(dims)
    flush_limit = max(4 * N, 65536)
    acc = Ref{SparseMat}(spzeros(ComplexF64, N, N))
    rows, cols, vals = Int[], Int[], ComplexF64[]
    foreach_unrolled(q, ctx.sites, rules) do term, coefficient, substitution
        c = to_complex(coefficient)
        iszero(c) && return nothing
        m = op_product_matrix(relabel(term.ops, substitution), ctx, dims, NoLeafCache())
        append_scaled!(rows, cols, vals, c, m)
        if length(vals) >= flush_limit
            acc[] = add_triplets(acc[], rows, cols, vals)
            empty!(rows)
            empty!(cols)
            empty!(vals)
        end
        return nothing
    end
    return isempty(vals) ? acc[] : add_triplets(acc[], rows, cols, vals)
end

function streamed_sum(q::QAdd{A}, ctx::NumericContext, op_type, rules::SplitScalarRules) where {A}
    if op_type === identity
        terms = OpTerm{A}[(to_complex(c), ops) for (c, ops) in unrolled_terms(q, ctx.sites, rules)]
        return static_operator(terms, ctx, op_type)
    end
    return eager_operator(streamed_sum_sparse(q, ctx, rules), ctx, op_type)
end

function indexed_result(q::QAdd, ctx::NumericContext, parameter::Union{AbstractDict, ScalarSubstitutionRules}, tp, op_type)
    ctx = checked_sum_context(q, ctx, parameter)
    rules = split_scalar_subs(parameter)
    isempty(tp) && return streamed_sum(q, ctx, op_type, rules)
    check_td_op_type(op_type)
    return to_numeric_td(unrolled_terms(q, ctx.sites, rules), ctx, tp)
end
