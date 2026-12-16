Base.:*(a::Op{A}, b::Coefficient) where {A} = single_qadd(to_cnum(b), Op{A}[a])
Base.:*(b::Coefficient, a::QSym) = a * b

function Base.:*(a::QAdd{A}, b::Coefficient) where {A}
    b isa Number && isone(b) && return a
    cb = to_cnum(b)
    d = QTermDict{A}()
    for (term, c) in a.arguments
        new_c = c * cb
        iszero(new_c) && continue
        d[copy_key(term)] = new_c
    end
    return QAdd(d, drop_unused_indices(d, a.indices))
end
Base.:*(a::Coefficient, b::QAdd) = b * a

function Base.:+(a::Op{A}, b::Op{A}) where {A}
    d = QTermDict{A}()
    addto!(d, Op{A}[a], CNUM_ONE)
    addto!(d, Op{A}[b], CNUM_ONE)
    return QAdd(d, EMPTY_INDICES)
end

function Base.:+(a::QAdd{A}, b::Op{A}) where {A}
    d = copy_args(a.arguments)
    addto!(d, Op{A}[b], CNUM_ONE)
    return QAdd(d, drop_unused_indices(d, a.indices))
end
Base.:+(a::Op{A}, b::QAdd{A}) where {A} = b + a

function Base.:+(a::QAdd{A}, b::QAdd{A}) where {A}
    d = copy_args(a.arguments)
    merge_into!(d, b)
    return QAdd(d, drop_unused_indices(d, merge_unique(a.indices, b.indices)))
end

function Base.:+(a::Op{A}, b::Coefficient) where {A}
    d = QTermDict{A}()
    addto!(d, Op{A}[a], CNUM_ONE)
    addto!(d, no_ops(A), to_cnum(b))
    return QAdd(d, EMPTY_INDICES)
end
Base.:+(a::Coefficient, b::QSym) = b + a

function Base.:+(a::QAdd{A}, b::Coefficient) where {A}
    b isa Number && iszero(b) && return a
    d = copy_args(a.arguments)
    addto!(d, no_ops(A), to_cnum(b))
    return QAdd(d, copy(a.indices))
end
Base.:+(a::Coefficient, b::QAdd) = b + a

const ZERO_QADD = empty_qadd(BuiltinAlgebras)
zero_qadd() = ZERO_QADD
zero_qadd(::Type{BuiltinAlgebras}) = ZERO_QADD
zero_qadd(::Type{A}) where {A} = empty_qadd(A)
Base.zero(::Type{QAdd}) = zero_qadd()
Base.zero(::Type{QAdd{A}}) where {A} = zero_qadd(A)
Base.zero(q::QAdd) = zero_qadd(algebras(q))

Base.:+(a::QSym) = to_qadd(a)
Base.:+(a::QAdd) = a

Base.:-(a::Op{A}) where {A} = single_qadd(CNUM_NEG1, Op{A}[a])

function Base.:-(a::QAdd{A}) where {A}
    d = QTermDict{A}()
    for (term, c) in a.arguments
        d[copy_key(term)] = -c
    end
    return QAdd(d, copy(a.indices))
end

Base.:-(a::QField, b::QField) = a + (-b)
Base.:-(a::QField, b::Coefficient) = a + (-b)
Base.:-(a::Coefficient, b::QField) = a + (-b)

Base.:/(a::Union{QSym, QAdd}, b::Number) =
    b isa Integer && !(b isa Bool) && !iszero(b) ? a * (1 // b) : a * inv(b)
Base.:/(a::Union{QSym, QAdd}, b::Coefficient) = a * inv(b)

Base.://(a::Union{QSym, QAdd}, b::Integer) = a * (1 // b)
Base.://(a::Union{QSym, QAdd}, b::Coefficient) = a / b

function Base.:^(a::Op{A}, n::Integer) where {A}
    n >= 0 || throw(ArgumentError("Negative powers not supported"))
    n == 0 && return single_qadd(CNUM_ONE, no_ops(A))
    out = QTermDict{A}()
    ops = Op{A}[a for _ in 1:n]
    canonicalize!(out, ops, CNUM_ONE, EMPTY_NE)
    return QAdd(out, EMPTY_INDICES)
end

function Base.:^(a::QAdd{A}, n::Integer) where {A}
    n >= 0 || throw(ArgumentError("Negative powers not supported"))
    n == 0 && return single_qadd(CNUM_ONE, no_ops(A))
    result = a
    for _ in 2:n
        result = result * a
    end
    return result
end

function merge_into!(d::QTermDict{A}, r::QAdd{A}) where {A}
    for (term, c) in r.arguments
        addto_key!(d, copy_key(term), c)
    end
    return r.indices
end

with_algebras(::Type{A}, x::Op{A}) where {A} = x
function with_algebras(::Type{A}, x::Op) where {A}
    check_algebras(A)
    return retag(A, x)
end
with_algebras(::Type{A}, x::QAdd{A}) where {A} = x
function with_algebras(::Type{A}, x::QAdd) where {A}
    check_algebras(A)
    d = QTermDict{A}()
    sizehint!(d, length(x.arguments))
    for (t, c) in x.arguments
        d[QTerm(retag(A, t.ops), copy_ne(t.ne), t.hash)] = c
    end
    return QAdd(d, copy(x.indices))
end

joint_algebras(a, b) = Union{algebras(a), algebras(b)}

function with_joint(f::F, a, b) where {F}
    X = joint_algebras(a, b)
    check_algebras(X)
    return f(with_algebras(X, a), with_algebras(X, b))
end

@inline merge_algebras(x::Type, y::Type) = (x === y || y <: x) ? x : Union{x, y}

operand_algebras(x::QField) = algebras(x)
operand_algebras(::Any) = BuiltinAlgebras
pair_algebras((k, v)::Pair) = merge_algebras(operand_algebras(k), operand_algebras(v))

algebra_union(f::F, xs) where {F} = mapreduce(f, merge_algebras, xs; init = BuiltinAlgebras)
function algebra_union(::typeof(pair_algebras), d::AbstractDict{K, V}) where {K, V}
    isempty(d) && return BuiltinAlgebras
    isconcretetype(K) && isconcretetype(V) && return pair_algebras(first(d))
    return mapreduce(pair_algebras, merge_algebras, d; init = BuiltinAlgebras)
end

Base.:+(a::Union{Op, QAdd}, b::Union{Op, QAdd}) = with_joint(+, a, b)
Base.:*(a::Union{Op, QAdd}, b::Union{Op, QAdd}) = with_joint(*, a, b)
