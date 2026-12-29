"""
    QAddBuilder(A = BuiltinAlgebras)

An accumulator that builds a polynomial operator expression from many terms in linear time.

Add operators, expressions and scalars with [`accumulate!`](@ref), or a scaled expression
`c * x` with `accumulate!(b, x, c)` for a [`Coeff`](@ref) `c`, and finish with
[`build`](@ref). Summation indices of the added expressions are kept. `sum` over an array of
expressions uses it already.

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: QAddBuilder, accumulate!, build

julia> a = Destroy(FockSpace(:c), :a);

julia> b = QAddBuilder();

julia> for n in 1:3
           accumulate!(b, n * a' * a)
       end

julia> accumulate!(b, a); accumulate!(b, 1);

julia> build(b)
1 + a + 6 * a' * a
```

See also [`SuperBuilder`](@ref), [`LindbladianBuilder`](@ref).
"""
struct QAddBuilder{A}
    args::QTermDict{A}
    indices::Vector{Index}
end
QAddBuilder(::Type{A} = BuiltinAlgebras) where {A} = QAddBuilder(QTermDict{A}(), Index[])

function merge_indices!(dest::Vector{Index}, src::Vector{Index})
    for x in src
        x ∉ dest && push!(dest, x)
    end
    return dest
end

"""
    accumulate!(b, x)
    accumulate!(b::QAddBuilder, x::QAdd, c::Coeff)
    accumulate!(b::SuperBuilder, c, A, B)

Add `x` to the builder `b` in place.

A sum of many terms then costs linear time instead of the quadratic cost of a chain of `+`.
A [`QAddBuilder`](@ref) also takes a scaled expression `c * x`, and a
[`SuperBuilder`](@ref) a single sandwich `c * A ρ B`. Finish with [`build`](@ref).

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: SuperBuilder, spre, accumulate!, build

julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> b = SuperBuilder();

julia> accumulate!(b, spre(a)); accumulate!(b, spre(a));

julia> build(b)
2 * a ⋅ (·)
```

See also [`QAddBuilder`](@ref), [`SuperBuilder`](@ref), [`LindbladianBuilder`](@ref).
"""
function accumulate! end

"""
    build(b)

The expression accumulated in the builder `b`, in canonical form.

The result may share storage with `b`, so `b` is not used after `build`. See
[`accumulate!`](@ref) for an example.

See also [`QAddBuilder`](@ref), [`SuperBuilder`](@ref), [`LindbladianBuilder`](@ref).
"""
function build end

@noinline builder_algebras_error(::Type{A}, ::Type{B}) where {A, B} = throw(
    ArgumentError("a builder for the algebras $A cannot hold an expression of the algebras $B"),
)

builder_operand(::Type{A}, x::Union{Op{A}, QAdd{A}}) where {A} = x
function builder_operand(::Type{A}, x::Union{Op, QAdd}) where {A}
    algebras(x) <: A || builder_algebras_error(A, algebras(x))
    return with_algebras(A, x)
end

accumulate!(b::QAddBuilder{A}, x::QAdd, scale::CNum = CNUM_ONE) where {A} =
    accumulate!(b, builder_operand(A, x), scale)
function accumulate!(b::QAddBuilder{A}, x::QAdd{A}, scale::CNum = CNUM_ONE) where {A}
    iszero(scale) && return b
    for (term, c) in x.arguments
        addto_key!(b.args, copy_key(term), scale === CNUM_ONE ? c : c * scale)
    end
    isempty(x.indices) || merge_indices!(b.indices, x.indices)
    return b
end
accumulate!(b::QAddBuilder{A}, x::Op) where {A} =
    (addto!(b.args, Op{A}[builder_operand(A, x)], CNUM_ONE); b)
function accumulate!(b::QAddBuilder{A}, x::Coefficient) where {A}
    x isa Number && iszero(x) && return b
    addto!(b.args, no_ops(A), to_cnum(x))
    return b
end

function build(b::QAddBuilder{A}) where {A}
    isempty(b.args) && return zero_qadd(A)
    return QAdd(b.args, drop_unused_indices(b.args, b.indices))
end

function MA.operate(
        ::typeof(sum), a::AbstractArray{<:QAdd}; init = zero(QAdd),
    )
    isempty(a) && return init
    if init isa QAdd || init isa QSym || init isa Coefficient
        A = init isa Coefficient ? sum_algebras(a) : Union{algebras(init), sum_algebras(a)}
        return build_sum(a, accumulate!(QAddBuilder(A), init))
    end
    return mapreduce(identity, MA.add!!, a; init)
end
MA.promote_operation(::typeof(sum), ::Type{<:AbstractArray{QAdd{A}}}) where {A} = QAdd{A}
MA.promote_operation(::typeof(sum), ::Type{<:AbstractArray{<:QAdd}}) = QAdd

sum_algebras(::AbstractArray{QAdd{A}}) where {A} = A
sum_algebras(a::AbstractArray) = algebra_union(operand_algebras, a)

function widen_builder(::Type{B}, b::QAddBuilder{A}) where {B, A}
    check_algebras(B)
    out = QAddBuilder(B)
    sizehint!(out.args, length(b.args))
    for (term, c) in b.args
        out.args[QTerm(retag(B, term.ops), term.ne, term.hash)] = c
    end
    append!(out.indices, b.indices)
    return out
end

Base.sum(a::AbstractArray{QAdd{A}}) where {A} =
    isempty(a) ? zero_qadd(A) : build_sum(a, QAddBuilder(A))
Base.sum(a::AbstractArray{<:QAdd}) =
    isempty(a) ? zero(QAdd) : build_sum(a, QAddBuilder(sum_algebras(a)))

function Base.sum(f::F, a::AbstractArray{<:QAdd}) where {F}
    state = iterate(a)
    state === nothing && return zero(QAdd)
    x1, next = state
    y1 = f(x1)
    b = QAddBuilder(operand_algebras(y1))
    accumulate!(b, y1)
    return build_mapped_sum(f, a, next, b)
end

function build_mapped_sum(f::F, a::AbstractArray{<:QAdd}, state, b::QAddBuilder{A}) where {F, A}
    while (it = iterate(a, state)) !== nothing
        x, state = it
        y = f(x)
        Ay = operand_algebras(y)
        if !(Ay <: A)
            wb = widen_builder(Union{A, Ay}, b)
            accumulate!(wb, y)
            return build_mapped_sum(f, a, state, wb)
        end
        accumulate!(b, y)
    end
    return build(b)
end

function build_sum(a::AbstractArray{<:QAdd}, b::QAddBuilder)
    for x in a
        accumulate!(b, x)
    end
    return build(b)
end
Base.reduce(::typeof(+), a::Vector{<:QAdd}) = sum(a)
