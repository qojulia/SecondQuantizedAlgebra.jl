"""
    QField

Supertype of every operator expression.

Operators ([`QSym`](@ref)), their polynomials ([`QAdd`](@ref)) and expressions with formal
functions ([`QExpr`](@ref)) are all `QField`s. They support `+`, `-`, `*`, `/` by numbers,
integer powers, `adjoint`, and comparison with `==` and `isequal`. A method written for
`QField` accepts any of them.

# Examples
```jldoctest
julia> a = Destroy(FockSpace(:cavity), :a);

julia> (a, a' * a, cos(a + a')) isa NTuple{3, SecondQuantizedAlgebra.QField}
true
```

See also [`QSym`](@ref), [`QAdd`](@ref), [`QExpr`](@ref).
"""
abstract type QField end

"""
    QSym <: QField

Supertype of single operators.

Every operator, whatever its kind, is an [`Op`](@ref), the only subtype; its kind is read
with [`optype`](@ref).

See also [`QField`](@ref), [`Op`](@ref).
"""
abstract type QSym <: QField end

Base.zero(::T) where {T <: QField} = zero(T)
Base.zero(::Type{<:QField}) = 0

"""
    SiteCmp

Result of `site_compare`, the site relation of two operators in the canonical sort.

`Less` and `Greater` order operators on distinct sites. `Equal` marks a provably shared
site, where the reduce and commute passes may act. `Undetermined` marks two free indices
that may or may not coincide, where no rule may act. Both of the latter leave the pair in
place; they are separate values so that a comparison cannot return one where the other
is meant.
"""
@enum SiteCmp::UInt8 Less Equal Undetermined Greater

const RawExpression = SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}
const RAW_ZERO = SymbolicUtils.Const{SymbolicUtils.SymReal}(0)

const CNUM_ZERO = zero(Coeff)
const CNUM_ONE = one(Coeff)
const CNUM_NEG1 = -CNUM_ONE
const CNUM_IM = to_cnum(im)
const CNUM_NEG_IM = -CNUM_IM
const CNUM_HALF = to_cnum(1 // 2)

@inline is_call_of(x::SymbolicUtils.BasicSymbolic, op::F) where {F} =
    SymbolicUtils.iscall(x) && SymbolicUtils.operation(x) === op

function has_subterm(pred::F, x) where {F}
    x isa SymbolicUtils.BasicSymbolic || return false
    pred(x) && return true
    SymbolicUtils.iscall(x) || return false
    return any(argument -> has_subterm(pred, argument), SymbolicUtils.arguments(x))
end

@inline function raw_depends_on(x, variable)
    isequal(x, variable) && return true
    x isa SymbolicUtils.BasicSymbolic || return false
    SymbolicUtils.iscall(x) || return false
    return any(argument -> raw_depends_on(argument, variable), SymbolicUtils.arguments(x))
end

@inline function iszero_num(x::Num)
    v = SymbolicUtils.unwrap(x)
    v isa Number && return iszero(v)
    return isequal(x, Num(0))
end

function insertion_sort!(v::AbstractVector, lt::F) where {F}
    @inbounds for i in 2:length(v)
        x = v[i]
        j = i - 1
        while j >= 1 && lt(x, v[j])
            v[j + 1] = v[j]
            j -= 1
        end
        v[j + 1] = x
    end
    return v
end

function position_of(pred::F, v::Union{AbstractVector, Tuple}) where {F}
    for i in eachindex(v)
        pred(v[i]) && return i
    end
    return 0
end
