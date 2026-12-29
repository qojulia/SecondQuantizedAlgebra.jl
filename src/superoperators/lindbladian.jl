"""
    Lindbladian{O}

A Lindblad generator that keeps its Hamiltonian and decay channels.

The generator is `L = -i[H, ·] + Σ γ 𝒟[J, K]`. `O` is `QAdd` for a polynomial model and `QExpr` when the Hamiltonian or a jump contains a
formal operator function. Build a generator with [`hamiltonian_action`](@ref),
[`dissipator`](@ref) and [`liouvillian`](@ref), and combine generators with `+`, scalar `*`
and [`Σ`](@ref). `L(ρ)` applies the generator, and `transpose(L)(A)` is the Heisenberg drift
of the observable `A`.

A `Lindbladian` is a form, not a claim of physicality: `H` may be non-Hermitian and the
rates complex or negative. It always preserves the trace. It preserves Hermiticity when `H`
and the rate matrix are Hermitian, and it generates a completely positive evolution when
the rate matrix is also positive semidefinite.

Equality is structural. Equal spellings of one channel compare equal, but a cross term is
not expanded, so two generators that act alike are compared with
`SuperOperator(L₁) == SuperOperator(L₂)`.

# Examples
```jldoctest
julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> L = hamiltonian_action(a' * a) + 2 * dissipator(a)
-i[a' * a, ·] + 2 * 𝒟[a]

julia> transpose(L)(a)
(-1 + -1im) * a
```

See also [`SuperOperator`](@ref), [`to_numeric_master`](@ref).
"""
struct Lindbladian{O <: Union{QAdd, QExpr}}
    hamiltonian::O
    channels::Dict{Channel{O}, CNum}
end

"""
    hamiltonian(L::Lindbladian)
    channels(L::Lindbladian)

The Hamiltonian of a Lindbladian, and a vector of its `Channel => rate` pairs sorted by
[`canonical_isless`](@ref).

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: hamiltonian, channels, jump

julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> L = hamiltonian_action(a' * a) + 2 * dissipator(a);

julia> hamiltonian(L)
a' * a

julia> ch, rate = first(channels(L)); jump(ch), rate
(a, 2)
```

See also [`Channel`](@ref), [`jump`](@ref).
"""
hamiltonian(L::Lindbladian) = L.hamiltonian
function channels(L::Lindbladian{O}) where {O}
    return sort!(collect(L.channels)::Vector{Pair{Channel{O}, CNum}}; by = first, lt = canonical_isless)
end

"""
    channels(L::Lindbladian) -> Vector

The decay channels of `L` as `Channel => rate` pairs, sorted by [`canonical_isless`](@ref). See
[`hamiltonian`](@ref) for an example.
"""
channels

"""
    effective_hamiltonian(L::Lindbladian)

The non-Hermitian Hamiltonian of the no-jump evolution of a Lindbladian.

For `L = -i[H, ·] + Σ γ 𝒟[J, K]` it is `H_eff = H - (i/2) Σ γ K'J`, the operator that acts
on the left of the state, `L(ρ) = -i H_eff ρ + … + Σ γ J ρ K'`. A summed or correlated
channel contributes its sum over the channel's scope, and the identity part of `K'J` is
kept, since its imaginary multiple contributes to the decay. When `L` preserves Hermiticity,
which needs a Hermitian `H` and rate matrix, the right action is `H_eff'` and
`L(ρ) = -i(H_eff ρ - ρ H_eff') + Σ γ J ρ K'`.

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: effective_hamiltonian

julia> @variables ω κ;

julia> a = Destroy(FockSpace(:c), :a);

julia> effective_hamiltonian(hamiltonian_action(ω * a' * a) + κ * dissipator(a))
(ω + ((-1//2)*κ)im) * a' * a
```

See also [`hamiltonian`](@ref), [`channels`](@ref), [`dissipator`](@ref).
"""
function effective_hamiltonian(L::Lindbladian{QAdd{A}}) where {A}
    b = QAddBuilder(A)
    accumulate!(b, L.hamiltonian)
    for (ch, γ) in L.channels
        accumulate!(b, sum_under_scope(no_jump_term(ch, γ), ch.scope, ch.ne))
    end
    return build(b)
end

function effective_hamiltonian(L::Lindbladian{QExpr{A}}) where {A}
    terms = QExprArg{A}[L.hamiltonian]
    for (ch, γ) in L.channels
        push!(terms, sum_under_scope(no_jump_term(ch, γ), ch.scope, ch.ne))
    end
    return qexpr_sum(terms)
end

no_jump_term(ch::Channel, γ::CNum) =
    scale_jump(adjoint(ch.partner) * ch.jump, CNUM_NEG_IM * (CNUM_HALF * γ))

"""
    LindbladianBuilder{O}()

An accumulator that builds a `Lindbladian{O}` from many terms in linear time.

Add generators with [`accumulate!`](@ref) and finish with [`build`](@ref). `sum` over an
array of Lindbladians uses it already.

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: LindbladianBuilder, QAdd, accumulate!, build

julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> b = LindbladianBuilder{QAdd}();

julia> accumulate!(b, dissipator(a)); accumulate!(b, dissipator(a));

julia> build(b)
2 * 𝒟[a]
```

See also [`SuperBuilder`](@ref).
"""
struct LindbladianBuilder{O <: Union{QAdd, QExpr}, HB}
    hamiltonian::HB
    channels::Dict{Channel{O}, CNum}
end
LindbladianBuilder{O}() where {O <: Union{QAdd, QExpr}} =
    LindbladianBuilder{O, typeof(hamiltonian_accumulator(O))}(
    hamiltonian_accumulator(O), Dict{Channel{O}, CNum}(),
)
LindbladianBuilder{QAdd}() = LindbladianBuilder{QAdd{BuiltinAlgebras}}()
LindbladianBuilder{QExpr}() = LindbladianBuilder{QExpr{BuiltinAlgebras}}()

function accumulate!(b::LindbladianBuilder{O}, L::Lindbladian, scale::CNum = CNUM_ONE) where {O}
    if !(L isa Lindbladian{O})
        (O <: QAdd && L isa Lindbladian{<:QAdd}) || (O <: QExpr && L isa Lindbladian{<:QExpr}) ||
            throw(MethodError(accumulate!, (b, L, scale)))
        A = algebras(O)
        algebras(L) <: A || builder_algebras_error(A, algebras(L))
        return accumulate!(b, with_algebras(A, L), scale)
    end
    iszero(scale) && return b
    H = L.hamiltonian
    add_hamiltonian!(b.hamiltonian, isequal(scale, CNUM_ONE) ? H : scale_jump(H, scale))
    for (ch, γ) in L.channels
        addto_key!(b.channels, ch, γ * scale)
    end
    return b
end

build(b::LindbladianBuilder{O}) where {O} =
    Lindbladian{O}(built_hamiltonian(b.hamiltonian), copy(b.channels))
finish!(b::LindbladianBuilder{O}) where {O} =
    Lindbladian{O}(built_hamiltonian(b.hamiltonian), b.channels)

"""
    add_channel!(b::LindbladianBuilder, J, K, γ, scope, ne)

Add `γ Σ_scope 𝒟[J, K]` (under `ne`) in canonical form: jump constants become the
Hamiltonian correction `G = (iγ/2)(β̄ J - α K')` (normalization rule 2), native content of
the jumps moves into the rate (rule 3), and unmentioned binders are counted (rule I5).
"""
function add_channel!(
        b::LindbladianBuilder{O}, J::O, K::O, γ::CNum, scope::Vector{Index},
        ne::Vector{NonEqualPair},
    ) where {O <: Union{QAdd, QExpr}}
    iszero(γ) && return b
    check_jump(J)
    check_jump(K)
    J0, α = split_constant(J)
    K0, β = split_constant(K)
    if !(iszero(α) && iszero(β))
        G = (adjoint(β) * J0 - α * adjoint(K0)) * (CNUM_HALF * (CNUM_IM * γ))
        iszero(G) || add_hamiltonian!(b.hamiltonian, sum_under_scope(G, scope, ne))
    end
    (iszero(J0) || iszero(K0)) && return b
    J0, K0, rate = move_content_to_rate(J0, K0, γ)
    kept, cne, rate = count_unmentioned_binders(J0, K0, rate, scope, ne)
    iszero(rate) && return b
    addto_key!(b.channels, Channel{O}(J0, K0, kept, cne), rate)
    return b
end

algebras(::Lindbladian{O}) where {O} = algebras(O)
algebras(::Type{Lindbladian{O}}) where {O} = algebras(O)

Base.zero(::Type{Lindbladian}) = zero(Lindbladian{QAdd{BuiltinAlgebras}})
Base.zero(::Type{Lindbladian{QAdd{A}}}) where {A} = Lindbladian{QAdd{A}}(zero_qadd(A), Dict{Channel{QAdd{A}}, CNum}())
Base.zero(::Type{Lindbladian{QExpr{A}}}) where {A} = Lindbladian{QExpr{A}}(qexpr_zero(A), Dict{Channel{QExpr{A}}, CNum}())
Base.zero(::L) where {L <: Lindbladian} = zero(L)
Base.iszero(L::Lindbladian) = iszero(L.hamiltonian) && isempty(L.channels)

@noinline function lindbladian_one_error()
    throw(
        ArgumentError(
            "the identity map is not a Lindbladian (every Lindbladian satisfies " *
                "`transpose(L)(1) == 0`); use `one(SuperOperator)`",
        ),
    )
end
Base.one(::Type{<:Lindbladian}) = lindbladian_one_error()
Base.one(::Lindbladian) = lindbladian_one_error()
Base.isone(::Lindbladian) = false

Base.isequal(a::Lindbladian, b::Lindbladian) =
    isequal(a.hamiltonian, b.hamiltonian) && isequal(a.channels, b.channels)
Base.:(==)(a::Lindbladian, b::Lindbladian) = isequal(a, b)
Base.hash(L::Lindbladian, h::UInt) = hash(:Lindbladian, hash(L.hamiltonian, hash(L.channels, h)))


"""
    hamiltonian_action(H)

The coherent part of a Lindblad generator with Hamiltonian `H`.

It acts as `ρ ↦ -i[H, ρ]`. The identity part of `H` is dropped, since it commutes with every state. A summed `H` keeps
its summation scope.

# Examples
```jldoctest
julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> hamiltonian_action(a' * a + 1)
-i[a' * a, ·]
```

See also [`dissipator`](@ref), [`Lindbladian`](@ref).
"""
function hamiltonian_action(H::Union{QField, Coefficient})
    G = as_side(H)
    return Lindbladian{typeof(G)}(drop_identity(G), Dict{Channel{typeof(G)}, CNum}())
end

jump_type(::QAdd{A}, ::QAdd{B}) where {A, B} = QAdd{Union{A, B}}
jump_type(a::QField, b::QField) = QExpr{joint_algebras(a, b)}

promote_jump(::Type{QAdd{A}}, x::QAdd) where {A} = with_algebras(A, x)
promote_jump(::Type{QExpr{A}}, x::QAdd) where {A} = qexpr_from_qadd(with_algebras(A, x))
promote_jump(::Type{QExpr{A}}, x::QExpr) where {A} = with_algebras(A, x)

"""
    dissipator(J)
    dissipator(J, K)
    dissipator(J, Γ, i => j, ...)

A decay channel of a Lindblad generator with jump operator `J`.

`dissipator(J)` acts as `𝒟[J](ρ) = J ρ J' - (J'J ρ + ρ J'J)/2`, and `dissipator(J, K)` is the cross channel `𝒟[J, K](ρ) = J ρ K' - (K'J ρ + ρ K'J)/2`. Rates are
scalar prefactors, `κ * dissipator(a)`. A numeric factor of a jump moves into the rate, and
a constant in a jump moves into the Hamiltonian as the drive it generates.

`dissipator(J, Γ, i => j)` is the correlated family `Σᵢ Σⱼ Γ(i, j) 𝒟[Jᵢ, Jⱼ]`, where `i` is
a free index of `J` and `j` a second index on the same space and range. The diagonal
`i = j` is split off as `Γ(i, i) 𝒟[Jᵢ]`. Several pairs give a family over several indices.
A jump that carries its own `Σ` throws.

# Examples
```jldoctest
julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> dissipator(a)(a' * a)
1 + 2 * a' * a

julia> dissipator(2a) == 4 * dissipator(a)
true
```

See also [`hamiltonian_action`](@ref), [`liouvillian`](@ref), [`Lindbladian`](@ref).
"""
dissipator(J::Union{QField, Coefficient}) = dissipator_pair(as_side(J), as_side(J))
dissipator(J::Union{QField, Coefficient}, K::Union{QField, Coefficient}) =
    dissipator_pair(as_side(J), as_side(K))

function dissipator_pair(J::QField, K::QField)
    O = jump_type(J, K)
    b = LindbladianBuilder{O}()
    add_channel!(b, promote_jump(O, J), promote_jump(O, K), CNUM_ONE, Index[], EMPTY_NE)
    return finish!(b)
end

function check_family_pair(J::QAdd, i::Index, j::Index)
    i.space_index == j.space_index || throw(
        ArgumentError("`dissipator(J, Γ, i => j)`: $(index_name(i)) and $(index_name(j)) act on different spaces"),
    )
    i.range_id == j.range_id || throw(
        ArgumentError("`dissipator(J, Γ, i => j)`: $(index_name(i)) and $(index_name(j)) have different ranges"),
    )
    mentions_index(J, i) || throw(
        ArgumentError("`dissipator(J, Γ, i => j)`: $(index_name(i)) is not a free index of the jump"),
    )
    mentions_index(J, j) && throw(
        ArgumentError("`dissipator(J, Γ, i => j)`: the partner index $(index_name(j)) already occurs in the jump"),
    )
    return nothing
end

function dissipator(J::Union{QSym, QAdd}, Γ::Coefficient, pair::Pair{Index, Index}, more::Pair{Index, Index}...)
    Jq = as_side(J)
    isempty(Jq.indices) || summed_side_error("`dissipator`")
    family = Pair{Index, Index}[pair, more...]
    for (i, j) in family
        check_family_pair(Jq, i, j)
    end
    specs = Tuple{Dict{Index, Index}, CNum, Vector{Index}, Vector{NonEqualPair}}[
        (Dict{Index, Index}(), to_cnum(Γ), Index[], EMPTY_NE),
    ]
    for (i, j) in family
        next = similar(specs, 0)
        for (partners, γ, sc, ne) in specs
            off = copy(partners)
            off[i] = j
            push!(next, (off, γ, vcat(sc, Index[i, j]), merge_ne_pair(ne, i, j)))
            push!(next, (partners, change_index(γ, j, i), vcat(sc, Index[i]), ne))
        end
        specs = next
    end
    b = LindbladianBuilder{typeof(Jq)}()
    for (partners, γ, sc, ne) in specs
        K = isempty(partners) ? Jq : change_index(Jq, partners)
        add_channel!(b, Jq, K, γ, sc, ne)
    end
    return finish!(b)
end

"""
    liouvillian(H, J; rates = nothing)

The Lindblad generator of the Hamiltonian `H` and the jump operators `J`, in the
QuantumOptics convention.

The generator is `-i[H, ·] + Σᵢⱼ Γ[i, j] 𝒟[J[i], J[j]]`. `rates` is `nothing` for unit
rates, a vector of rates, or a matrix `Γ` whose entry `Γ[i, j]` multiplies
`J[i] ρ J[j]'`. An empty `J` gives the coherent part only. The name is public but not
exported, since QuantumOpticsBase exports a numerical `liouvillian`.

# Examples
```jldoctest
julia> using SecondQuantizedAlgebra: liouvillian

julia> h = FockSpace(:c); a = Destroy(h, :a);

julia> liouvillian(a' * a, [a, a']; rates = [1, 2])
-i[a' * a, ·] + 𝒟[a] + 2 * 𝒟[a']
```

See also [`dissipator`](@ref), [`hamiltonian_action`](@ref).
"""
liouvillian(H::Union{QField, Coefficient}, J::AbstractVector; rates = nothing) =
    hamiltonian_action(H) + channel_family(J, rates)

jumps_algebra(::AbstractVector{<:Union{Op{A}, QAdd{A}, QExpr{A}}}) where {A} = A
jumps_algebra(J::AbstractVector) = algebra_union(operand_algebras, J)

function channel_family(jumps::AbstractVector, rates)
    A = jumps_algebra(jumps)
    A === BuiltinAlgebras && return channel_family_typed(BuiltinAlgebras, jumps, rates)
    return channel_family_typed(A, jumps, rates)
end

function channel_family_typed(::Type{A}, jumps::AbstractVector, rates) where {A}
    check_algebras(A)
    if !(eltype(jumps) <: Union{Op, QAdd}) && any(j -> j isa QExpr, jumps)
        b = LindbladianBuilder{QExpr{A}}()
        formal_jumps = eltype(jumps) <: QExpr ? jumps : map(j -> promote_jump(QExpr{A}, as_side(j)), jumps)
        add_channels!(b, formal_jumps, rates)
        return finish!(b)
    end
    b = LindbladianBuilder{QAdd{A}}()
    add_channels!(b, jumps, rates)
    return finish!(b)
end

add_channels!(b::LindbladianBuilder, J::AbstractVector, ::Nothing) =
    foreach(Jk -> accumulate!(b, dissipator(Jk)), J)

function add_channels!(b::LindbladianBuilder, J::AbstractVector, rates::AbstractVector)
    length(rates) == length(J) || throw(
        ArgumentError("liouvillian: $(length(rates)) rates for $(length(J)) jump operators"),
    )
    for k in eachindex(J, rates)
        accumulate!(b, dissipator(J[k]), to_cnum(rates[k]))
    end
    return b
end

function add_channels!(b::LindbladianBuilder, J::AbstractVector, rates::AbstractMatrix)
    n = length(J)
    size(rates) == (n, n) || throw(
        ArgumentError("liouvillian: rate matrix of size $(size(rates)) for $n jump operators"),
    )
    for a in 1:n, c in 1:n
        iszero(rates[a, c]) && continue
        accumulate!(b, a == c ? dissipator(J[a]) : dissipator(J[a], J[c]), to_cnum(rates[a, c]))
    end
    return b
end

add_channels!(::LindbladianBuilder, ::AbstractVector, ::Any) =
    throw(ArgumentError("liouvillian: rates must be a vector or a matrix"))

liouvillian(H::Union{QField, Coefficient}) = hamiltonian_action(H)

function map_lindbladian_terms(f::F, ::Type{P}, L::Lindbladian) where {F, P}
    chans = Dict{Channel{P}, CNum}()
    sizehint!(chans, length(L.channels))
    for (ch, γ) in L.channels
        J = f(ch.jump)
        K = is_diagonal(ch) ? J : f(ch.partner)
        chans[Channel{P}(J, K, copy(ch.scope), copy_ne(ch.ne))] = γ
    end
    return Lindbladian{P}(f(L.hamiltonian), chans)
end

formal_lindbladian(L::Lindbladian{QAdd{A}}) where {A} =
    map_lindbladian_terms(qexpr_from_qadd, QExpr{A}, L)
formal_lindbladian(L::Lindbladian{<:QExpr}) = L

Base.:+(a::Lindbladian{QAdd{A}}, b::Lindbladian{QAdd{A}}) where {A} = add_lindbladians(a, b)
Base.:+(a::Lindbladian{QExpr{A}}, b::Lindbladian{QExpr{A}}) where {A} = add_lindbladians(a, b)

with_algebras(::Type{A}, L::Lindbladian{<:Union{QAdd{A}, QExpr{A}}}) where {A} = L
function with_algebras(::Type{A}, L::Lindbladian{O}) where {A, O}
    check_algebras(A)
    P = O <: QAdd ? QAdd{A} : QExpr{A}
    return map_lindbladian_terms(x -> with_algebras(A, x), P, L)
end
Base.:+(a::Lindbladian{<:QAdd}, b::Lindbladian{<:QAdd}) = with_joint(+, a, b)
Base.:+(a::Lindbladian{<:QExpr}, b::Lindbladian{<:QExpr}) = with_joint(+, a, b)
function add_lindbladians(a::Lindbladian{O}, b::Lindbladian{O}) where {O}
    builder = LindbladianBuilder{O}()
    accumulate!(builder, a)
    accumulate!(builder, b)
    return finish!(builder)
end
Base.:+(a::Lindbladian{<:QAdd}, b::Lindbladian{<:QExpr}) = formal_lindbladian(a) + b
Base.:+(a::Lindbladian{<:QExpr}, b::Lindbladian{<:QAdd}) = a + formal_lindbladian(b)
Base.:+(a::Lindbladian) = a

function scale(L::Lindbladian{O}, c::CNum) where {O}
    iszero(c) && return zero(Lindbladian{O})
    isequal(c, CNUM_ONE) && return L
    builder = LindbladianBuilder{O}()
    accumulate!(builder, L, c)
    return finish!(builder)
end
Base.:-(L::Lindbladian) = scale(L, CNUM_NEG1)
Base.:-(a::Lindbladian, b::Lindbladian) = a + (-b)
Base.:*(L::Lindbladian, c::Coefficient) = scale(L, to_cnum(c))
Base.:*(c::Coefficient, L::Lindbladian) = scale(L, to_cnum(c))

function SuperOperator(L::Lindbladian{QAdd{A}}) where {A}
    b = SuperBuilder(A)
    lower_hamiltonian!(b, L.hamiltonian)
    for (ch, γ) in L.channels
        lower_channel!(b, ch.jump, ch.partner, γ, ch.scope, ch.ne)
    end
    return finish!(b)
end

function lower_hamiltonian!(b::SuperBuilder{A}, H::QAdd{A}) where {A}
    for (t, c) in H.arguments
        addto_key!(b.args, SuperTerm(copy(t.ops), no_ops(A), copy_ne(t.ne)), CNUM_NEG_IM * c)
        addto_key!(b.args, SuperTerm(no_ops(A), copy(t.ops), copy_ne(t.ne)), CNUM_IM * c)
    end
    merge_indices!(b.indices, H.indices)
    return b
end

function lower_channel!(
        b::SuperBuilder{A}, J::QAdd{A}, K::QAdd{A}, γ::CNum, scope::Vector{Index},
        ne::Vector{NonEqualPair},
    ) where {A}
    minus_half = CNUM_NEG1 * (CNUM_HALF * γ)
    for (tj, cj) in J.arguments, (tk, ck) in K.arguments
        emit_sandwich!(
            b.args, tj.ops, reversed_adjoint(tk.ops), γ * (cj * conj(ck)),
            merge_ne(ne, merge_ne(tj.ne, tk.ne)), scope,
        )
    end
    for (t, c) in adjoint(K) * J
        term_ne = merge_ne(ne, t.ne)
        emit_sandwich!(b.args, t.ops, no_ops(A), minus_half * c, term_ne, scope)
        emit_sandwich!(b.args, no_ops(A), t.ops, minus_half * c, term_ne, scope)
    end
    merge_indices!(b.indices, scope)
    return b
end

SuperOperator(S::SuperOperator) = S

function Σ(L::Lindbladian{QAdd{A}}, i::Index, non_equal::Vector{Index} = Index[]) where {A}
    require_sum_range(i)
    i in L.hamiltonian.indices && shared_binder_error(i)
    b = LindbladianBuilder{QAdd{A}}()
    iszero(L.hamiltonian) || add_hamiltonian!(b.hamiltonian, Σ(L.hamiltonian, i, non_equal))
    for (ch, γ) in L.channels
        i in ch.scope && shared_binder_error(i)
        ne_aug = merge_ne_pairs(ch.ne, i, non_equal)
        scope_i = vcat(ch.scope, Index[i])
        if !channel_mentions(ch.jump, ch.partner, γ, i)
            add_channel!(b, ch.jump, ch.partner, γ, scope_i, ne_aug)
            continue
        end
        ops = Op{A}[o for q in (ch.jump, ch.partner) for t in keys(q.arguments) for o in t.ops]
        diag = coinciding_pairs(i, ops, ne_aug)
        add_channel!(b, ch.jump, ch.partner, γ, scope_i, merge_ne_pairs(ne_aug, diag))
        for (_, ext) in diag
            add_channel!(
                b, change_index(ch.jump, i, ext),
                change_index(ch.partner, i, ext), change_index(γ, i, ext), copy(ch.scope),
                diagonal_ne(ne_aug, diag, i, ext),
            )
        end
    end
    return finish!(b)
end

Σ(L::Lindbladian, i::Index, j::Index, rest::Index...) = Σ(Σ(L, i), j, rest...)
