# Perturbation-theory inspection, exact rational powers/radicals, deterministic ordering,
# and weighted multi-parameter power counting for `ExactScalars.ExactScalar`.

#########################
#  Exact Rational Powers
#########################

Base.://(a::ExactScalar, b::ExactScalar) = a / b
Base.://(a::ExactScalar, b::CoeffOperand) = a / to_cnum(b)
Base.://(a::CoeffOperand, b::ExactScalar) = to_cnum(a) / b

function expim(c::ExactScalar)::ExactScalar
    cnum_is_real(c) || nonreal_phase_argument(c)
    return phase_coeff(raw_tail(c), false)
end

raw_pow_fallback(base::ExactScalar, r::Rational{Int})::RawExpression =
    SymbolicUtils.term(^, raw_tail(base), r; type = Complex{Real}, shape = SCALAR_SHAPE)

@inline resolve_radical_fallback(base::ExactScalar, r::Rational{Int}) =
    raw_coeff(raw_pow_fallback(base, r), true)
@inline pow_fallback_leaf(fb::RawExpression, ::Rational{Int})::ExactScalar = raw_leaf(fb)
@inline pow_fallback_leaf(base::ExactScalar, r::Rational{Int})::ExactScalar = raw_leaf(raw_pow_fallback(base, r))

@inline scalar_rational_power(z::ComplexF64, r::Rational{Int}, ::Union{RawExpression, ExactScalar})::ExactScalar =
    native(z^Float64(r))

function scalar_rational_power(
        z::ExactGaussian, r::Rational{Int}, fb::F,
    )::ExactScalar where {F <: Union{RawExpression, ExactScalar}}
    if iszero(z.im)
        q = Rational{BigInt}(z.re, z.den)
        q >= 0 && return numeric_radical(q, r, fb)
        denominator(r) == 2 && return negative_radical(q, r, fb, false)
        return pow_fallback_leaf(fb, r)
    end
    if r == 1 // 2
        denested = denest_gaussian_sqrt(z)
        denested !== nothing && return denested
    end
    return pow_fallback_leaf(fb, r)
end

function csr_monomial_rational_power(
        p::Poly, r::Rational{Int}, fb::F,
    )::ExactScalar where {F <: Union{RawExpression, ExactScalar}}
    scalar = csr_term_scalar(p, 1)
    csr_term_is_constant(p, 1) && return scalar_rational_power(scalar, r, fb)
    lo, hi = Int(@inbounds p.offsets[1]), Int(@inbounds p.offsets[2]) - 1
    len = hi - lo + 1
    if csr_has_flag(p, VAR_PHASE)
        len == 1 && isone(scalar) && fractional_phase_error()
        return pow_fallback_leaf(fb, r)
    end
    (iszero(imag(scalar)) && real(scalar) > 0) || return pow_fallback_leaf(fb, r)
    # Distributing a fractional power is sound over positive prime radical atoms and at
    # most one bare unit-exponent symbolic factor.
    nonradical = 0
    @inbounds for k in lo:hi
        !iszero(p.var_flags[p.var_ids[k]] & VAR_RADICAL) && continue
        nonradical += 1
        (nonradical > 1 || p.exps[k] != 1) && return pow_fallback_leaf(fb, r)
    end
    value = real(scalar)
    magnitude = value isa Float64 ?
        native(ComplexF64(value^Float64(r))) :
        numeric_radical(Rational{BigInt}(value), r, fb)
    is_raw_coeff(magnitude) && return pow_fallback_leaf(fb, r)
    syms = RawExpression[@inbounds p.vars[p.var_ids[k]] for k in lo:hi]
    new_exps = Rational{Int}[@inbounds p.exps[k] * r for k in lo:hi]
    return magnitude * csr_single_term_coeff(EXACT_ONE, syms, new_exps)
end

function pow_cnum_rational(
        base::ExactScalar, r::Rational{Int}, fb::F,
    )::ExactScalar where {F <: Union{RawExpression, ExactScalar}}
    t = coeff_tail(base)
    t isa Native && return scalar_rational_power(native_scalar(base), r, fb)
    if t isa Poly
        poly_nterms(t) == 1 && return csr_monomial_rational_power(t, r, fb)
        if r == 1 // 2 && poly_nterms(t) == 2
            denested = denest_quadratic_sqrt(t)
            denested !== nothing && return denested
        end
    end
    return pow_fallback_leaf(fb, r)
end

function Base.:^(base::ExactScalar, e::Rational)::ExactScalar
    r = Rational{Int}(e)
    isone(denominator(r)) && return pow_cnum_integer(base, Int(numerator(r)))
    iszero(base) && return r > 0 ? CNUM_ZERO : throw(DivideError())
    return pow_cnum_rational(base, r, base)
end

Base.sqrt(c::ExactScalar)::ExactScalar = c^(1 // 2)

#########################
#  Deterministic Total Ordering (`Base.isless`)
#########################

@inline function coeff_order_rank(c::ExactScalar)::Int
    t = coeff_tail(c)
    t isa Native && return 0
    t isa Poly && return is_constant_poly(t) ? 0 : 1
    t isa RatFunc && return 2
    return 3
end

@inline function constant_coeff_scalar(c::ExactScalar)::CoeffScalar
    t = c.tail
    t isa Native && return native_scalar(c)
    return poly_constant_scalar(t::Poly)
end

function Base.isless(a::ExactScalar, b::ExactScalar)::Bool
    ra, rb = coeff_order_rank(a), coeff_order_rank(b)
    ra == rb || return ra < rb
    ra == 0 && return scalar_isless(constant_coeff_scalar(a), constant_coeff_scalar(b))
    ra == 1 && return poly_isless(a.tail::Poly, b.tail::Poly)
    ra == 2 && return ratfunc_isless(coeff_tail(a)::RatFunc, coeff_tail(b)::RatFunc)
    ta, tb = coeff_tail(a)::RawSymbolicCoeff, coeff_tail(b)::RawSymbolicCoeff
    isequal(ta.expr, tb.expr) && return ta.known_real < tb.known_real
    return atom_less(ta.expr, tb.expr)
end

#########################
#  Perturbation & Laurent-Polynomial Inspection API
#########################

@inline function unwrap_var_atom(v)::RawExpression
    v isa RawExpression && return v
    v isa Num && return SymbolicUtils.unwrap(v)
    if v isa ExactScalar
        t = v.tail
        if t isa Poly && poly_nterms(t) == 1 && csr_term_length(t, 1) == 1 &&
                isone(@inbounds t.exps[1]) && isone(csr_term_scalar(t, 1))
            return @inbounds t.vars[t.var_ids[1]]
        end
        throw(ArgumentError("expected a single bare symbolic variable, got `$v`"))
    end
    throw(ArgumentError("expected a symbolic variable, got `$(typeof(v))`: `$v`"))
end

function collect_poly_vars!(out::Vector{RawExpression}, p::Poly)
    @inbounds for i in eachindex(p.vars)
        !iszero(p.var_flags[i] & VAR_RADICAL) && continue
        s = p.vars[i]
        is_pi_atom(s) && continue
        any(x -> x === s || isequal(x, s), out) || push!(out, s)
    end
    return out
end

function collect_raw_vars!(out::Vector{RawExpression}, x::RawExpression)
    if SymbolicUtils.issym(x)
        any(y -> y === x, out) || push!(out, x)
    elseif SymbolicUtils.iscall(x)
        for arg in SymbolicUtils.arguments(x)
            arg isa RawExpression && collect_raw_vars!(out, arg)
        end
    end
    return out
end

"""
    variables(c::ExactScalar) -> Vector{BasicSymbolic{SymReal}}

Return the unique non-radical symbolic variable atoms occurring in `c`.

# Examples

```jldoctest
julia> using ExactScalars: variables

julia> @variables g Δ;

julia> length(variables(ExactScalar(g^2 / Δ) + sqrt(ExactScalar(2))))
2
```

See also [`depends_on`](@ref), [`terms`](@ref).
"""
function variables(c::ExactScalar)::Vector{RawExpression}
    t = coeff_tail(c)
    out = RawExpression[]
    t isa Native && return out
    t isa Poly && return collect_poly_vars!(out, t)
    if t isa RatFunc
        collect_poly_vars!(out, t.num)
        for (f, _) in t.den
            collect_poly_vars!(out, f)
        end
        return out
    end
    return collect_raw_vars!(out, (t::RawSymbolicCoeff).expr)
end

split_csr_poly_terms(p::Poly, scalars::Vector{E}) where {E <: ExactGaussian} =
    ExactScalar[csr_extract_term_coeff(p, scalars, i) for i in eachindex(scalars)]

"""
    terms(c::ExactScalar) -> Vector{ExactScalar}

Split `c` into its canonical monomial [`ExactScalar`](@ref) summands. Returns an empty vector
for `0`.

# Examples

```jldoctest
julia> using ExactScalars: terms

julia> @variables g Δ;

julia> length(terms(ExactScalar(1 + 2g + g^2)))
3
```

See also [`coeff`](@ref), [`variables`](@ref).
"""
function terms(c::ExactScalar)::Vector{ExactScalar}
    iszero(c) && return ExactScalar[]
    t = c.tail
    t isa Poly && return split_csr_poly_terms(t, t.scalars)
    return ExactScalar[c]
end

den_depends_on_atom(den::DenFactors, atom::RawExpression)::Bool =
    any(p -> poly_depends_on(p.first, atom), den)

function parse_monomial_pattern(mono)::Tuple{Vector{RawExpression}, Vector{Rational{Int}}}
    cm = to_cnum(mono)
    t = cm.tail
    if t isa Native
        isone(native_scalar(cm)) ||
            throw(ArgumentError("expected a unit-coefficient monomial pattern, got `$mono`"))
        return (RawExpression[], Rational{Int}[])
    elseif t isa Poly && poly_nterms(t) == 1
        isone(csr_term_scalar(t, 1)) ||
            throw(ArgumentError("expected a unit-coefficient monomial pattern, got `$mono`"))
        csr_has_flag(t, VAR_RADICAL) &&
            throw(ArgumentError("monomial pattern cannot contain numeric radicals: `$mono`"))
        lo, hi = Int(@inbounds t.offsets[1]), Int(@inbounds t.offsets[2]) - 1
        return (RawExpression[@inbounds t.vars[t.var_ids[k]] for k in lo:hi], t.exps[lo:hi])
    end
    throw(ArgumentError("expected a single monomial pattern, got `$mono`"))
end

function resolve_check_vars(pat_syms::Vector{RawExpression}, vars)::Vector{RawExpression}
    vars === nothing && return pat_syms
    out = copy(pat_syms)
    for v in vars
        a = unwrap_var_atom(v)
        any(x -> x === a, out) || push!(out, a)
    end
    return out
end

function extract_csr_coeff(
        p::Poly,
        scalars::Vector{E},
        pat_syms::Vector{RawExpression},
        pat_exps::Vector{Rational{Int}},
        check_vars::Vector{RawExpression},
    )::ExactScalar where {E <: ExactGaussian}
    npat = length(pat_syms)
    pat_vids = Vector{UInt32}(undef, npat)
    @inbounds for i in 1:npat
        vid = find_var_id(p, pat_syms[i])
        iszero(vid) && !iszero(pat_exps[i]) && return CNUM_ZERO
        pat_vids[i] = vid
    end
    zero_vids = UInt32[]
    for v in check_vars
        any(x -> x === v, pat_syms) && continue
        vid = find_var_id(p, v)
        iszero(vid) || push!(zero_vids, vid)
    end
    do_strip = !isempty(pat_vids)
    strip_mask = do_strip ? falses(length(p.vars)) : falses(0)
    if do_strip
        @inbounds for vid in pat_vids
            iszero(vid) || (strip_mask[vid] = true)
        end
    end
    out_s = E[]
    out_off = Int32[Int32(1)]
    out_ids = UInt32[]
    out_exps = Rational{Int}[]
    @inbounds for i in eachindex(scalars)
        matched = true
        for j in 1:npat
            csr_term_exp(p, i, pat_vids[j]) == pat_exps[j] || (matched = false; break)
        end
        matched || continue
        for zvid in zero_vids
            iszero(csr_term_exp(p, i, zvid)) || (matched = false; break)
        end
        matched || continue
        push!(out_s, scalars[i])
        for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
            vid = p.var_ids[k]
            do_strip && strip_mask[vid] && continue
            push!(out_ids, vid)
            push!(out_exps, p.exps[k])
        end
        push!(out_off, Int32(length(out_ids) + 1))
    end
    isempty(out_s) && return CNUM_ZERO
    return from_csr_poly(trim_unused_vars(p.vars, p.var_flags, out_s, out_off, out_ids, out_exps))
end

"""
    coeff(c::ExactScalar, mono; vars = nothing) -> ExactScalar

Extract the coefficient multiplying monomial `mono` in polynomial [`ExactScalar`](@ref) `c`,
stripping `mono`.

When `vars` is omitted, matches every variable appearing in `mono`. When `vars` is given,
every variable in `vars` not in `mono` must appear with exponent `0`.

# Examples

```jldoctest
julia> using ExactScalars: coeff

julia> @variables g Δ;

julia> coeff(ExactScalar(Δ + 2g + 3g^2 * Δ), g^2) == ExactScalar(3Δ)
true
```

See also [`terms`](@ref), [`order_bounds`](@ref).
"""
function coeff(c::ExactScalar, mono; vars = nothing)::ExactScalar
    iszero(c) && return CNUM_ZERO
    pat_syms, pat_exps = parse_monomial_pattern(mono)
    check_vars = resolve_check_vars(pat_syms, vars)
    t = coeff_tail(c)
    t isa Native && return isempty(pat_syms) ? c : CNUM_ZERO
    t isa Poly && return extract_csr_coeff(t, t.scalars, pat_syms, pat_exps, check_vars)
    if t isa RatFunc && !any(v -> den_depends_on_atom(t.den, v), check_vars)
        kept = extract_csr_coeff(t.num, t.num.scalars, pat_syms, pat_exps, check_vars)
        return iszero(kept) ? CNUM_ZERO : ratfunc_build(coeff_as_poly(kept), copy(t.den))
    end
    throw(
        ArgumentError(
            "coeff requires a polynomial ExactScalar (or a RatFunc whose denominator is independent of the matched variables), got `$c`",
        ),
    )
end

#########################
#  Weighted Multi-Parameter Power Counting & Truncated Multiplication
#########################

const WeightTable = Vector{Pair{RawExpression, Rational{Int}}}

function parse_weights(weights)::WeightTable
    if weights isa Num || weights isa RawExpression || weights isa ExactScalar
        return Pair{RawExpression, Rational{Int}}[unwrap_var_atom(weights) => (1 // 1)]
    elseif weights isa Pair
        return Pair{RawExpression, Rational{Int}}[
            unwrap_var_atom(weights.first) => Rational{Int}(weights.second),
        ]
    end
    out = WeightTable()
    for pair in weights
        pair isa Pair || throw(ArgumentError("expected `var => weight` pairs, got `$pair`"))
        a, w = unwrap_var_atom(pair.first), Rational{Int}(pair.second)
        idx = findfirst(p -> p.first === a, out)
        if idx === nothing
            push!(out, a => w)
        elseif out[idx].second != w
            throw(ArgumentError("conflicting weights for variable `$a`: $(out[idx].second) vs $w"))
        end
    end
    return out
end

function csr_var_weights(p::Poly, weights::WeightTable)::Vector{Rational{Int}}
    vw = zeros(Rational{Int}, length(p.vars))
    @inbounds for i in eachindex(p.vars)
        v = p.vars[i]
        for (a, aw) in weights
            v === a && (vw[i] = aw; break)
        end
    end
    return vw
end

@inline function csr_term_weight(p::Poly, vw::Vector{Rational{Int}}, i::Int)::Rational{Int}
    acc = 0 // 1
    @inbounds for k in Int(p.offsets[i]):(Int(p.offsets[i + 1]) - 1)
        acc += p.exps[k] * vw[p.var_ids[k]]
    end
    return acc
end

function csr_term_weights(p::Poly, weights::WeightTable)::Vector{Rational{Int}}
    vw = csr_var_weights(p, weights)
    return Rational{Int}[csr_term_weight(p, vw, i) for i in eachindex(p.scalars)]
end

function csr_weighted_bounds(p::Poly, weights::WeightTable)::Tuple{Rational{Int}, Rational{Int}}
    vw = csr_var_weights(p, weights)
    lo = hi = csr_term_weight(p, vw, 1)
    for i in 2:length(p.scalars)
        w = csr_term_weight(p, vw, i)
        w < lo && (lo = w)
        w > hi && (hi = w)
    end
    return (lo, hi)
end

function den_homogeneous_weight(den::DenFactors, weights::WeightTable)::Tuple{Bool, Rational{Int}}
    total = 0 // 1
    for (f, e) in den
        lo, hi = csr_weighted_bounds(f, weights)
        lo == hi || return (false, 0 // 1)
        total += e * lo
    end
    return (true, total)
end

"""
    order_bounds(c::ExactScalar, weights) -> Tuple{Rational{Int}, Rational{Int}}

Return `(min_order, max_order)` of `c` under `weights`, where `weights` is a single
symbolic variable (weight `1`), a `var => weight` pair, or a collection (`Tuple`, `Vector`,
`Dict`) of `var => weight` pairs.

Succeeds for polynomial `ExactScalar` values and for rational functions whose denominator factors
are each homogeneous under `weights`.

# Examples

```jldoctest
julia> using ExactScalars: order_bounds

julia> @variables g Δ;

julia> order_bounds(ExactScalar(1 + g^2 / Δ), (g => 1, Δ => 1))
(0//1, 1//1)

julia> order_bounds(ExactScalar(1 + g + g^3), g)
(0//1, 3//1)
```

See also [`truncate_order`](@ref), [`mul_truncated`](@ref), [`series`](@ref).
"""
function order_bounds(c::ExactScalar, weights)::Tuple{Rational{Int}, Rational{Int}}
    iszero(c) && throw(ArgumentError("order_bounds is undefined for zero ExactScalar"))
    wt = parse_weights(weights)
    t = coeff_tail(c)
    t isa Native && return (0 // 1, 0 // 1)
    t isa Poly && return csr_weighted_bounds(t, wt)
    if t isa RatFunc
        ok, den_w = den_homogeneous_weight(t.den, wt)
        if ok
            lo, hi = csr_weighted_bounds(t.num, wt)
            return (lo - den_w, hi - den_w)
        end
    end
    throw(
        ArgumentError(
            "order_bounds requires a polynomial ExactScalar (or a RatFunc with homogeneous denominator in the weighted variables), got `$c`",
        ),
    )
end

@inline in_order_window(w::Rational{Int}, min_w::Union{Nothing, Rational{Int}}, max_w::Union{Nothing, Rational{Int}})::Bool =
    (min_w === nothing || w >= min_w) && (max_w === nothing || w <= max_w)

function csr_truncate_weighted(
        p::Poly, wt::WeightTable,
        min_w::Union{Nothing, Rational{Int}}, max_w::Union{Nothing, Rational{Int}},
    )::ExactScalar
    tw = csr_term_weights(p, wt)
    keep = count(w -> in_order_window(w, min_w, max_w), tw)
    keep == 0 && return CNUM_ZERO
    keep == length(tw) && return poly_coeff(p)
    return csr_filter_terms(i -> in_order_window(@inbounds(tw[i]), min_w, max_w), p, p.scalars, keep)
end

"""
    truncate_order(c::ExactScalar, weights; min = nothing, max = nothing) -> ExactScalar

Retain only terms of `c` whose weighted order under `weights` satisfies
`min <= order <= max`. Accepts a single variable (weight `1`), a `var => weight` pair, or
a collection of `var => weight` pairs.

# Examples

```jldoctest
julia> using ExactScalars: truncate_order

julia> @variables g;

julia> truncate_order(ExactScalar(1 + g + g^2 + g^3), g; max = 2) == ExactScalar(1 + g + g^2)
true
```

See also [`order_bounds`](@ref), [`mul_truncated`](@ref), [`series`](@ref).
"""
function truncate_order(
        c::ExactScalar,
        weights;
        min::Union{Nothing, Integer, Rational} = nothing,
        max::Union{Nothing, Integer, Rational} = nothing,
    )::ExactScalar
    iszero(c) && return CNUM_ZERO
    min_r = min === nothing ? nothing : Rational{Int}(min)
    max_r = max === nothing ? nothing : Rational{Int}(max)
    return truncate_order_parsed(c, parse_weights(weights), min_r, max_r)
end

function truncate_order_parsed(
        c::ExactScalar,
        wt::WeightTable,
        min_r::Union{Nothing, Rational{Int}},
        max_r::Union{Nothing, Rational{Int}},
    )::ExactScalar
    iszero(c) && return CNUM_ZERO
    t = coeff_tail(c)
    t isa Native && return in_order_window(0 // 1, min_r, max_r) ? c : CNUM_ZERO
    t isa Poly && return csr_truncate_weighted(t, wt, min_r, max_r)
    if t isa RatFunc
        ok, den_w = den_homogeneous_weight(t.den, wt)
        if ok
            nmin = min_r === nothing ? nothing : min_r + den_w
            nmax = max_r === nothing ? nothing : max_r + den_w
            kept = csr_truncate_weighted(t.num, wt, nmin, nmax)
            return iszero(kept) ? CNUM_ZERO : ratfunc_build(coeff_as_poly(kept), copy(t.den))
        end
    end
    throw(
        ArgumentError(
            "truncate_order requires a polynomial ExactScalar (or a RatFunc with homogeneous denominator in the weighted variables), got `$c`",
        ),
    )
end

@inline function for_truncated_term_pairs(
        emit::F,
        ::Type{E},
        a::Poly, sa::Vector{A},
        b::Poly, sb::Vector{B},
        wa::Vector{Rational{Int}},
        wb::Vector{Rational{Int}},
        max_w::Rational{Int},
    ) where {F, E <: ExactGaussian, A <: ExactGaussian, B <: ExactGaussian}
    ord_b = sortperm(wb)
    min_wb = @inbounds wb[ord_b[1]]
    na, nb = length(sa), length(sb)
    @inbounds for i in 1:na
        wai = wa[i]
        wai + min_wb > max_w && continue
        loa, hia = Int(a.offsets[i]), Int(a.offsets[i + 1]) - 1
        ua = as_tier(E, unpack_scalar(sa[i]))
        for jidx in 1:nb
            j = ord_b[jidx]
            wai + wb[j] > max_w && break
            sprod = normalize_scalar(scalar_mul(ua, as_tier(E, unpack_scalar(sb[j]))))
            iszero(sprod) && continue
            emit(sprod, loa, hia, Int(b.offsets[j]), Int(b.offsets[j + 1]) - 1)
        end
    end
    return nothing
end

function csr_mul_truncated_tier(
        ::Type{E},
        a::Poly, sa::Vector{A},
        b::Poly, sb::Vector{B},
        wa::Vector{Rational{Int}},
        wb::Vector{Rational{Int}},
        max_w::Rational{Int},
    )::ExactScalar where {E <: ExactGaussian, A <: ExactGaussian, B <: ExactGaussian}
    if !csr_has_phase_or_radical(a) && !csr_has_phase_or_radical(b)
        vars, flags, map_a, map_b = unify_vars(a.vars, a.var_flags, b.vars, b.var_flags)
        acc = Dict{CsrMonomialKey, Int}()
        keys_vec = CsrMonomialKey[]
        vals_vec = E[]
        for_truncated_term_pairs(E, a, sa, b, sb, wa, wb, max_w) do sprod, loa, hia, lob, hib
            ids, exps = csr_merge_mapped_factors(
                a.var_ids, a.exps, loa, hia, map_a,
                b.var_ids, b.exps, lob, hib, map_b,
            )
            push_csr_acc!(acc, keys_vec, vals_vec, CsrMonomialKey(ids, exps), pack_scalar(E, sprod))
        end
        return csr_finalize_sorted!(vars, flags, keys_vec, vals_vec)
    end
    builder = CSRBuilder{E}()
    for_truncated_term_pairs(E, a, sa, b, sb, wa, wb, max_w) do sprod, loa, hia, lob, hib
        syms, exps = concat_csr_factors(a, loa, hia, b, lob, hib)
        csr_builder_push_raw!(builder, sprod, syms, exps)
    end
    return csr_builder_finish!(builder)
end

function mul_truncated_parsed(
        a::ExactScalar, b::ExactScalar, wt::WeightTable, max_w::Rational{Int},
    )::ExactScalar
    (iszero(a) || iszero(b)) && return CNUM_ZERO
    ta, tb = coeff_tail(a), coeff_tail(b)
    if ta isa Native
        tb_tr = truncate_order_parsed(b, wt, nothing, max_w)
        return iszero(tb_tr) ? CNUM_ZERO : a * tb_tr
    elseif tb isa Native
        ta_tr = truncate_order_parsed(a, wt, nothing, max_w)
        return iszero(ta_tr) ? CNUM_ZERO : ta_tr * b
    end
    if (ta isa Poly || ta isa RatFunc) && (tb isa Poly || tb isa RatFunc)
        ok_a, den_wa = ta isa RatFunc ? den_homogeneous_weight(ta.den, wt) : (true, 0 // 1)
        ok_b, den_wb = tb isa RatFunc ? den_homogeneous_weight(tb.den, wt) : (true, 0 // 1)
        if ok_a && ok_b
            na_poly = ta isa RatFunc ? ta.num : (ta::Poly)
            nb_poly = tb isa RatFunc ? tb.num : (tb::Poly)
            prod_num = csr_tiered(
                csr_mul_truncated_tier, na_poly, nb_poly,
                csr_term_weights(na_poly, wt), csr_term_weights(nb_poly, wt),
                max_w + den_wa + den_wb,
            )
            iszero(prod_num) && return CNUM_ZERO
            (ta isa RatFunc || tb isa RatFunc) || return prod_num
            den = DenFactors()
            ta isa RatFunc && append!(den, ta.den)
            tb isa RatFunc && append!(den, tb.den)
            return ratfunc_build(coeff_as_poly(prod_num), den)
        end
    end
    return truncate_order_parsed(a * b, wt, nothing, max_w)
end

"""
    mul_truncated(a::ExactScalar, b::ExactScalar, weights, max_order) -> ExactScalar

Compute `truncate_order(a * b, weights; max = max_order)` while skipping over-order
monomial pairs before allocation.

# Examples

```jldoctest
julia> using ExactScalars: mul_truncated

julia> @variables g;

julia> p = ExactScalar(1 + g + g^2);

julia> mul_truncated(p, p, g, 2) == ExactScalar(1 + 2g + 3g^2)
true
```

See also [`truncate_order`](@ref), [`order_bounds`](@ref).
"""
mul_truncated(a::ExactScalar, b::ExactScalar, weights, max_order::Union{Integer, Rational})::ExactScalar =
    mul_truncated_parsed(a, b, parse_weights(weights), Rational{Int}(max_order))
