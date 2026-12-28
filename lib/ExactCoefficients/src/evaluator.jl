# Zero-JIT CSE-sharing staged numeric evaluator (`CoeffProgram` / `compile_eval`).
#
# Lowers a single `Coeff` or batch of `Coeff`s into a flat, immutable, concrete SSA tape
# that shares repeated variables, constants, radicals, phases, polynomial atoms, and
# `RatFunc` denominator factors across the entire batch. Generic over `Float64`,
# `ComplexF64`, `BigFloat`, `Complex{BigFloat}`, and AD dual numbers (`ForwardDiff.Dual`).

const OP_INPUT = UInt8(1)
const OP_CONST = UInt8(2)
const OP_RADICAL = UInt8(3)
const OP_ADD = UInt8(4)
const OP_SUB = UInt8(5)
const OP_MUL = UInt8(6)
const OP_DIV = UInt8(7)
const OP_NEG = UInt8(8)
const OP_POW_INT = UInt8(9)
const OP_POW_RAT = UInt8(10)
const OP_POW_GEN = UInt8(11)
const OP_EXPIM = UInt8(12)
const OP_CONJ = UInt8(13)
const OP_REAL = UInt8(14)
const OP_IMAG = UInt8(15)
const OP_ABS = UInt8(16)
const OP_ABS2 = UInt8(17)
const OP_COS = UInt8(18)
const OP_SIN = UInt8(19)
const OP_TAN = UInt8(20)
const OP_COSH = UInt8(21)
const OP_SINH = UInt8(22)
const OP_TANH = UInt8(23)
const OP_EXP = UInt8(24)
const OP_LOG = UInt8(25)
const OP_SQRT = UInt8(26)
const OP_CBRT = UInt8(27)
const OP_COMPLEX = UInt8(28)
const OP_PI = UInt8(29)
const OP_HYPOT = UInt8(30)

"""
    CoeffProgram

Compiled CSE-deduplicated bytecode program returned by [`compile_eval`](@ref).

Evaluates one or more [`Coeff`](@ref) values without JIT compilation over any numeric or AD
scalar type `T` (`Float64`, `ComplexF64`, `BigFloat`, `ForwardDiff.Dual`, etc.).

See also [`compile_eval`](@ref), [`eval_scratch`](@ref), [`evaluate`](@ref), [`evaluate!`](@ref).
"""
struct CoeffProgram
    ninputs::Int
    nregs::Int
    needs_complex::Bool
    vars::Vector{RawExpression}
    opcodes::Vector{UInt8}
    arg1::Vector{Int32}
    arg2::Vector{Int32}
    consts::Vector{Coeff}
    consts_f64::Vector{ComplexF64}
    rad_primes::Vector{RadicalPrime}
    rat_exps::Vector{Rational{Int}}
    outputs::Vector{Int32}
end

struct ProgramBuilder
    vars::Vector{RawExpression}
    input_map::Dict{RawExpression, Int32}
    opcodes::Vector{UInt8}
    arg1::Vector{Int32}
    arg2::Vector{Int32}
    consts::Vector{Coeff}
    consts_f64::Vector{ComplexF64}
    const_map::Dict{Coeff, Int32}
    rad_primes::Vector{RadicalPrime}
    rad_map::Dict{RadicalPrime, Int32}
    rat_exps::Vector{Rational{Int}}
    rat_map::Dict{Rational{Int}, Int32}
    cse::Dict{Tuple{UInt8, Int32, Int32}, Int32}
    raw_cache::Dict{RawExpression, Int32}
    poly_cache::Dict{Poly, Int32}
    coeff_cache::Dict{Coeff, Int32}
end

function ProgramBuilder(vars::Vector{RawExpression})
    n = length(vars)
    input_map = Dict{RawExpression, Int32}()
    opcodes = Vector{UInt8}(undef, n)
    arg1 = Vector{Int32}(undef, n)
    arg2 = Vector{Int32}(undef, n)
    @inbounds for i in 1:n
        v = vars[i]
        haskey(input_map, v) && throw(ArgumentError("duplicate input variable `$v` in `compile_eval`"))
        input_map[v] = Int32(i)
        opcodes[i] = OP_INPUT
        arg1[i] = Int32(i)
        arg2[i] = Int32(0)
    end
    return ProgramBuilder(
        vars,
        input_map,
        opcodes,
        arg1,
        arg2,
        Coeff[],
        ComplexF64[],
        Dict{Coeff, Int32}(),
        RadicalPrime[],
        Dict{RadicalPrime, Int32}(),
        Rational{Int}[],
        Dict{Rational{Int}, Int32}(),
        Dict{Tuple{UInt8, Int32, Int32}, Int32}(),
        Dict{RawExpression, Int32}(),
        Dict{Poly, Int32}(),
        Dict{Coeff, Int32}(),
    )
end

function emit_op!(b::ProgramBuilder, op::UInt8, a1::Int32, a2::Int32)::Int32
    if op == OP_ADD || op == OP_MUL
        a1 > a2 && ((a1, a2) = (a2, a1))
    end
    key = (op, a1, a2)
    existing = get(b.cse, key, Int32(0))
    existing != Int32(0) && return existing
    push!(b.opcodes, op)
    push!(b.arg1, a1)
    push!(b.arg2, a2)
    reg = Int32(length(b.opcodes))
    b.cse[key] = reg
    return reg
end

function intern_const!(b::ProgramBuilder, c::Coeff)::Int32
    idx = get(b.const_map, c, Int32(0))
    if idx == Int32(0)
        push!(b.consts, c)
        push!(b.consts_f64, evaluate(ComplexF64, c))
        idx = Int32(length(b.consts))
        b.const_map[c] = idx
    end
    return emit_op!(b, OP_CONST, idx, Int32(0))
end

function intern_rat!(b::ProgramBuilder, r::Rational{Int})::Int32
    idx = get(b.rat_map, r, Int32(0))
    if idx == Int32(0)
        push!(b.rat_exps, r)
        idx = Int32(length(b.rat_exps))
        b.rat_map[r] = idx
    end
    return idx
end

function intern_radical!(b::ProgramBuilder, p::RadicalPrime, e::Rational{Int})::Int32
    pidx = get(b.rad_map, p, Int32(0))
    if pidx == Int32(0)
        push!(b.rad_primes, p)
        pidx = Int32(length(b.rad_primes))
        b.rad_map[p] = pidx
    end
    eidx = intern_rat!(b, e)
    return emit_op!(b, OP_RADICAL, pidx, eidx)
end

function emit_pow_rat!(b::ProgramBuilder, reg::Int32, e::Rational{Int})::Int32
    isone(e) && return reg
    iszero(e) && return intern_const!(b, CNUM_ONE)
    if isone(denominator(e))
        n = numerator(e)
        n == 1 && return reg
        n == 2 && return emit_op!(b, OP_MUL, reg, reg)
        if typemin(Int32) <= n <= typemax(Int32)
            return emit_op!(b, OP_POW_INT, reg, Int32(n))
        end
        return emit_op!(b, OP_POW_RAT, reg, intern_rat!(b, e))
    end
    e == 1 // 2 && return emit_op!(b, OP_SQRT, reg, Int32(0))
    return emit_op!(b, OP_POW_RAT, reg, intern_rat!(b, e))
end

function compile_raw!(b::ProgramBuilder, x::RawExpression)::Int32
    reg_in = get(b.input_map, x, Int32(0))
    reg_in != Int32(0) && return reg_in
    cached = get(b.raw_cache, x, Int32(0))
    cached != Int32(0) && return cached
    reg = compile_raw_uncached!(b, x)
    b.raw_cache[x] = reg
    return reg
end

function compile_raw_uncached!(b::ProgramBuilder, x::RawExpression)::Int32
    if is_pi_atom(x)
        return emit_op!(b, OP_PI, Int32(0), Int32(0))
    elseif is_imaginary_unit(x)
        return intern_const!(b, CNUM_IM)
    elseif SymbolicUtils.isconst(x)
        return intern_const!(b, const_coeff(x))
    elseif SymbolicUtils.issym(x)
        throw(ArgumentError("unbound symbolic variable `$x` in `compile_eval`"))
    end
    SymbolicUtils.iscall(x) || throw(ArgumentError("cannot compile `$x` in `compile_eval`"))
    op = SymbolicUtils.operation(x)
    args = SymbolicUtils.arguments(x)
    if op === (+)
        acc = compile_raw!(b, args[1])
        for i in 2:length(args)
            acc = emit_op!(b, OP_ADD, acc, compile_raw!(b, args[i]))
        end
        return acc
    elseif op === (*)
        acc = compile_raw!(b, args[1])
        for i in 2:length(args)
            acc = emit_op!(b, OP_MUL, acc, compile_raw!(b, args[i]))
        end
        return acc
    elseif op === (-)
        length(args) == 1 && return emit_op!(b, OP_NEG, compile_raw!(b, args[1]), Int32(0))
        return emit_op!(b, OP_SUB, compile_raw!(b, args[1]), compile_raw!(b, args[2]))
    elseif op === (/) && length(args) == 2
        return emit_op!(b, OP_DIV, compile_raw!(b, args[1]), compile_raw!(b, args[2]))
    elseif op === (^) && length(args) == 2
        base = compile_raw!(b, args[1])
        if is_const_int(args[2])
            return emit_pow_rat!(b, base, Rational{Int}(const_int(args[2])))
        elseif is_rational_exponent(args[2])
            return emit_pow_rat!(b, base, rational_exponent(args[2]))
        end
        return emit_op!(b, OP_POW_GEN, base, compile_raw!(b, args[2]))
    elseif op === complex && length(args) == 2
        return emit_op!(b, OP_COMPLEX, compile_raw!(b, args[1]), compile_raw!(b, args[2]))
    elseif op === hypot && length(args) == 2
        return emit_op!(b, OP_HYPOT, compile_raw!(b, args[1]), compile_raw!(b, args[2]))
    elseif length(args) == 1
        a = compile_raw!(b, only(args))
        op === identity && return a
        op === expim && return emit_op!(b, OP_EXPIM, a, Int32(0))
        op === cis && return emit_op!(b, OP_EXPIM, a, Int32(0))
        op === conj && return emit_op!(b, OP_CONJ, a, Int32(0))
        op === real && return emit_op!(b, OP_REAL, a, Int32(0))
        op === imag && return emit_op!(b, OP_IMAG, a, Int32(0))
        op === abs && return emit_op!(b, OP_ABS, a, Int32(0))
        op === abs2 && return emit_op!(b, OP_ABS2, a, Int32(0))
        op === cos && return emit_op!(b, OP_COS, a, Int32(0))
        op === sin && return emit_op!(b, OP_SIN, a, Int32(0))
        op === tan && return emit_op!(b, OP_TAN, a, Int32(0))
        op === cosh && return emit_op!(b, OP_COSH, a, Int32(0))
        op === sinh && return emit_op!(b, OP_SINH, a, Int32(0))
        op === tanh && return emit_op!(b, OP_TANH, a, Int32(0))
        op === exp && return emit_op!(b, OP_EXP, a, Int32(0))
        op === log && return emit_op!(b, OP_LOG, a, Int32(0))
        op === sqrt && return emit_op!(b, OP_SQRT, a, Int32(0))
        op === cbrt && return emit_op!(b, OP_CBRT, a, Int32(0))
    end
    throw(ArgumentError("unsupported operation `$op` in `compile_eval` for `$x`"))
end

function compile_poly_typed!(
        b::ProgramBuilder, p::Poly, scalars::Vector{E},
    )::Int32 where {E <: ExactScalar}
    n = length(scalars)
    n == 0 && return intern_const!(b, CNUM_ZERO)
    # Compile each unique non-radical atom once and cache its register.
    nv = length(p.vars)
    var_regs = Vector{Int32}(undef, nv)
    @inbounds for j in 1:nv
        if iszero(p.var_flags[j] & VAR_RADICAL)
            var_regs[j] = compile_raw!(b, p.vars[j])
        else
            var_regs[j] = Int32(0)
        end
    end
    acc = Int32(0)
    @inbounds for i in 1:n
        sc = scalar_coeff(unpack_scalar(scalars[i]))
        lo = Int(p.offsets[i])
        hi = Int(p.offsets[i + 1]) - 1
        term_reg = Int32(0)
        if lo <= hi
            for k in lo:hi
                vid = Int(p.var_ids[k])
                e = p.exps[k]
                fac = if !iszero(p.var_flags[vid] & VAR_RADICAL)
                    intern_radical!(b, p.vars[vid].val::RadicalPrime, e)
                else
                    emit_pow_rat!(b, var_regs[vid], e)
                end
                term_reg = term_reg == Int32(0) ? fac : emit_op!(b, OP_MUL, term_reg, fac)
            end
            if !isone(sc)
                if isequal(sc, -CNUM_ONE)
                    term_reg = emit_op!(b, OP_NEG, term_reg, Int32(0))
                else
                    sreg = intern_const!(b, sc)
                    term_reg = emit_op!(b, OP_MUL, sreg, term_reg)
                end
            end
        else
            term_reg = intern_const!(b, sc)
        end
        acc = acc == Int32(0) ? term_reg : emit_op!(b, OP_ADD, acc, term_reg)
    end
    return acc
end

function compile_poly!(b::ProgramBuilder, p::Poly)::Int32
    cached = get(b.poly_cache, p, Int32(0))
    cached != Int32(0) && return cached
    reg = compile_poly_typed!(b, p, p.scalars)
    b.poly_cache[p] = reg
    return reg
end

function compile_coeff!(b::ProgramBuilder, c::Coeff)::Int32
    cached = get(b.coeff_cache, c, Int32(0))
    cached != Int32(0) && return cached
    t = coeff_tail(c)
    reg = if t isa Native
        intern_const!(b, c)
    elseif t isa Poly
        compile_poly!(b, t)
    elseif t isa RatFunc
        nreg = compile_poly!(b, t.num)
        dreg = Int32(0)
        for (f, e) in t.den
            freg = compile_poly!(b, f)
            fpow = emit_pow_rat!(b, freg, Rational{Int}(e))
            dreg = dreg == Int32(0) ? fpow : emit_op!(b, OP_MUL, dreg, fpow)
        end
        dreg == Int32(0) ? nreg : emit_op!(b, OP_DIV, nreg, dreg)
    else
        compile_raw!(b, (t::RawSymbolicCoeff).expr)
    end
    b.coeff_cache[c] = reg
    return reg
end

function program_needs_complex(opcodes::Vector{UInt8}, consts::Vector{Coeff})::Bool
    @inbounds for op in opcodes
        (op == OP_EXPIM || op == OP_COMPLEX || op == OP_CONJ || op == OP_IMAG) && return true
    end
    @inbounds for c in consts
        cnum_is_real(c) || return true
    end
    return false
end

"""
    compile_eval(coeffs::AbstractVector{Coeff}, vars::AbstractVector) -> CoeffProgram
    compile_eval(c::Coeff, vars::AbstractVector) -> CoeffProgram

Compile one or more [`Coeff`](@ref) expressions in symbolic variables `vars` into a
zero-JIT, CSE-deduplicated [`CoeffProgram`](@ref). Repeated variables, constants,
radicals, phases, polynomial subexpressions, and rational denominator factors are shared
across the batch.

# Examples

```jldoctest
julia> using ExactCoefficients: compile_eval, evaluate

julia> @variables g Δ;

julia> prog = compile_eval([Coeff(g / Δ), Coeff(g^2 / Δ)], [g, Δ]);

julia> evaluate(Float64, prog, (0.5, 2.0))
2-element Vector{Float64}:
 0.25
 0.125
```

See also [`CoeffProgram`](@ref), [`eval_scratch`](@ref), [`evaluate`](@ref), [`evaluate!`](@ref), [`evaluate_scalar`](@ref).
"""
function compile_eval(coeffs::AbstractVector{Coeff}, vars::AbstractVector)::CoeffProgram
    raw_vars = RawExpression[unwrap_var_atom(v) for v in vars]
    b = ProgramBuilder(raw_vars)
    outputs = Vector{Int32}(undef, length(coeffs))
    @inbounds for i in eachindex(coeffs)
        outputs[i] = compile_coeff!(b, coeffs[i])
    end
    needs_c = program_needs_complex(b.opcodes, b.consts)
    return CoeffProgram(
        length(raw_vars),
        length(b.opcodes),
        needs_c,
        b.vars,
        b.opcodes,
        b.arg1,
        b.arg2,
        b.consts,
        b.consts_f64,
        b.rad_primes,
        b.rat_exps,
        outputs,
    )
end

compile_eval(c::Coeff, vars::AbstractVector)::CoeffProgram =
    compile_eval(Coeff[c], vars)

"""
    eval_scratch(::Type{T}, prog::CoeffProgram) -> Vector{T}

Allocate a reusable register buffer of element type `T` sized for `prog`, enabling
zero-allocation evaluation with [`evaluate!`](@ref) and [`evaluate_scalar`](@ref).

See also [`compile_eval`](@ref), [`evaluate!`](@ref), [`evaluate_scalar`](@ref).
"""
eval_scratch(::Type{T}, prog::CoeffProgram) where {T <: Number} = Vector{T}(undef, prog.nregs)

@inline eval_const_slot(::Type{ComplexF64}, prog::CoeffProgram, idx::Int32)::ComplexF64 =
    @inbounds prog.consts_f64[idx]
@inline function eval_const_slot(::Type{T}, prog::CoeffProgram, idx::Int32)::T where {T <: Number}
    return @inbounds scalar_to_target(T, constant_coeff_scalar(prog.consts[idx]))
end

@inline function eval_expim_target(::Type{T}, x::T)::T where {T <: Number}
    s, c = sincos(real(x))
    if T <: Real
        iszero(s) || throw(InexactError(:evaluate, T, complex(c, s)))
        return convert(T, c)
    end
    ix = imag(x)
    if iszero(ix)
        return convert(T, complex(c, s))
    end
    scale = exp(-ix)
    return convert(T, complex(scale * c, scale * s))
end

@inline function eval_complex_target(::Type{T}, x::T, y::T)::T where {T <: Number}
    if T <: Real
        iszero(y) || throw(InexactError(:evaluate, T, complex(x, y)))
        return convert(T, x)
    end
    return convert(T, x + im * y)
end

@inline function eval_cbrt_target(::Type{T}, x::T)::T where {T <: Number}
    T <: Real && return cbrt(x)
    iszero(imag(x)) && return convert(T, cbrt(real(x)))
    return x^exact_real_to(real_base_type(T), 1, 3)
end

@inline function narrow_complex_output(::Type{T}, z::Complex{T})::T where {T <: Real}
    iszero(imag(z)) || throw(InexactError(:evaluate, T, z))
    return real(z)
end

function run_tape!(
        regs::AbstractVector{T}, prog::CoeffProgram, vals,
    ) where {T <: Number}
    opcodes = prog.opcodes
    arg1 = prog.arg1
    arg2 = prog.arg2
    n = prog.nregs
    @inbounds for i in 1:n
        op = opcodes[i]
        a1 = arg1[i]
        a2 = arg2[i]
        regs[i] = if op == OP_INPUT
            convert(T, vals[a1])
        elseif op == OP_CONST
            eval_const_slot(T, prog, a1)
        elseif op == OP_RADICAL
            eval_radical_power(T, prog.rad_primes[a1], prog.rat_exps[a2])
        elseif op == OP_ADD
            regs[a1] + regs[a2]
        elseif op == OP_SUB
            regs[a1] - regs[a2]
        elseif op == OP_MUL
            regs[a1] * regs[a2]
        elseif op == OP_DIV
            regs[a1] / regs[a2]
        elseif op == OP_NEG
            -regs[a1]
        elseif op == OP_POW_INT
            regs[a1]^Int(a2)
        elseif op == OP_POW_RAT
            eval_power_in_target(T, regs[a1], prog.rat_exps[a2])
        elseif op == OP_POW_GEN
            regs[a1]^regs[a2]
        elseif op == OP_EXPIM
            eval_expim_target(T, regs[a1])
        elseif op == OP_CONJ
            conj(regs[a1])
        elseif op == OP_REAL
            convert(T, real(regs[a1]))
        elseif op == OP_IMAG
            convert(T, imag(regs[a1]))
        elseif op == OP_ABS
            convert(T, abs(regs[a1]))
        elseif op == OP_ABS2
            convert(T, abs2(regs[a1]))
        elseif op == OP_COS
            cos(regs[a1])
        elseif op == OP_SIN
            sin(regs[a1])
        elseif op == OP_TAN
            tan(regs[a1])
        elseif op == OP_COSH
            cosh(regs[a1])
        elseif op == OP_SINH
            sinh(regs[a1])
        elseif op == OP_TANH
            tanh(regs[a1])
        elseif op == OP_EXP
            exp(regs[a1])
        elseif op == OP_LOG
            log(regs[a1])
        elseif op == OP_SQRT
            sqrt(regs[a1])
        elseif op == OP_CBRT
            eval_cbrt_target(T, regs[a1])
        elseif op == OP_COMPLEX
            eval_complex_target(T, regs[a1], regs[a2])
        elseif op == OP_PI
            convert(T, convert(real_base_type(T), pi))
        elseif op == OP_HYPOT
            convert(T, hypot(regs[a1], regs[a2]))
        else
            throw(ArgumentError("invalid CoeffProgram opcode $op"))
        end
    end
    return regs
end

"""
    evaluate!(out::AbstractVector{T}, scratch::AbstractVector{T}, prog::CoeffProgram, vals) -> out
    evaluate!(out::AbstractVector{T}, prog::CoeffProgram, vals) -> out

Evaluate `prog` at input values `vals` (an `AbstractVector` or `Tuple` of length
`prog.ninputs`) and store the results in `out`. Providing a preallocated `scratch` vector
from [`eval_scratch`](@ref) executes with zero allocations.

# Examples

```jldoctest
julia> using ExactCoefficients: compile_eval, eval_scratch, evaluate!

julia> @variables g Δ;

julia> prog = compile_eval([Coeff(g / Δ), Coeff(g^2 / Δ)], [g, Δ]);

julia> out = Vector{Float64}(undef, 2); scratch = eval_scratch(Float64, prog);

julia> evaluate!(out, scratch, prog, (0.5, 2.0))
2-element Vector{Float64}:
 0.25
 0.125
```

See also [`compile_eval`](@ref), [`eval_scratch`](@ref), [`evaluate`](@ref), [`evaluate_scalar`](@ref).
"""
function evaluate!(
        out::AbstractVector{T},
        scratch::AbstractVector{T},
        prog::CoeffProgram,
        vals,
    ) where {T <: Number}
    length(vals) == prog.ninputs || throw(
        DimensionMismatch("expected $(prog.ninputs) inputs, got $(length(vals))"),
    )
    length(out) == length(prog.outputs) || throw(
        DimensionMismatch("expected output vector of length $(length(prog.outputs)), got $(length(out))"),
    )
    length(scratch) >= prog.nregs || throw(
        DimensionMismatch("scratch buffer length $(length(scratch)) < required $(prog.nregs)"),
    )
    if T <: Real && prog.needs_complex
        cscratch = eval_scratch(Complex{T}, prog)
        return evaluate!(out, cscratch, prog, vals)
    end
    run_tape!(scratch, prog, vals)
    outs = prog.outputs
    @inbounds for i in eachindex(outs)
        out[i] = scratch[outs[i]]
    end
    return out
end

function evaluate!(
        out::AbstractVector{T},
        scratch::AbstractVector{Complex{T}},
        prog::CoeffProgram,
        vals,
    ) where {T <: Real}
    length(vals) == prog.ninputs || throw(
        DimensionMismatch("expected $(prog.ninputs) inputs, got $(length(vals))"),
    )
    length(out) == length(prog.outputs) || throw(
        DimensionMismatch("expected output vector of length $(length(prog.outputs)), got $(length(out))"),
    )
    length(scratch) >= prog.nregs || throw(
        DimensionMismatch("scratch buffer length $(length(scratch)) < required $(prog.nregs)"),
    )
    run_tape!(scratch, prog, vals)
    outs = prog.outputs
    @inbounds for i in eachindex(outs)
        out[i] = narrow_complex_output(T, scratch[outs[i]])
    end
    return out
end

function evaluate!(
        out::AbstractVector{T}, prog::CoeffProgram, vals,
    ) where {T <: Number}
    if T <: Real && prog.needs_complex
        return evaluate!(out, eval_scratch(Complex{T}, prog), prog, vals)
    end
    return evaluate!(out, eval_scratch(T, prog), prog, vals)
end

function evaluate(::Type{T}, prog::CoeffProgram, vals)::Vector{T} where {T <: Number}
    out = Vector{T}(undef, length(prog.outputs))
    return evaluate!(out, prog, vals)
end

"""
    evaluate_scalar(::Type{T}, prog::CoeffProgram, vals) -> T
    evaluate_scalar(scratch::AbstractVector{T}, prog::CoeffProgram, vals) -> T

Evaluate a single-output [`CoeffProgram`](@ref) at `vals` in numeric type `T`. Passing a
preallocated `scratch` vector from [`eval_scratch`](@ref) executes with zero allocations.

# Examples

```jldoctest
julia> using ExactCoefficients: compile_eval, eval_scratch, evaluate_scalar

julia> @variables ω t;

julia> prog = compile_eval(expim(ω * t), [ω, t]);

julia> scratch = eval_scratch(ComplexF64, prog);

julia> evaluate_scalar(scratch, prog, (2.0, 0.5)) ≈ cis(1.0)
true
```

See also [`compile_eval`](@ref), [`eval_scratch`](@ref), [`evaluate`](@ref), [`evaluate!`](@ref).
"""
function evaluate_scalar(::Type{T}, prog::CoeffProgram, vals)::T where {T <: Number}
    length(prog.outputs) == 1 || throw(
        ArgumentError("evaluate_scalar requires a 1-output CoeffProgram, got $(length(prog.outputs))"),
    )
    length(vals) == prog.ninputs || throw(
        DimensionMismatch("expected $(prog.ninputs) inputs, got $(length(vals))"),
    )
    if T <: Real && prog.needs_complex
        cscratch = eval_scratch(Complex{T}, prog)
        run_tape!(cscratch, prog, vals)
        return narrow_complex_output(T, @inbounds cscratch[prog.outputs[1]])
    end
    scratch = eval_scratch(T, prog)
    run_tape!(scratch, prog, vals)
    return @inbounds scratch[prog.outputs[1]]
end

function evaluate_scalar(
        scratch::AbstractVector{T}, prog::CoeffProgram, vals,
    )::T where {T <: Number}
    length(prog.outputs) == 1 || throw(
        ArgumentError("evaluate_scalar requires a 1-output CoeffProgram, got $(length(prog.outputs))"),
    )
    length(vals) == prog.ninputs || throw(
        DimensionMismatch("expected $(prog.ninputs) inputs, got $(length(vals))"),
    )
    if T <: Real && prog.needs_complex
        return evaluate_scalar(T, prog, vals)
    end
    run_tape!(scratch, prog, vals)
    return @inbounds scratch[prog.outputs[1]]
end

function (prog::CoeffProgram)(vals::AbstractVector{T}) where {T <: Number}
    return evaluate(T, prog, vals)
end

function (prog::CoeffProgram)(v1::Number, vs::Number...)
    T = float(promote_type(typeof(v1), map(typeof, vs)...))
    return evaluate(T, prog, (v1, vs...))
end

function (prog::CoeffProgram)()
    return evaluate(ComplexF64, prog, ())
end
