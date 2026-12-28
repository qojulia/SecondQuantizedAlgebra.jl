# Unified AD-safe direct numeric evaluator and zero-JIT CSE bytecode evaluator (`EvalProgram`).
#
# Both direct evaluation (`evaluate`) and staged tape execution (`compile_eval` / `run_tape!`)
# share a single set of elementary scalar kernels and opcode tables. Generic over `Float64`,
# `ComplexF64`, `BigFloat`, `Complex{BigFloat}`, and AD dual numbers (`ForwardDiff.Dual`).

const OP_INPUT = UInt8(1)
const OP_CONST = UInt8(2)
const OP_RADICAL = UInt8(3)
const OP_PI = UInt8(4)
const OP_POW_INT = UInt8(5)
const OP_POW_RAT = UInt8(6)
# Binary opcodes (contiguous range OP_ADD..OP_HYPOT)
const OP_ADD = UInt8(7)
const OP_SUB = UInt8(8)
const OP_MUL = UInt8(9)
const OP_DIV = UInt8(10)
const OP_POW_GEN = UInt8(11)
const OP_COMPLEX = UInt8(12)
const OP_HYPOT = UInt8(13)
# Unary opcodes (contiguous range OP_NEG..OP_CBRT)
const OP_NEG = UInt8(14)
const OP_EXPIM = UInt8(15)
const OP_CONJ = UInt8(16)
const OP_REAL = UInt8(17)
const OP_IMAG = UInt8(18)
const OP_ABS = UInt8(19)
const OP_ABS2 = UInt8(20)
const OP_COS = UInt8(21)
const OP_SIN = UInt8(22)
const OP_TAN = UInt8(23)
const OP_COSH = UInt8(24)
const OP_SINH = UInt8(25)
const OP_TANH = UInt8(26)
const OP_EXP = UInt8(27)
const OP_LOG = UInt8(28)
const OP_SQRT = UInt8(29)
const OP_CBRT = UInt8(30)

#########################
#  Shared Elementary Scalar Kernels
#########################

@inline real_base_type(::Type{R}) where {R <: Real} = R
@inline real_base_type(::Type{Complex{R}}) where {R <: Real} = R

@inline exact_real_to(::Type{R}, num::Integer, den::Integer) where {R <: Base.IEEEFloat} =
    R(num // den)
@inline exact_real_to(::Type{R}, num::Integer, den::Integer) where {R <: Real} =
    convert(R, num) / convert(R, den)

@inline function narrow_complex(::Type{R}, z::Complex)::R where {R <: Real}
    iszero(imag(z)) || throw(InexactError(:evaluate, R, z))
    return convert(R, real(z))
end

@inline function eval_gaussian(::Type{R}, z::GaussianRational)::R where {R <: Real}
    iszero(z.im) || throw(InexactError(:evaluate, R, z))
    return exact_real_to(R, z.re, z.den)
end
@inline eval_gaussian(::Type{Complex{R}}, z::GaussianRational) where {R <: Real} =
    Complex{R}(exact_real_to(R, z.re, z.den), exact_real_to(R, z.im, z.den))

@inline scalar_to_target(::Type{R}, z::ComplexF64) where {R <: Real} = narrow_complex(R, z)
@inline scalar_to_target(::Type{Complex{R}}, z::ComplexF64) where {R <: Real} =
    Complex{R}(convert(R, real(z)), convert(R, imag(z)))
@inline scalar_to_target(::Type{T}, z::GaussianRational) where {T <: Number} =
    eval_gaussian(T, z)

function eval_const_to(::Type{T}, v)::T where {T <: Number}
    R = real_base_type(T)
    v isa Rational && return convert(T, exact_real_to(R, numerator(v), denominator(v)))
    if v isa Complex{<:Rational}
        re = exact_real_to(R, numerator(real(v)), denominator(real(v)))
        im_ = exact_real_to(R, numerator(imag(v)), denominator(imag(v)))
        T <: Real && !iszero(im_) && throw(InexactError(:evaluate, T, v))
        return T <: Real ? convert(T, re) : Complex{R}(re, im_)
    end
    v isa Complex && T <: Real && return narrow_complex(T, v)
    v isa Irrational && return convert(T, convert(R, v))
    return convert(T, v)
end

@inline function eval_pow_rational(::Type{T}, base::T, e::Rational{Int})::T where {T <: Number}
    isone(denominator(e)) && return base^Int(numerator(e))
    e == 1 // 2 && return sqrt(base)
    e == -1 // 2 && return inv(sqrt(base))
    T <: Real && e == 1 // 3 && return cbrt(base)
    return base^exact_real_to(real_base_type(T), numerator(e), denominator(e))
end

@inline function eval_radical_factor(::Type{T}, p::RadicalPrime, e::Rational{Int})::T where {T <: Number}
    R = real_base_type(T)
    return convert(T, eval_pow_rational(R, convert(R, p), e))
end

@inline function eval_phase_target(::Type{T}, x::T)::T where {T <: Number}
    s, c = sincos(real(x))
    if T <: Real
        iszero(s) || throw(InexactError(:evaluate, T, complex(c, s)))
        return convert(T, c)
    end
    ix = imag(x)
    iszero(ix) && return convert(T, complex(c, s))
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

@inline function binary_opcode(@nospecialize(op))::UInt8
    op === (-) && return OP_SUB
    op === (/) && return OP_DIV
    op === complex && return OP_COMPLEX
    op === hypot && return OP_HYPOT
    return UInt8(0)
end

@inline function unary_opcode(@nospecialize(op))::UInt8
    (op === expim || op === cis) && return OP_EXPIM
    op === conj && return OP_CONJ
    op === real && return OP_REAL
    op === imag && return OP_IMAG
    op === abs && return OP_ABS
    op === abs2 && return OP_ABS2
    op === cos && return OP_COS
    op === sin && return OP_SIN
    op === tan && return OP_TAN
    op === cosh && return OP_COSH
    op === sinh && return OP_SINH
    op === tanh && return OP_TANH
    op === exp && return OP_EXP
    op === log && return OP_LOG
    op === sqrt && return OP_SQRT
    op === cbrt && return OP_CBRT
    return UInt8(0)
end

@inline function eval_binary_op(::Type{T}, op::UInt8, x::T, y::T)::T where {T <: Number}
    op == OP_ADD && return x + y
    op == OP_SUB && return x - y
    op == OP_MUL && return x * y
    op == OP_DIV && return x / y
    op == OP_POW_GEN && return x^y
    op == OP_COMPLEX && return eval_complex_target(T, x, y)
    op == OP_HYPOT && return convert(T, hypot(x, y))
    throw(ArgumentError("invalid binary EvalProgram opcode $op"))
end

@inline function eval_unary_op(::Type{T}, op::UInt8, x::T)::T where {T <: Number}
    op == OP_NEG && return -x
    op == OP_EXPIM && return eval_phase_target(T, x)
    op == OP_CONJ && return conj(x)
    op == OP_REAL && return convert(T, real(x))
    op == OP_IMAG && return convert(T, imag(x))
    op == OP_ABS && return convert(T, abs(x))
    op == OP_ABS2 && return convert(T, abs2(x))
    op == OP_COS && return cos(x)
    op == OP_SIN && return sin(x)
    op == OP_TAN && return tan(x)
    op == OP_COSH && return cosh(x)
    op == OP_SINH && return sinh(x)
    op == OP_TANH && return tanh(x)
    op == OP_EXP && return exp(x)
    op == OP_LOG && return log(x)
    op == OP_SQRT && return sqrt(x)
    op == OP_CBRT && return eval_cbrt_target(T, x)
    throw(ArgumentError("invalid unary EvalProgram opcode $op"))
end

#########################
#  Direct AD-Safe Numeric Evaluation (`evaluate`)
#########################

struct NoEvalEnv end
const NO_EVAL_ENV = NoEvalEnv()

@inline eval_env_lookup(::Type{T}, ::NoEvalEnv, ::RawExpression) where {T <: Number} =
    (false, zero(T))

function eval_env_lookup(::Type{T}, env::AbstractDict, sym::RawExpression)::Tuple{Bool, T} where {T <: Number}
    haskey(env, sym) && return (true, convert(T, env[sym]))
    n = Num(sym)
    haskey(env, n) && return (true, convert(T, env[n]))
    if SymbolicUtils.issym(sym)
        sname = nameof(sym)
        haskey(env, sname) && return (true, convert(T, env[sname]))
    end
    return (false, zero(T))
end

function eval_raw(::Type{T}, x::RawExpression, env::E)::T where {T <: Number, E}
    found, val = eval_env_lookup(T, env, x)
    found && return val
    if is_imaginary_unit(x)
        T <: Real && throw(InexactError(:evaluate, T, im))
        return convert(T, im)
    elseif SymbolicUtils.isconst(x)
        return with_const(v -> eval_const_to(T, v), x)
    elseif SymbolicUtils.issym(x)
        env isa NoEvalEnv && throw(
            ArgumentError(
                "cannot lower symbolic variable `$x` in `evaluate` without an `env` dictionary",
            ),
        )
        throw(KeyError(x))
    end
    SymbolicUtils.iscall(x) || throw(ArgumentError("cannot evaluate `$x` in `evaluate`"))
    op = SymbolicUtils.operation(x)
    args = SymbolicUtils.arguments(x)
    if op === (+)
        acc = zero(T)
        for a in args
            acc += eval_raw(T, a, env)
        end
        return acc
    elseif op === (*)
        acc = one(T)
        for a in args
            acc *= eval_raw(T, a, env)
        end
        return acc
    elseif op === (-) && length(args) == 1
        return -eval_raw(T, args[1], env)
    elseif op === (^) && length(args) == 2
        base = eval_raw(T, args[1], env)
        is_const_int(args[2]) && return base^const_int(args[2])
        is_rational_exponent(args[2]) && return eval_pow_rational(T, base, rational_exponent(args[2]))
        return base^eval_raw(T, args[2], env)
    elseif length(args) == 2
        bcode = binary_opcode(op)
        bcode != UInt8(0) && return eval_binary_op(T, bcode, eval_raw(T, args[1], env), eval_raw(T, args[2], env))
    elseif length(args) == 1
        arg = only(args)
        op === identity && return eval_raw(T, arg, env)
        ucode = unary_opcode(op)
        if ucode != UInt8(0)
            if ucode == OP_REAL || ucode == OP_IMAG || ucode == OP_ABS || ucode == OP_ABS2
                z = eval_raw(Complex{real_base_type(T)}, arg, env)
                ucode == OP_REAL && return convert(T, real(z))
                ucode == OP_IMAG && return convert(T, imag(z))
                ucode == OP_ABS && return convert(T, abs(z))
                return convert(T, abs2(z))
            end
            return eval_unary_op(T, ucode, eval_raw(T, arg, env))
        end
    end
    throw(ArgumentError("unsupported operation `$op` in `evaluate` for `$x`"))
end

function eval_csr_poly_typed(
        ::Type{T}, p::Poly, scalars::Vector{S}, env::E,
    )::T where {T <: Number, S <: ExactGaussian, E}
    nv = length(p.vars)
    var_vals = Vector{T}(undef, nv)
    @inbounds for v in 1:nv
        iszero(p.var_flags[v] & VAR_RADICAL) || continue
        var_vals[v] = eval_raw(T, p.vars[v], env)
    end
    acc = zero(T)
    offsets = p.offsets
    var_ids = p.var_ids
    exps = p.exps
    @inbounds for i in eachindex(scalars)
        term = scalar_to_target(T, unpack_scalar(scalars[i]))
        for k in Int(offsets[i]):(Int(offsets[i + 1]) - 1)
            vid = var_ids[k]
            e = exps[k]
            term *= if !iszero(p.var_flags[vid] & VAR_RADICAL)
                eval_radical_factor(T, p.vars[vid].val::RadicalPrime, e)
            else
                eval_pow_rational(T, var_vals[vid], e)
            end
        end
        acc += term
    end
    return acc
end

@inline eval_csr_poly(::Type{T}, p::Poly, env::E) where {T <: Number, E} =
    eval_csr_poly_typed(T, p, p.scalars, env)

function eval_ratfunc(::Type{T}, r::RatFunc, env::E)::T where {T <: Number, E}
    return eval_csr_poly(T, r.num, env) / den_fold(f -> eval_csr_poly(T, f, env), one(T), r.den)
end

function evaluate_coeff(::Type{T}, c::ExactScalar, env::E)::T where {T <: Number, E}
    t = coeff_tail(c)
    t isa Native && return scalar_to_target(T, native_scalar(c))
    t isa Poly && return eval_csr_poly(T, t, env)
    t isa RatFunc && return eval_ratfunc(T, t, env)
    return eval_raw(T, (t::RawSymbolicCoeff).expr, env)
end

"""
    evaluate(::Type{T}, x[, env]) -> T
    evaluate(::Type{T}, prog::EvalProgram, vals) -> T or Vector{T}
    evaluate(scratch::AbstractVector{T}, prog::EvalProgram, vals) -> T

Evaluate a scalar or compiled program directly in numeric or AD target type `T`.

Supports [`GaussianRational`](@ref), [`ExactScalar`](@ref), and [`EvalProgram`](@ref) over
`Float64`, `Float32`, `BigFloat`, `Complex{R}`, `ForwardDiff.Dual`, and other numeric types
without intermediate `Float64` casts. A single-output [`EvalProgram`](@ref) returns `T`
(zero-allocation when passed a preallocated `scratch` from [`eval_scratch`](@ref)); a
vector [`EvalProgram`](@ref) returns `Vector{T}`. Programs are also directly callable as
`prog(T, vals)`, `prog(scratch, vals)`, or `prog(out, scratch, vals)`.

# Examples

```jldoctest
julia> using ExactScalars: evaluate

julia> @variables g Δ;

julia> evaluate(Float64, ExactScalar(g^2 + 1 // 2) / ExactScalar(Δ), Dict(g => 1.5, Δ => 2.0))
1.375

julia> evaluate(BigFloat, sqrt(ExactScalar(2))) == sqrt(BigFloat(2))
true
```

See also [`compile_eval`](@ref), [`evaluate!`](@ref), [`eval_scratch`](@ref).
"""
@inline evaluate(::Type{T}, z::GaussianRational) where {T <: Number} = eval_gaussian(T, z)
evaluate(::Type{T}, c::ExactScalar) where {T <: Number} = evaluate_coeff(T, c, NO_EVAL_ENV)
evaluate(::Type{T}, c::ExactScalar, env::AbstractDict) where {T <: Number} = evaluate_coeff(T, c, env)

#########################
#  Zero-JIT CSE Staged Evaluator (`EvalProgram` / `compile_eval`)
#########################

struct ScalarOutput end
struct VectorOutput end

"""
    EvalProgram{S}

Compiled CSE-deduplicated bytecode program returned by [`compile_eval`](@ref).

Evaluates one or more [`ExactScalar`](@ref) values without JIT compilation over any numeric
or AD scalar type `T` (`Float64`, `ComplexF64`, `BigFloat`, `ForwardDiff.Dual`, etc.).
Callable directly as `prog(T, vals)`, `prog(scratch, vals)` (scalar output, zero
allocations), or `prog(out, scratch, vals)` (vector output, zero allocations).

See also [`compile_eval`](@ref), [`eval_scratch`](@ref), [`evaluate`](@ref), [`evaluate!`](@ref).
"""
struct EvalProgram{S}
    ninputs::Int
    nregs::Int
    needs_complex::Bool
    vars::Vector{RawExpression}
    opcodes::Vector{UInt8}
    arg1::Vector{Int32}
    arg2::Vector{Int32}
    consts::Vector{ExactScalar}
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
    consts::Vector{ExactScalar}
    consts_f64::Vector{ComplexF64}
    const_map::Dict{ExactScalar, Int32}
    rad_primes::Vector{RadicalPrime}
    rad_map::Dict{RadicalPrime, Int32}
    rat_exps::Vector{Rational{Int}}
    rat_map::Dict{Rational{Int}, Int32}
    cse::Dict{Tuple{UInt8, Int32, Int32}, Int32}
    raw_cache::Dict{RawExpression, Int32}
    poly_cache::Dict{Poly, Int32}
    coeff_cache::Dict{ExactScalar, Int32}
end

function ProgramBuilder(vars::Vector{RawExpression})
    n = length(vars)
    input_map = Dict{RawExpression, Int32}()
    opcodes = fill(OP_INPUT, n)
    arg1 = Int32[Int32(i) for i in 1:n]
    arg2 = zeros(Int32, n)
    @inbounds for i in 1:n
        v = vars[i]
        haskey(input_map, v) && throw(ArgumentError("duplicate input variable `$v` in `compile_eval`"))
        input_map[v] = Int32(i)
    end
    return ProgramBuilder(
        vars, input_map, opcodes, arg1, arg2,
        ExactScalar[], ComplexF64[], Dict{ExactScalar, Int32}(),
        RadicalPrime[], Dict{RadicalPrime, Int32}(),
        Rational{Int}[], Dict{Rational{Int}, Int32}(),
        Dict{Tuple{UInt8, Int32, Int32}, Int32}(),
        Dict{RawExpression, Int32}(), Dict{Poly, Int32}(), Dict{ExactScalar, Int32}(),
    )
end

function emit_op!(b::ProgramBuilder, op::UInt8, a1::Int32, a2::Int32 = Int32(0))::Int32
    if (op == OP_ADD || op == OP_MUL) && a1 > a2
        a1, a2 = a2, a1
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

@inline emit_combine!(b::ProgramBuilder, op::UInt8, acc::Int32, reg::Int32)::Int32 =
    acc == Int32(0) ? reg : emit_op!(b, op, acc, reg)

@inline function intern_slot!(vec::Vector{T}, map::Dict{T, Int32}, val::T)::Int32 where {T}
    idx = get(map, val, Int32(0))
    if idx == Int32(0)
        push!(vec, val)
        idx = Int32(length(vec))
        map[val] = idx
    end
    return idx
end

function intern_const!(b::ProgramBuilder, c::ExactScalar)::Int32
    prev_len = length(b.consts)
    idx = intern_slot!(b.consts, b.const_map, c)
    length(b.consts) != prev_len && push!(b.consts_f64, evaluate(ComplexF64, c))
    return emit_op!(b, OP_CONST, idx)
end

@inline intern_rat!(b::ProgramBuilder, r::Rational{Int})::Int32 =
    intern_slot!(b.rat_exps, b.rat_map, r)

@inline intern_radical!(b::ProgramBuilder, p::RadicalPrime, e::Rational{Int})::Int32 =
    emit_op!(b, OP_RADICAL, intern_slot!(b.rad_primes, b.rad_map, p), intern_rat!(b, e))

function emit_pow_rat!(b::ProgramBuilder, reg::Int32, e::Rational{Int})::Int32
    isone(e) && return reg
    iszero(e) && return intern_const!(b, CNUM_ONE)
    if isone(denominator(e))
        n = numerator(e)
        n == 2 && return emit_op!(b, OP_MUL, reg, reg)
        typemin(Int32) <= n <= typemax(Int32) && return emit_op!(b, OP_POW_INT, reg, Int32(n))
        return emit_op!(b, OP_POW_RAT, reg, intern_rat!(b, e))
    end
    e == 1 // 2 && return emit_op!(b, OP_SQRT, reg)
    return emit_op!(b, OP_POW_RAT, reg, intern_rat!(b, e))
end

@inline function cached_compile!(f::F, cache::Dict{K, Int32}, key::K)::Int32 where {F, K}
    reg = get(cache, key, Int32(0))
    reg != Int32(0) && return reg
    reg = f()
    cache[key] = reg
    return reg
end

function compile_raw!(b::ProgramBuilder, x::RawExpression)::Int32
    reg_in = get(b.input_map, x, Int32(0))
    reg_in != Int32(0) && return reg_in
    return cached_compile!(() -> compile_raw_uncached!(b, x), b.raw_cache, x)
end

function compile_raw_uncached!(b::ProgramBuilder, x::RawExpression)::Int32
    is_pi_atom(x) && return emit_op!(b, OP_PI, Int32(0))
    is_imaginary_unit(x) && return intern_const!(b, CNUM_IM)
    SymbolicUtils.isconst(x) && return intern_const!(b, const_coeff(x))
    SymbolicUtils.issym(x) && throw(ArgumentError("unbound symbolic variable `$x` in `compile_eval`"))
    SymbolicUtils.iscall(x) || throw(ArgumentError("cannot compile `$x` in `compile_eval`"))
    op = SymbolicUtils.operation(x)
    args = SymbolicUtils.arguments(x)
    if op === (+) || op === (*)
        code = op === (+) ? OP_ADD : OP_MUL
        acc = compile_raw!(b, args[1])
        for i in 2:length(args)
            acc = emit_op!(b, code, acc, compile_raw!(b, args[i]))
        end
        return acc
    elseif op === (-) && length(args) == 1
        return emit_op!(b, OP_NEG, compile_raw!(b, args[1]))
    elseif op === (^) && length(args) == 2
        base = compile_raw!(b, args[1])
        is_const_int(args[2]) && return emit_pow_rat!(b, base, Rational{Int}(const_int(args[2])))
        is_rational_exponent(args[2]) && return emit_pow_rat!(b, base, rational_exponent(args[2]))
        return emit_op!(b, OP_POW_GEN, base, compile_raw!(b, args[2]))
    elseif length(args) == 2
        bcode = binary_opcode(op)
        bcode != UInt8(0) && return emit_op!(b, bcode, compile_raw!(b, args[1]), compile_raw!(b, args[2]))
    elseif length(args) == 1
        a = compile_raw!(b, only(args))
        op === identity && return a
        ucode = unary_opcode(op)
        ucode != UInt8(0) && return emit_op!(b, ucode, a)
    end
    throw(ArgumentError("unsupported operation `$op` in `compile_eval` for `$x`"))
end

function compile_poly_typed!(
        b::ProgramBuilder, p::Poly, scalars::Vector{E},
    )::Int32 where {E <: ExactGaussian}
    n = length(scalars)
    n == 0 && return intern_const!(b, CNUM_ZERO)
    nv = length(p.vars)
    var_regs = Vector{Int32}(undef, nv)
    @inbounds for j in 1:nv
        var_regs[j] = iszero(p.var_flags[j] & VAR_RADICAL) ? compile_raw!(b, p.vars[j]) : Int32(0)
    end
    acc = Int32(0)
    @inbounds for i in 1:n
        sc = scalar_coeff(unpack_scalar(scalars[i]))
        lo, hi = Int(p.offsets[i]), Int(p.offsets[i + 1]) - 1
        term_reg = Int32(0)
        for k in lo:hi
            vid = Int(p.var_ids[k])
            e = p.exps[k]
            fac = iszero(p.var_flags[vid] & VAR_RADICAL) ?
                emit_pow_rat!(b, var_regs[vid], e) :
                intern_radical!(b, p.vars[vid].val::RadicalPrime, e)
            term_reg = emit_combine!(b, OP_MUL, term_reg, fac)
        end
        if term_reg == Int32(0)
            term_reg = intern_const!(b, sc)
        elseif isequal(sc, CNUM_NEG1)
            term_reg = emit_op!(b, OP_NEG, term_reg)
        elseif !isone(sc)
            term_reg = emit_op!(b, OP_MUL, intern_const!(b, sc), term_reg)
        end
        acc = emit_combine!(b, OP_ADD, acc, term_reg)
    end
    return acc
end

compile_poly!(b::ProgramBuilder, p::Poly)::Int32 =
    cached_compile!(() -> compile_poly_typed!(b, p, p.scalars), b.poly_cache, p)

function compile_coeff!(b::ProgramBuilder, c::ExactScalar)::Int32
    return cached_compile!(b.coeff_cache, c) do
        t = coeff_tail(c)
        t isa Native && return intern_const!(b, c)
        t isa Poly && return compile_poly!(b, t)
        if t isa RatFunc
            nreg = compile_poly!(b, t.num)
            dreg = Int32(0)
            for (f, e) in t.den
                fpow = emit_pow_rat!(b, compile_poly!(b, f), Rational{Int}(e))
                dreg = emit_combine!(b, OP_MUL, dreg, fpow)
            end
            return dreg == Int32(0) ? nreg : emit_op!(b, OP_DIV, nreg, dreg)
        end
        return compile_raw!(b, (t::RawSymbolicCoeff).expr)
    end
end

function program_needs_complex(opcodes::Vector{UInt8}, consts::Vector{ExactScalar})::Bool
    @inbounds for op in opcodes
        (op == OP_EXPIM || op == OP_COMPLEX || op == OP_CONJ || op == OP_IMAG) && return true
    end
    return any(c -> !cnum_is_real(c), consts)
end

"""
    compile_eval(coeffs::AbstractVector{ExactScalar}, vars::AbstractVector) -> EvalProgram
    compile_eval(c::ExactScalar, vars::AbstractVector) -> EvalProgram

Compile one or more [`ExactScalar`](@ref) expressions in symbolic variables `vars` into a
zero-JIT, CSE-deduplicated [`EvalProgram`](@ref). Repeated variables, constants,
radicals, phases, polynomial subexpressions, and rational denominator factors are shared
across the batch.

# Examples

```jldoctest
julia> using ExactScalars: compile_eval

julia> @variables g Δ;

julia> prog = compile_eval([ExactScalar(g / Δ), ExactScalar(g^2 / Δ)], [g, Δ]);

julia> prog(Float64, (0.5, 2.0))
2-element Vector{Float64}:
 0.25
 0.125
```

See also [`EvalProgram`](@ref), [`eval_scratch`](@ref), [`evaluate`](@ref), [`evaluate!`](@ref).
"""
function compile_eval_impl(::Type{S}, coeffs, vars::AbstractVector)::EvalProgram{S} where {S}
    raw_vars = RawExpression[unwrap_var_atom(v) for v in vars]
    b = ProgramBuilder(raw_vars)
    outputs = Int32[compile_coeff!(b, c) for c in coeffs]
    return EvalProgram{S}(
        length(raw_vars), length(b.opcodes), program_needs_complex(b.opcodes, b.consts),
        b.vars, b.opcodes, b.arg1, b.arg2, b.consts, b.consts_f64,
        b.rad_primes, b.rat_exps, outputs,
    )
end

compile_eval(coeffs::AbstractVector{ExactScalar}, vars::AbstractVector)::EvalProgram{VectorOutput} =
    compile_eval_impl(VectorOutput, coeffs, vars)
compile_eval(c::ExactScalar, vars::AbstractVector)::EvalProgram{ScalarOutput} =
    compile_eval_impl(ScalarOutput, (c,), vars)

#########################
#  Tape Execution & Public Evaluation API
#########################

"""
    eval_scratch(::Type{T}, prog::EvalProgram) -> Vector{T}

Allocate a reusable register buffer of element type `T` sized for `prog`, enabling
zero-allocation evaluation with [`evaluate`](@ref), [`evaluate!`](@ref), or calling `prog`.

See also [`compile_eval`](@ref), [`evaluate`](@ref), [`evaluate!`](@ref).
"""
eval_scratch(::Type{T}, prog::EvalProgram) where {T <: Number} = Vector{T}(undef, prog.nregs)

@inline eval_const_slot(::Type{ComplexF64}, prog::EvalProgram, idx::Int32)::ComplexF64 =
    @inbounds prog.consts_f64[idx]
@inline eval_const_slot(::Type{Float64}, prog::EvalProgram, idx::Int32)::Float64 =
    narrow_complex(Float64, @inbounds prog.consts_f64[idx])
@inline eval_const_slot(::Type{T}, prog::EvalProgram, idx::Int32) where {T <: Number} =
    evaluate_coeff(T, @inbounds(prog.consts[idx]), NO_EVAL_ENV)

@inline load_eval_inputs!(::AbstractVector{T}, ::Tuple{}, ::Int) where {T <: Number} = nothing
@inline function load_eval_inputs!(regs::AbstractVector{T}, vals::Tuple, idx::Int) where {T <: Number}
    @inbounds regs[idx] = convert(T, first(vals))
    return load_eval_inputs!(regs, Base.tail(vals), idx + 1)
end
@inline load_eval_inputs!(regs::AbstractVector{T}, vals::Tuple) where {T <: Number} =
    load_eval_inputs!(regs, vals, 1)
@inline function load_eval_inputs!(regs::AbstractVector{T}, vals) where {T <: Number}
    i = 1
    @inbounds for v in vals
        regs[i] = convert(T, v)
        i += 1
    end
    return nothing
end

function run_tape!(regs::AbstractVector{T}, prog::EvalProgram, vals) where {T <: Number}
    load_eval_inputs!(regs, vals)
    opcodes = prog.opcodes
    arg1 = prog.arg1
    arg2 = prog.arg2
    @inbounds for i in (prog.ninputs + 1):prog.nregs
        op = opcodes[i]
        a1 = arg1[i]
        a2 = arg2[i]
        regs[i] = if op == OP_CONST
            eval_const_slot(T, prog, a1)
        elseif op == OP_RADICAL
            eval_radical_factor(T, prog.rad_primes[a1], prog.rat_exps[a2])
        elseif op == OP_PI
            convert(T, convert(real_base_type(T), pi))
        elseif op == OP_POW_INT
            regs[a1]^Int(a2)
        elseif op == OP_POW_RAT
            eval_pow_rational(T, regs[a1], prog.rat_exps[a2])
        elseif OP_ADD <= op <= OP_HYPOT
            eval_binary_op(T, op, regs[a1], regs[a2])
        elseif OP_NEG <= op <= OP_CBRT
            eval_unary_op(T, op, regs[a1])
        else
            throw(ArgumentError("invalid EvalProgram opcode $op"))
        end
    end
    return regs
end

@inline function check_eval_inputs(prog::EvalProgram, vals)
    length(vals) == prog.ninputs || throw(
        DimensionMismatch("expected $(prog.ninputs) inputs, got $(length(vals))"),
    )
    return nothing
end

@inline function check_eval_dims(prog::EvalProgram, vals, nout::Int, nscratch::Int)
    check_eval_inputs(prog, vals)
    nout == length(prog.outputs) || throw(
        DimensionMismatch("expected output vector of length $(length(prog.outputs)), got $nout"),
    )
    nscratch >= prog.nregs || throw(
        DimensionMismatch("scratch buffer length $nscratch < required $(prog.nregs)"),
    )
    return nothing
end

"""
    evaluate!(out::AbstractVector{T}, scratch::AbstractVector{T}, prog::EvalProgram, vals) -> out
    evaluate!(out::AbstractVector{T}, prog::EvalProgram, vals) -> out

Evaluate `prog` at input values `vals` (an `AbstractVector` or `Tuple` of length
`prog.ninputs`) and store the results in `out`. Providing a preallocated `scratch` vector
from [`eval_scratch`](@ref) executes with zero allocations.

# Examples

```jldoctest
julia> using ExactScalars: compile_eval, eval_scratch, evaluate!

julia> @variables g Δ;

julia> prog = compile_eval([ExactScalar(g / Δ), ExactScalar(g^2 / Δ)], [g, Δ]);

julia> out = Vector{Float64}(undef, 2); scratch = eval_scratch(Float64, prog);

julia> evaluate!(out, scratch, prog, (0.5, 2.0))
2-element Vector{Float64}:
 0.25
 0.125
```

See also [`compile_eval`](@ref), [`eval_scratch`](@ref), [`evaluate`](@ref).
"""
function evaluate!(
        out::AbstractVector{T}, scratch::AbstractVector{T}, prog::EvalProgram, vals,
    ) where {T <: Number}
    check_eval_dims(prog, vals, length(out), length(scratch))
    if T <: Real && prog.needs_complex
        return evaluate!(out, eval_scratch(Complex{T}, prog), prog, vals)
    end
    run_tape!(scratch, prog, vals)
    outs = prog.outputs
    @inbounds for i in eachindex(outs)
        out[i] = scratch[outs[i]]
    end
    return out
end

function evaluate!(
        out::AbstractVector{T}, scratch::AbstractVector{Complex{T}}, prog::EvalProgram, vals,
    ) where {T <: Real}
    check_eval_dims(prog, vals, length(out), length(scratch))
    run_tape!(scratch, prog, vals)
    outs = prog.outputs
    @inbounds for i in eachindex(outs)
        out[i] = narrow_complex(T, scratch[outs[i]])
    end
    return out
end

function evaluate!(out::AbstractVector{T}, prog::EvalProgram, vals) where {T <: Number}
    S = (T <: Real && prog.needs_complex) ? Complex{T} : T
    return evaluate!(out, eval_scratch(S, prog), prog, vals)
end

function evaluate(::Type{T}, prog::EvalProgram{VectorOutput}, vals)::Vector{T} where {T <: Number}
    return evaluate!(Vector{T}(undef, length(prog.outputs)), prog, vals)
end

function evaluate(::Type{T}, prog::EvalProgram{ScalarOutput}, vals)::T where {T <: Number}
    check_eval_inputs(prog, vals)
    if T <: Real && prog.needs_complex
        cscratch = eval_scratch(Complex{T}, prog)
        run_tape!(cscratch, prog, vals)
        return narrow_complex(T, @inbounds cscratch[prog.outputs[1]])
    end
    scratch = eval_scratch(T, prog)
    run_tape!(scratch, prog, vals)
    return @inbounds scratch[prog.outputs[1]]
end

function evaluate(
        scratch::AbstractVector{T}, prog::EvalProgram{ScalarOutput}, vals,
    )::T where {T <: Number}
    check_eval_dims(prog, vals, 1, length(scratch))
    T <: Real && prog.needs_complex && return evaluate(T, prog, vals)
    run_tape!(scratch, prog, vals)
    return @inbounds scratch[prog.outputs[1]]
end

(prog::EvalProgram)(::Type{T}, vals) where {T <: Number} = evaluate(T, prog, vals)
(prog::EvalProgram{ScalarOutput})(scratch::AbstractVector{T}, vals) where {T <: Number} =
    evaluate(scratch, prog, vals)
(prog::EvalProgram{VectorOutput})(
    out::AbstractVector{T}, scratch::AbstractVector{T}, vals,
) where {T <: Number} = evaluate!(out, scratch, prog, vals)
(prog::EvalProgram)(vals::AbstractVector{T}) where {T <: Number} = evaluate(T, prog, vals)
function (prog::EvalProgram)(v1::Number, vs::Number...)
    T = float(promote_type(typeof(v1), map(typeof, vs)...))
    return evaluate(T, prog, (v1, vs...))
end
(prog::EvalProgram)() = evaluate(ComplexF64, prog, ())
