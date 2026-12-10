using SecondQuantizedAlgebra
using Test
using Symbolics: @variables
import SecondQuantizedAlgebra as SQA
import SecondQuantizedAlgebra:
    Op, OpKind, OpAlgebra, BuiltinAlgebras, HilbertSpace, QAdd, Coeff,
    NoReduction, ScalarReduction, QExpr, SuperOperator, SuperExpr,
    spre, spost, sprepost, liouvillian, independent_basis

struct FermionAlgebra <: OpAlgebra end
SQA.algebra_id(::FermionAlgebra) = 0x10

const F_DESTROY = OpKind(0x10, 0x00)
const F_CREATE = OpKind(0x10, 0x01)
const FermionAlgebras = Union{BuiltinAlgebras, FermionAlgebra}

struct FermionSpace <: HilbertSpace
    name::Symbol
end
SQA.space_algebras(::Type{FermionSpace}) = FermionAlgebras

FDestroy(::FermionSpace, name::Symbol) = Op{FermionAlgebras}(F_DESTROY, name, 1)
FDestroy(h::SQA.ProductSpace, name::Symbol, idx::Int) = SQA.on_factor(FDestroy, h, FermionSpace, idx, name)

SQA.adjoint_rule(::FermionAlgebra, o::Op) = SQA.with_kind(o, o.kind === F_DESTROY ? F_CREATE : F_DESTROY)
SQA.is_ordered(::FermionAlgebra, a::Op, b::Op) = !(a.kind === F_DESTROY && b.kind === F_CREATE)
SQA.commute_rule(::FermionAlgebra, a::Op, ::Op) = (-1, Coeff(1), a, Coeff(0), a, 0)
SQA.reduces(::FermionAlgebra) = true
SQA.reduce_rule(::FermionAlgebra, a::Op, b::Op) =
    a.kind === b.kind ? (ScalarReduction, a, Coeff(0)) : (NoReduction, a, Coeff(0))
SQA.is_odd(::FermionAlgebra, ::Op) = true
SQA.show_rule(::FermionAlgebra, io::IO, o::Op) = (o.kind === F_CREATE && write(io, "⁺"); nothing)
SQA.latex_rule(::FermionAlgebra, o::Op, name::String, suffix::String) =
    o.kind === F_CREATE ? "$(name)^{+}$(suffix)" : "$(name)$(suffix)"

odd_allocations(o) = (SQA.op_is_odd(o); @allocations SQA.op_is_odd(o))

struct HermitianAlgebra <: OpAlgebra end
SQA.algebra_id(::HermitianAlgebra) = 0x11
const HermitianAlgebras = Union{BuiltinAlgebras, HermitianAlgebra}

@testset "Operator algebra defined outside the package" begin
    h = FermionSpace(:f)
    c = FDestroy(h, :c)
    d = FDestroy(h, :d)

    @testset "canonical anticommutation relations" begin
        @test iszero(c' * c' * c)
        @test iszero(c * c)
        @test iszero(anticommutator(c, c') - 1)
        @test iszero(anticommutator(c, d'))
        @test iszero(anticommutator(c, d))
        @test iszero(c * d + d * c)
        @test iszero(c * c' + c' * c - 1)
        @test repr(c * c') == "1 - c⁺ * c"
    end

    @testset "parity across sites and with bosons" begin
        hp = FockSpace(:cavity) ⊗ FermionSpace(:f) ⊗ FermionSpace(:g)
        a = Destroy(hp, :a, 1)
        f1 = FDestroy(hp, :c, 2)
        f2 = FDestroy(hp, :c, 3)
        @test typeof(a) === typeof(f1) === Op{FermionAlgebras}
        @test iszero(f2 * f1 + f1 * f2)
        @test iszero(f2 * a - a * f2)
        @test iszero(commutator(a, f1))
        @test iszero(f2 * f1' * a + a * f1' * f2)
    end

    @testset "mixing with built-in operators" begin
        b = Destroy(FockSpace(:cavity), :b)
        @test SQA.algebras(b) === BuiltinAlgebras
        product = b * c
        @test product isa QAdd{FermionAlgebras}
        @test iszero(product - c * b)
        @test (b + c) isa QAdd{FermionAlgebras}
        @test iszero(sum([b * c, -c * b]))
        @test iszero(undo_average(average(c' * c + b)) - (c' * c + b))
        @test iszero(undo_average(average(c') * average(b)) - c' * b)
    end

    @testset "joining algebras across expression types" begin
        @variables g t α
        b = Destroy(FockSpace(:cavity), :b)
        m = Destroy(FockSpace(:m), :m)
        B = b + 0
        C = c' * c

        @test commutator(B, C) isa QAdd{FermionAlgebras}
        @test iszero(commutator(B, C))
        @test sum([B, C]) isa QAdd{FermionAlgebras}
        @test iszero(sum([b, c]) - (b + c))
        @test iszero(sum([B, C]; init = b) - (2b + C))
        @test iszero(sum(x -> x === B ? b : c, [B, C]) - (b + c))
        @test substitute(B, Dict(b => c)) isa QAdd{FermionAlgebras}
        @test iszero(substitute(C + b, Dict(b => 2b)) - (C + 2b))

        e = expim(g * b' * b)
        @test e + c isa QExpr{FermionAlgebras}
        @test c + e isa QExpr{FermionAlgebras}
        @test e * C isa QExpr{FermionAlgebras}
        @test C * e isa QExpr{FermionAlgebras}
        @test iszero(e + expim(g * c' * c) - (expim(g * c' * c) + e))
        @test iszero(zero(QExpr{FermionAlgebras}))
        @test isone(one(QExpr{FermionAlgebras}))
        @test isone(one(QAdd{FermionAlgebras}))
        @test one(Op) isa QAdd{BuiltinAlgebras}
        @test eltype(QAdd{FermionAlgebras}) === Pair{SQA.QTerm{FermionAlgebras}, SQA.CNum}
        @test SQA.algebras(Op{FermionAlgebras}) === FermionAlgebras
        @test_throws ArgumentError convert(Op{BuiltinAlgebras}, c)
        @test undo_average(average(c') * average(b) ~ average(b)) isa Pair{QAdd{FermionAlgebras}, QAdd{BuiltinAlgebras}}

        Lb = liouvillian(g * b' * b, [b])
        Lc = liouvillian(g * c' * c, [c])
        @test Lb + Lc isa Lindbladian{QAdd{FermionAlgebras}}
        @test Lb + Lc == liouvillian(g * b' * b + g * c' * c, [b, c])
        @test Lb(C) isa QAdd{FermionAlgebras}
        @test iszero(Lb(C) - C)
        @test iszero(zero(Lindbladian{QExpr{FermionAlgebras}}))
        @test zero(Lindbladian) isa Lindbladian{QAdd{BuiltinAlgebras}}
        @test SQA.algebras(Lindbladian{QAdd{FermionAlgebras}}) === FermionAlgebras

        S = spre(b) + spost(c)
        @test S isa SuperOperator{FermionAlgebras}
        @test iszero(S(C) - (b * C + C * c))
        @test spre(b)(c' * e) isa QExpr{FermionAlgebras}
        @test sprepost(B, C) isa SuperOperator{FermionAlgebras}
        @test independent_basis([b, c]) == independent_basis([B, c + 0])
        @test independent_basis([c, c']) isa JumpBasis{FermionAlgebras}
        @test JumpBasis([b, c]) == JumpBasis(B, c + 0)

        X = spre(e) + spost(expim(g * c' * c))
        @test X isa SuperExpr{FermionAlgebras}
        @test spre(b) + X isa SuperExpr{FermionAlgebras}
        @test spre(e)(C) isa QExpr{FermionAlgebras}

        Ub = RotatingFrame(g * b' * b, t)
        Um = RotatingFrame(SQA.with_algebras(FermionAlgebras, g * m' * m), t)
        @test Ub * Um isa UnitaryTransform{<:Any, FermionAlgebras}
        @test iszero(conjugate(b, Ub * Um) - conjugate(b, Ub))
        @test iszero(transform(C + b, Ub) - (C + transform(b, Ub)))
        @test iszero(transform(C + b, Displace(b, α)) - (C + b + α))
        @test DisplacementFrame(b, SQA.with_algebras(FermionAlgebras, g * b' * b)) isa
            UnitaryTransform{<:Any, FermionAlgebras}
    end

    @testset "default rules" begin
        u = Op{HermitianAlgebras}(OpKind(0x11, 0x00), :u, 1)
        alg = HermitianAlgebra()
        @test u' == u
        @test repr(u * u') == "u * u"
        @test iszero(commutator(u, u))
        @test SQA.is_ordered(alg, u, u) && !SQA.reduces(alg) && !SQA.is_odd(alg, u)
        @test SQA.commute_rule(alg, u, u) == (1, Coeff(0), u, Coeff(0), u, 0)
        @test SQA.reduce_rule(alg, u, u) == (NoReduction, u, Coeff(0))
    end

    @testset "rules dispatch statically" begin
        @inferred c * c'
        @inferred c' * c * c'
        @test odd_allocations(c) == 0
        @test SQA.op_is_odd(c) && !SQA.op_is_odd(Destroy(FockSpace(:a), :a))
        @test_throws ArgumentError Op{BuiltinAlgebras}(F_DESTROY, :w, 1)
    end

    @testset "presentation" begin
        @test repr(c') == "c⁺"
        @test repr(c' * d) == "c⁺ * d"
    end
end
