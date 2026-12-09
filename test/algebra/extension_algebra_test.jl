using SecondQuantizedAlgebra
using Test
import SecondQuantizedAlgebra as SQA
import SecondQuantizedAlgebra:
    Op, OpKind, OpAlgebra, BuiltinAlgebras, HilbertSpace, QAdd, Coeff,
    NoReduction, ScalarReduction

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

    @testset "rules dispatch statically" begin
        @inferred c * c'
        @inferred c' * c * c'
        @test @allocations(SQA.op_is_odd(c)) == 0
        @test SQA.op_is_odd(c) && !SQA.op_is_odd(Destroy(FockSpace(:a), :a))
        @test_throws ArgumentError Op{BuiltinAlgebras}(F_DESTROY, :w, 1)
    end

    @testset "presentation" begin
        @test repr(c') == "c⁺"
        @test repr(c' * d) == "c⁺ * d"
    end
end
