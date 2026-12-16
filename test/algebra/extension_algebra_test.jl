using SecondQuantizedAlgebra
using Test
using Latexify: latexify
using Symbolics: @variables
import SecondQuantizedAlgebra as SQA
import SecondQuantizedAlgebra:
    Op, OpKind, optype, OpAlgebra, BuiltinAlgebras, HilbertSpace, QAdd, Coeff,
    QExpr, SuperOperator, SuperExpr,
    spre, spost, sprepost, liouvillian, independent_basis, canonical_isless, channels
import QuantumOpticsBase as QOB
import QuantumToolbox as QTB
using SparseArrays: sparse

struct FermionAlgebra <: OpAlgebra end
const F_DESTROY = OpKind(FermionAlgebra, 0)
const F_CREATE = OpKind(FermionAlgebra, 1)
const FermionAlgebras = Union{BuiltinAlgebras, FermionAlgebra}

struct FermionSpace <: HilbertSpace
    name::Symbol
end
SQA.space_algebra(::Type{FermionSpace}) = FermionAlgebra

FDestroy(h::HilbertSpace, name::Symbol, aon::Int = 0) =
    Op(FermionSpace, h, F_DESTROY, name, aon)

SQA.adjoint_rule(::FermionAlgebra, o::Op) =
    SQA.with_kind(o, optype(o) === F_DESTROY ? F_CREATE : F_DESTROY)
SQA.is_odd(::FermionAlgebra, ::Op) = true
function SQA.product_rule(::FermionAlgebra, a::Op, b::Op)
    optype(a) === optype(b) && return SQA.contract(0)
    optype(a) === F_DESTROY && return SQA.anticommute(1)
    return SQA.keep()
end
SQA.show_rule(::FermionAlgebra, io::IO, o::Op) = optype(o) === F_CREATE && write(io, "⁺")
SQA.latex_rule(::FermionAlgebra, o::Op, name::String, suffix::String) =
    optype(o) === F_CREATE ? "$(name)$(suffix)^{+}" : "$(name)$(suffix)"
SQA.fundamental_operators(h::FermionSpace; names::AbstractVector = Symbol[]) =
    [FDestroy(h, isempty(names) ? :c : only(names))]
function SQA.generator_basis(::FermionAlgebra, o::Op)
    d = optype(o) === F_CREATE ? adjoint(o) : o
    return [d, adjoint(d)]
end

struct MajoranaAlgebra <: OpAlgebra end
const MAJ_KIND = OpKind(MajoranaAlgebra, 0)

struct MajoranaSpace <: HilbertSpace
    name::Symbol
end
SQA.space_algebra(::Type{MajoranaSpace}) = MajoranaAlgebra
Majorana(h::HilbertSpace, name::Symbol, aon::Int = 0) =
    Op(MajoranaSpace, h, MAJ_KIND, name, aon)
SQA.is_odd(::MajoranaAlgebra, ::Op) = true
SQA.product_rule(::MajoranaAlgebra, ::Op, ::Op) = SQA.contract(1)
SQA.generator_basis(::MajoranaAlgebra, o::Op) = [o]

struct NonUnitaryAlgebra <: OpAlgebra end
const NU_DESTROY = OpKind(NonUnitaryAlgebra, 0)
const NU_CREATE = OpKind(NonUnitaryAlgebra, 1)
SQA.adjoint_rule(::NonUnitaryAlgebra, o::Op) =
    SQA.with_kind(o, optype(o) === NU_DESTROY ? NU_CREATE : NU_DESTROY)
SQA.product_rule(::NonUnitaryAlgebra, a::Op, b::Op) =
    optype(a) === NU_DESTROY && optype(b) === NU_CREATE ? SQA.commute(1) : SQA.keep()
function SQA.generator_basis(::NonUnitaryAlgebra, o::Op)
    d = optype(o) === NU_CREATE ? adjoint(o) : o
    return [d, adjoint(d)]
end

odd_allocations(o) = (SQA.op_is_odd(o); @allocations SQA.op_is_odd(o))
rule_allocations(a, b) = (SQA.eval_pair_rule(a, b); @allocations SQA.eval_pair_rule(a, b))

struct HermitianAlgebra <: OpAlgebra end
const H_KIND = OpKind(HermitianAlgebra, 0)
const HermitianAlgebras = Union{BuiltinAlgebras, HermitianAlgebra}

struct CollidingAlgebra <: OpAlgebra end
SQA.algebra_id(::CollidingAlgebra) = SQA.algebra_id(FermionAlgebra)
const CollidingAlgebras = Union{BuiltinAlgebras, CollidingAlgebra}

struct BuiltinCollidingAlgebra <: OpAlgebra end
SQA.algebra_id(::BuiltinCollidingAlgebra) = 0x00

struct OverflowAlgebra <: OpAlgebra end
SQA.algebra_id(::OverflowAlgebra) = UInt32(0x01000000)

struct ParamAlgebra{N} <: OpAlgebra end
module SubModA
    import SecondQuantizedAlgebra as SQA
    struct SameNameAlg <: SQA.OpAlgebra end
end
module SubModB
    import SecondQuantizedAlgebra as SQA
    struct SameNameAlg <: SQA.OpAlgebra end
end

abstract type AbstractEvenSpace <: HilbertSpace end

struct ForeignRuleAlgebra <: OpAlgebra end
const FR_KIND = OpKind(ForeignRuleAlgebra, 0)
const ForeignRuleAlgebras = Union{BuiltinAlgebras, ForeignRuleAlgebra}
SQA.generator_basis(::ForeignRuleAlgebra, o::Op) = [SQA.set_acts_on(o, 1)]
SQA.product_rule(::ForeignRuleAlgebra, ::Op, ::Op) =
    SQA.contract(Op{FermionAlgebras}(F_DESTROY, :leak, 1))

struct UnnamedRedAlgebra <: OpAlgebra end
const U_A = OpKind(UnnamedRedAlgebra, 0)
const U_B = OpKind(UnnamedRedAlgebra, 1)
const UnnamedRedAlgebras = Union{BuiltinAlgebras, UnnamedRedAlgebra}
SQA.named_sites(::UnnamedRedAlgebra) = false
function SQA.product_rule(::UnnamedRedAlgebra, a::Op, b::Op)
    optype(a) === U_A && optype(b) === U_B && return SQA.contract(42)
    optype(a) === U_A && optype(b) === U_A && return SQA.contract(1)
    return SQA.keep()
end

struct PureAnticommAlgebra <: OpAlgebra end
const PA_KIND = OpKind(PureAnticommAlgebra, 0)
const PureAnticommAlgebras = Union{BuiltinAlgebras, PureAnticommAlgebra}
function SQA.product_rule(::PureAnticommAlgebra, a::Op, b::Op)
    la, _ = SQA.op_levels(a)
    lb, _ = SQA.op_levels(b)
    return la > lb ? SQA.anticommute() : SQA.keep()
end

struct EvenSpace <: AbstractEvenSpace
    name::Symbol
end
SQA.space_algebra(::Type{EvenSpace}) = HermitianAlgebra
SQA.implicit_dimensions(::EvenSpace) = 2
SQA.numeric_basis(::QuantumOpticsBackend, ::EvenSpace, _) = QOB.NLevelBasis(2)
SQA.numeric_basis(::QuantumToolboxBackend, ::EvenSpace, _) = 2
SQA.numeric_operator(::HermitianAlgebra, ::Op, dim::Int) =
    sparse([2], [2], [1.0 + 0.0im], dim, dim)

@testset "Operator algebra defined outside the package" begin
    h = FermionSpace(:f)
    c = FDestroy(h, :c)
    d = FDestroy(h, :d)

    @testset "canonical anticommutation relations" begin
        @test iszero(c' * c' * c)
        @test iszero(c * c)
        @test iszero(anticommutator(c, c))
        @test iszero(anticommutator(c, c') - 1)
        @test iszero(anticommutator(c, d'))
        @test iszero(anticommutator(c, d))
        @test iszero(c * d + d * c)
        @test iszero(c * c' + c' * c - 1)
        @test iszero(c * c' * c * c' * c * c' - (1 - c' * c))
        @test repr(c * c') == "1 - c⁺ * c"
    end

    @testset "odd operators on concrete sites" begin
        chain = FermionSpace(:chain)
        site = Index(chain, :i, 4, chain)
        fermion(k) = IndexedOperator(FDestroy(chain, :c), site(k))
        f1, f2 = fermion(1), fermion(2)
        @test iszero(f1 * f2 + f2 * f1)
        @test iszero(f1 * f2' + f2' * f1)
        @test iszero(f1 * f1' + f1' * f1 - 1)
        free = IndexedOperator(FDestroy(chain, :c), site)
        @test !iszero(free * f1 + f1 * free)

        modes = FockSpace(:modes)
        mode = Index(modes, :j, 4, modes)
        boson(k) = IndexedOperator(Destroy(modes, :b), mode(k))
        @test iszero(boson(1) * boson(2)' - boson(2)' * boson(1))
    end

    @testset "Majorana algebra and pure sign swaps" begin
        hm = MajoranaSpace(:m)
        γ1 = Majorana(hm, :γ1)
        γ2 = Majorana(hm, :γ2)
        @test γ1' == γ1
        @test isone(γ1 * γ1)
        @test iszero(anticommutator(γ1, γ2))
        @test iszero(γ2 * γ1 + γ1 * γ2)

        g1 = SQA.with_levels(Op{PureAnticommAlgebras}(PA_KIND, :g, 1), 1, 0)
        g2 = SQA.with_levels(Op{PureAnticommAlgebras}(PA_KIND, :g, 1), 2, 0)
        @test SQA.op_levels(g2) == (2, 0)
        @test iszero(g2 * g1 + g1 * g2)
    end

    @testset "Op constructor, space_algebra, and ProductSpace ergonomics" begin
        @test SQA.space_algebra(h) === FermionAlgebra
        @test SQA.space_algebra(FermionSpace) === FermionAlgebra
        @test FDestroy(h, :c, 1) == c
        @test Op(FermionSpace, h, F_DESTROY, :c, Int32(1)) == c
        @test Op(AbstractEvenSpace, EvenSpace(:ev), H_KIND, :u) == Op(EvenSpace, EvenSpace(:ev), H_KIND, :u)
        @test_throws ArgumentError FDestroy(h, :c, 2)
        @test_throws ArgumentError FDestroy(FockSpace(:a), :c)
        @test_throws ArgumentError Op(FermionSpace, h, F_DESTROY, "c")

        h_unique = FockSpace(:cavity) ⊗ FermionSpace(:f)
        @test FDestroy(h_unique, :c) == FDestroy(h_unique, :c, 2)
        @test acts_on(FDestroy(h_unique, :c)) == [2]
        @qnumbers cf::FDestroy(h_unique)
        @test cf == FDestroy(h_unique, :cf, 2)

        hp = FockSpace(:cavity) ⊗ FermionSpace(:f) ⊗ FermionSpace(:g)
        @test_throws ArgumentError FDestroy(hp, :c)
        @test_throws ArgumentError FDestroy(hp, :c, 1)
        @test_throws ArgumentError FDestroy(hp, :c, 4)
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
        calls = Ref(0)
        mapped = sum([B, C]) do x
            calls[] += 1
            x === B ? b : c
        end
        @test calls[] == 2
        @test iszero(mapped - (b + c))
        @test (@inferred sum(x -> 2x, [B, B])) == 4B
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
        # Same subsystem and name across different algebras must not collide in SiteKey
        a_same = Destroy(FockSpace(:c), :c)
        @test iszero(conjugate(c, Displace(a_same, α)) - c)
        # Mixed-algebra Fock mode lists work in either order
        h_ext_fock = FockSpace(:c2) ⊗ FermionSpace(:f)
        a_ext = Destroy(h_ext_fock, :a2, 1)
        a_plain = Destroy(FockSpace(:c1), :a1)
        @test Bogoliubov((a_plain, a_ext), [1 0; 0 1], [0 0; 0 0]) isa UnitaryTransform{<:Any, FermionAlgebras}
        @test Bogoliubov((a_ext, a_plain), [1 0; 0 1], [0 0; 0 0]) isa UnitaryTransform{<:Any, FermionAlgebras}
        @test DisplacementFrame(b, SQA.with_algebras(FermionAlgebras, g * b' * b)) isa
            UnitaryTransform{<:Any, FermionAlgebras}
        @test DisplacementFrame(b, hamiltonian_action(g * b' * b + g * c' * c)) isa
            UnitaryTransform{<:Any, FermionAlgebras}

        # Cross-algebra superoperators, Lindbladians, GKSL, QExpr and substitute
        @test spre(b) * spre(c) == spre(b * c)
        @test spre(e) * spre(expim(g * c' * c)) isa SuperExpr{FermionAlgebras}
        @test dissipator(b, c) isa Lindbladian{QAdd{FermionAlgebras}}
        @test hamiltonian_action(e) + dissipator(c) isa Lindbladian{QExpr{FermionAlgebras}}
        @test hamiltonian_action(e) + hamiltonian_action(expim(g * c' * c)) isa
            Lindbladian{QExpr{FermionAlgebras}}
        @test hamiltonian_action(b' * b) == hamiltonian_action(b' * b + 0 * c)
        @test kossakowski(dissipator(b), JumpBasis(b, c)) == Coeff[1 0; 0 0]
        @test Lindbladian(SuperOperator(dissipator(b)), JumpBasis(b, c)) == dissipator(b)
        @test canonical_isless(e, expim(g * c' * c)) isa Bool
        ch_b = first(first(channels(dissipator(b))))
        ch_c = first(first(channels(dissipator(c))))
        @test canonical_isless(ch_b, ch_c) isa Bool
        @test substitute(cos(b), Dict(b => c)) == cos(c)
        @test substitute(spre(b), Dict(b => c)) == spre(c)
        @test substitute(spre(cos(b)), Dict(b => c)) == spre(cos(c))
        @test substitute(dissipator(b), Dict(b => c)) == dissipator(c)
        @test transform(dissipator(b), Um) == hamiltonian_action(gauge_term(Um)) + dissipator(b)
        @test conjugate(dissipator(b), Um) == dissipator(b)
        @test conjugate(spre(b), Um) == spre(b)
    end

    @testset "named_sites = false reduction and distinct indices" begin
        ua = Op{UnnamedRedAlgebras}(U_A, :x, 1)
        ua2 = Op{UnnamedRedAlgebras}(U_A, :y, 1)
        ub = Op{UnnamedRedAlgebras}(U_B, :p, 1)
        @test iszero(ua * ub - 42)
        @test isone(ua * ua2)

        hp = PhaseSpace(:osc)
        @test iszero(Position(hp, :x2) * Position(hp, :x1) - Position(hp, :x1) * Position(hp, :x2))
        ip = Index(hp, :i, 3, hp)
        jp = Index(hp, :j, 3, hp)
        xi = IndexedOperator(Position(hp, :x), ip)
        pj = IndexedOperator(Momentum(hp, :p), jp)
        @test repr(assume_distinct_index(pj * xi, [(ip, jp)])) == "x_i * p_j"
    end

    @testset "algebra id collisions and numeric extension" begin
        @test SQA.algebra_id(FermionAlgebra) >= UInt32(0x00000100)
        @test SQA.algebra_id(FermionAlgebra) != SQA.algebra_id(HermitianAlgebra)
        @test SQA.algebra_id(ParamAlgebra{1}) != SQA.algebra_id(ParamAlgebra{2})
        @test SQA.algebra_id(SubModA.SameNameAlg) != SQA.algebra_id(SubModB.SameNameAlg)
        @test_throws ArgumentError OpKind(UInt32(0x01000000), 0x00)
        @test_throws ArgumentError OpKind(0, 256)
        @test_throws ArgumentError OpKind(OverflowAlgebra, 0)
        @test_throws ArgumentError Op{Union{BuiltinAlgebras, BuiltinCollidingAlgebra}}(OpKind(0x00, 0x00), :bad, 1)
        other = Op{CollidingAlgebras}(OpKind(CollidingAlgebra, 0), :x, 1)
        @test_throws ArgumentError c + other
        @test_throws ArgumentError c + 0 * other
        @test_throws ArgumentError spre(c) + spre(other)
        @test_throws ArgumentError convert(Op{Union{BuiltinAlgebras, FermionAlgebra, CollidingAlgebra}}, other)

        fr = Op{ForeignRuleAlgebras}(FR_KIND, :fr, 1)
        @test_throws ArgumentError fr * fr

        he = EvenSpace(:ev)
        u = Op(EvenSpace, he, H_KIND, :u)
        @test to_numeric(u, he; backend = QuantumOpticsBackend()) == QOB.transition(QOB.NLevelBasis(2), 2, 2)
        @test to_numeric(u, he; backend = QuantumToolboxBackend()) == QTB.projection(2, 1, 1)
        hcomp = FockSpace(:c) ⊗ EvenSpace(:ev)
        ac = Destroy(hcomp, :a, 1)
        uc = Op(EvenSpace, hcomp, H_KIND, :u)
        @test to_numeric(ac' * ac + uc, hcomp, (2, 2); backend = QuantumOpticsBackend()) ≈
            QOB.tensor(QOB.number(QOB.FockBasis(2)), one(QOB.NLevelBasis(2))) +
            QOB.tensor(one(QOB.FockBasis(2)), QOB.transition(QOB.NLevelBasis(2), 2, 2))
        @test to_numeric(ac' * ac + uc, hcomp, (2, 2); backend = QuantumToolboxBackend()) ≈
            QTB.tensor(QTB.num(3), QTB.qeye(2)) + QTB.tensor(QTB.qeye(3), QTB.projection(2, 1, 1))

        hf_comp = FockSpace(:c) ⊗ FermionSpace(:f)
        fc = FDestroy(hf_comp, :c)
        @test_throws ArgumentError to_numeric(
            Destroy(hf_comp, :a, 1) * fc, QOB.FockBasis(2) ⊗ QOB.NLevelBasis(2),
        )
        lk = QOB.LazyKet(QOB.FockBasis(2) ⊗ QOB.NLevelBasis(2), (QOB.fockstate(QOB.FockBasis(2), 0), QOB.basisstate(QOB.NLevelBasis(2), 1)))
        @test_throws ArgumentError numeric_average(Destroy(hf_comp, :a, 1) * fc, lk)
    end

    @testset "default rules" begin
        he = EvenSpace(:ev)
        u = Op(EvenSpace, he, H_KIND, :u)
        alg = HermitianAlgebra()
        @test u' == u
        @test repr(u * u') == "u * u"
        @test iszero(commutator(u, u))
        @test !SQA.is_odd(alg, u)
        @test SQA.product_rule(alg, u, u) === SQA.keep()
        @test string(latexify(u)) == "\$u\$"
    end

    @testset "rules dispatch statically" begin
        @inferred c * c'
        @inferred c' * c * c'
        @inferred SQA.eval_pair_rule(c, c')
        @test odd_allocations(c) == 0
        @test rule_allocations(c, c') == 0
        @test SQA.op_is_odd(c) && !SQA.op_is_odd(Destroy(FockSpace(:a), :a))
        @test_throws ArgumentError Op{BuiltinAlgebras}(F_DESTROY, :w, 1)
        @test_throws ArgumentError SQA.with_kind(Destroy(FockSpace(:a), :a), F_DESTROY)
        @test_throws BoundsError SQA.with_levels(Pauli(PauliSpace(:p), :σ, 1), 5, 0) * Pauli(PauliSpace(:p), :σ, 1)
    end

    @testset "fundamental_operators and find_operators" begin
        @test fundamental_operators(h) == [c]
        @test fundamental_operators(h; names = [:f]) == [FDestroy(h, :f)]
        @test Set(find_operators(h, 2)) == Set([c, c' * c])

        h_pair = FermionSpace(:f1) ⊗ FermionSpace(:f2)
        f1, f2 = FDestroy(h_pair, :a, 1), FDestroy(h_pair, :b, 2)
        @test fundamental_operators(h_pair; names = [:a, :b]) == [f1, f2]
        @test Set(operator_name.(find_operators(h_pair, 1))) == Set([:a, :b])
        moments = find_operators(h_pair, 2)
        @test length(moments) == 6
        pair = f1 * f2
        @test count(in((pair, -pair, pair', -pair')), moments) == 1

        h_mix = FockSpace(:cavity) ⊗ FermionSpace(:f)
        am = Destroy(h_mix, :a, 1)
        cm = FDestroy(h_mix, :c, 2)
        @test fundamental_operators(h_mix) == [am, cm]
        @test fundamental_operators(h_mix; names = [:b, :f]) == [Destroy(h_mix, :b, 1), FDestroy(h_mix, :f, 2)]
        ops2 = find_operators(h_mix, 2)
        @test am * cm in ops2 && cm' * cm in ops2 && !(cm * cm in ops2)
    end

    @testset "generator_basis in UnitaryTransform and RotatingFrame" begin
        @variables ω ω1 ω2 g t θ
        Uf = RotatingFrame(ω * c' * c, t)
        @test Uf isa UnitaryTransform{<:Any, FermionAlgebras}
        @test iszero(simplify(transform(ω * c' * c + g * (c + c'), Uf) - (g * expim(-ω * t) * c + g * expim(ω * t) * c')))
        @test iszero(simplify(conjugate(conjugate(c, Uf), inv(Uf)) - c))

        h_mix = FockSpace(:cavity) ⊗ FermionSpace(:f)
        am = Destroy(h_mix, :a, 1)
        cm = FDestroy(h_mix, :c, 2)
        Umix = RotatingFrame(ω1 * am' * am + ω2 * cm' * cm, t)
        Hmix = ω1 * am' * am + ω2 * cm' * cm + g * (am' * cm + cm' * am)
        @test iszero(
            simplify(
                transform(Hmix, Umix) -
                    (g * expim((ω1 - ω2) * t) * am' * cm + g * expim((ω2 - ω1) * t) * am * cm'),
            ),
        )
        @test iszero(simplify(conjugate(conjugate(am * cm, Umix), inv(Umix)) - am * cm))

        h_tf = NLevelSpace(:atom, 2) ⊗ FermionSpace(:f)
        σ22 = Transition(h_tf, :σ, 2, 2, 1)
        σ12 = Transition(h_tf, :σ, 1, 2, 1)
        cf = FDestroy(h_tf, :c, 2)
        Utf = RotatingFrame(ω1 * σ22 + ω2 * cf' * cf, t)
        @test iszero(simplify(conjugate(σ12 * cf', Utf) - expim((ω2 - ω1) * t) * σ12 * cf'))
        @test iszero(simplify(conjugate(conjugate(σ12 * cf', Utf), inv(Utf)) - σ12 * cf'))

        hm = MajoranaSpace(:m)
        γ1 = Majorana(hm, :γ1)
        γ2 = Majorana(hm, :γ2)
        @test_throws "odd fermion parity" UnitaryTransform(γ1, θ)
        Umaj = UnitaryTransform(im * g * γ1 * γ2 / 2, θ)
        @test iszero(simplify(conjugate(γ1, Umaj) - (cos(g * θ) * γ1 + sin(g * θ) * γ2)))
        @test iszero(simplify(conjugate(conjugate(γ1, Umaj), inv(Umaj)) - γ1))

        Uhop = UnitaryTransform(c' * d + d' * c, θ)
        @test iszero(simplify(conjugate(c, Uhop) - (cos(θ) * c - im * sin(θ) * d)))
        @test iszero(simplify(conjugate(conjugate(c, Uhop), inv(Uhop)) - c))

        misplaced = Op{ForeignRuleAlgebras}(FR_KIND, :u, 2)
        @test_throws "same site" UnitaryTransform(misplaced, θ)

        nu = Op{Union{BuiltinAlgebras, NonUnitaryAlgebra}}(NU_DESTROY, :u, 1)
        @test_throws "not skew-Hermitian" UnitaryTransform(nu * nu + nu' * nu', θ)
    end

    if isdefined(Base, :ispublic)
        @testset "public API visibility" begin
            @test Base.ispublic(SecondQuantizedAlgebra, :sorted_arguments)
            @test Base.ispublic(SecondQuantizedAlgebra, :generator_basis)
        end
    end

    @testset "presentation" begin
        @test repr(h) == "ℋ(f)"
        @test repr(c') == "c⁺"
        @test repr(c' * d) == "c⁺ * d"
        @test string(latexify(c')) == "\$c^{+}\$"
        @test string(latexify(Position(PhaseSpace(:p), :x))) == "\$\\hat{x}\$"
    end
end
