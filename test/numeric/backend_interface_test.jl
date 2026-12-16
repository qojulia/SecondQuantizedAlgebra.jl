using SecondQuantizedAlgebra
import SecondQuantizedAlgebra: numeric_backend, numeric_basis, numeric_subbases,
    ReverseKron, to_numeric_master
import QuantumInterface: Basis
import QuantumToolbox as QTB
import SciMLOperators as SO
using QuantumOpticsBase
using SparseArrays: SparseMatrixCSC
using Symbolics: @variables
using LinearAlgebra: diagm, dot, I
using Test

dat(x) = dense(x).data

struct MockNumericBackend <: SecondQuantizedAlgebra.NumericBackend end
struct MockEagerOperator
    data::Matrix{ComplexF64}
end
struct MockSuperOperator
    data::Matrix{ComplexF64}
end
struct MockBasis
    dims::Vector{Int}
end
struct MockKet
    basis::MockBasis
    data::Vector{ComplexF64}
end

SecondQuantizedAlgebra.numeric_kron_order(::MockNumericBackend) = ReverseKron()
SecondQuantizedAlgebra.numeric_basis(::MockNumericBackend, ::FockSpace, cutoff) = MockBasis([Int(cutoff) + 1])
SecondQuantizedAlgebra.numeric_basis(::MockNumericBackend, h::NLevelSpace, _) = MockBasis([h.n])
SecondQuantizedAlgebra.numeric_basis(::MockNumericBackend, ::PauliSpace, _) = MockBasis([2])
SecondQuantizedAlgebra.numeric_basis(::MockNumericBackend, ::SpinSpace, s) = MockBasis([Int(2s + 1)])
SecondQuantizedAlgebra.numeric_basis(::MockNumericBackend, ::PhaseSpace, cutoff) = MockBasis([Int(cutoff) + 1])
function SecondQuantizedAlgebra.numeric_basis(be::MockNumericBackend, h::ProductSpace, dims)
    ds = Int[]
    for (s, d) in zip(h.spaces, dims)
        append!(ds, numeric_basis(be, s, d).dims)
    end
    return MockBasis(ds)
end
SecondQuantizedAlgebra.numeric_subbases(::MockNumericBackend, b::MockBasis) = b.dims
SecondQuantizedAlgebra.numeric_wrap(::MockNumericBackend, ::MockBasis, data::SparseMatrixCSC{ComplexF64, Int}) =
    MockEagerOperator(Matrix(data))
SecondQuantizedAlgebra.numeric_wrap_superoperator(::MockNumericBackend, ::MockBasis, data::SparseMatrixCSC{ComplexF64, Int}) =
    MockSuperOperator(Matrix(data))
SecondQuantizedAlgebra.numeric_matrix(::MockNumericBackend, op::MockEagerOperator) = op.data
SecondQuantizedAlgebra.numeric_backend(::Union{MockBasis, MockKet}) = MockNumericBackend()
SecondQuantizedAlgebra.numeric_basis(b::MockBasis) = b
SecondQuantizedAlgebra.numeric_basis(ψ::MockKet) = ψ.basis
SecondQuantizedAlgebra.numeric_expect(::MockNumericBackend, op::MockEagerOperator, ψ::MockKet) =
    ComplexF64(dot(ψ.data, op.data, ψ.data))
function SecondQuantizedAlgebra.numeric_time_dependent(
        ::MockNumericBackend, ::MockBasis, coeffs, ops,
    )
    return t -> sum(
        (c isa Function ? ComplexF64(c(t)) : c) * op.data
            for (c, op) in zip(coeffs, ops)
    )
end
SecondQuantizedAlgebra.numeric_scaled_td(::MockNumericBackend, op::MockEagerOperator, f) =
    t -> ComplexF64(f(t)) * op.data

# Minimal 2-hook raw-matrix backend: inherits sparse defaults for operators, superoperators, and expect.
struct RawMatrixBackend <: SecondQuantizedAlgebra.NumericBackend end
SecondQuantizedAlgebra.numeric_basis(::RawMatrixBackend, ::FockSpace, cutoff) = (Int(cutoff) + 1,)
SecondQuantizedAlgebra.numeric_basis(::RawMatrixBackend, h::NLevelSpace, _) = (Int(h.n),)
SecondQuantizedAlgebra.numeric_basis(::RawMatrixBackend, ::PauliSpace, _) = (2,)
SecondQuantizedAlgebra.numeric_basis(be::RawMatrixBackend, h::ProductSpace, dims) =
    ntuple(i -> only(numeric_basis(be, h.spaces[i], dims[i])), length(h.spaces))
SecondQuantizedAlgebra.numeric_subbases(::RawMatrixBackend, dims::Tuple{Vararg{Int}}) = dims
SecondQuantizedAlgebra.numeric_backend(::Vector{ComplexF64}) = RawMatrixBackend()
SecondQuantizedAlgebra.numeric_basis(v::Vector{ComplexF64}) = (length(v),)

# Third-party QuantumInterface.Basis subtype to verify zero-kwarg `to_numeric(op, ::Basis)` dispatch.
struct CustomQIBasis <: Basis
    shape::Vector{Int}
end
Base.length(b::CustomQIBasis) = only(b.shape)
SecondQuantizedAlgebra.numeric_backend(::CustomQIBasis) = MockNumericBackend()
SecondQuantizedAlgebra.numeric_basis(b::CustomQIBasis) = MockBasis(b.shape)

struct WrongLeafBackend <: SecondQuantizedAlgebra.NumericBackend end
SecondQuantizedAlgebra.numeric_basis(::WrongLeafBackend, ::FockSpace, cutoff) = (Int(cutoff) + 1,)
SecondQuantizedAlgebra.numeric_subbases(::WrongLeafBackend, dims::Tuple{Vararg{Int}}) = dims
SecondQuantizedAlgebra.numeric_operator(
    ::WrongLeafBackend, ::SecondQuantizedAlgebra.FockAlgebra, ::SecondQuantizedAlgebra.Op, dim::Int,
) = ones(ComplexF64, dim + 1, dim)

@testset "Numeric backend interface" begin
    @testset "wrong-sized local matrices are rejected" begin
        a = Destroy(FockSpace(:c), :a)
        @test_throws DimensionMismatch to_numeric(a, FockSpace(:c), 2; backend = WrongLeafBackend())
        @test_throws DimensionMismatch to_numeric(a' * a + a, FockSpace(:c), 2; backend = WrongLeafBackend())
    end

    @testset "third-party wrapped backend contract" begin
        h = FockSpace(:mock)
        @qnumbers a::Destroy(h)

        eager = to_numeric(2 * a, h, 3; backend = MockNumericBackend())
        lazy = to_numeric(2 * a, h, 3; backend = MockNumericBackend(), op_type = identity)
        @test eager isa MockEagerOperator
        expected_destroy = ComplexF64[j == i + 1 ? sqrt(Float64(i)) : 0.0 for i in 1:4, j in 1:4]
        @test eager.data == 2 .* expected_destroy
        # Without `numeric_lazy`, `op_type = identity` falls back cleanly to eager `numeric_wrap`.
        @test lazy isa MockEagerOperator
        @test lazy.data == eager.data

        # Custom `numeric_matrix` used for user-supplied operator substitutions, with size check.
        custom_a = MockEagerOperator(2 .* expected_destroy)
        @test to_numeric(a' * a, h, 3; backend = MockNumericBackend(), operators = Dict(a => custom_a)).data ≈
            4 .* (expected_destroy' * expected_destroy)
        @test_throws DimensionMismatch to_numeric(
            a + a', h, 3; backend = MockNumericBackend(),
            operators = Dict(a => MockEagerOperator(zeros(ComplexF64, 2, 2))),
        )

        # Formal operator functions work automatically via core sparse matrices + numeric_wrap.
        @test to_numeric(cos(a' * a), h, 3; backend = MockNumericBackend()).data ≈
            diagm(0 => cos.(ComplexF64[0, 1, 2, 3]))

        # Direct basis and custom state dispatch
        mb = MockBasis([4])
        @test to_numeric(a' * a, mb).data ≈ diagm(0 => ComplexF64[0, 1, 2, 3])
        ψ = MockKet(mb, ComplexF64[0, 0, 1, 0])
        @test to_numeric(a' * a, ψ).data ≈ diagm(0 => ComplexF64[0, 1, 2, 3])
        @test numeric_average(a' * a, ψ) ≈ 2.0
        @test numeric_average(average(a' * a), ψ) ≈ 2.0
        @test SecondQuantizedAlgebra.expect(a' * a, ψ) ≈ 2.0

        # Zero-kwarg `to_numeric(op, ::Basis)` respects `numeric_backend(b)` for custom Basis subtypes.
        cb = CustomQIBasis([4])
        @test to_numeric(a, cb) isa MockEagerOperator
        @test to_numeric(a' * a, cb) isa MockEagerOperator
        @test to_numeric(a' * a, cb).data ≈ diagm(0 => ComplexF64[0, 1, 2, 3])

        # Streaming indexed sums work automatically without extra hooks.
        ha = NLevelSpace(:atom, 2)
        hi = FockSpace(:c) ⊗ ha
        ac = Destroy(hi, :a, 1)
        i = Index(hi, :i, 2, 2)
        σi = IndexedOperator(Transition(hi, :σ, 2, 2, 2), i)
        H_idx = ac' * ac + Σ(σi, i)
        res = to_numeric(
            H_idx, FockSpace(:c) ⊗ ha ⊗ ha, (2, 2, 2);
            backend = MockNumericBackend(), sites = Dict(1 => [1], 2 => [2, 3]),
        )
        @test res isa MockEagerOperator
        @test size(res.data) == (12, 12)

        # Time-dependent operator, superoperator, and collapse operator hooks
        @variables κ
        H_td = κ * a' * a
        Op_td = to_numeric(H_td, h, 2; backend = MockNumericBackend(), time_parameter = Dict(κ => t -> 2.0 * t))
        @test Op_td(1.5) ≈ 3.0 * to_numeric(a' * a, h, 2; backend = MockNumericBackend()).data

        L_td = κ * dissipator(a)
        S_td = to_numeric(L_td, h, 2; backend = MockNumericBackend(), time_parameter = Dict(κ => t -> 2.0 * t))
        S_static = to_numeric(dissipator(a), h, 2; backend = MockNumericBackend())
        @test S_static isa MockSuperOperator
        @test S_td(1.5) ≈ 3.0 * S_static.data

        # to_numeric_master works automatically via core sparse matrices + numeric_wrap / numeric_scaled_td
        L = hamiltonian_action(a' * a) + 4 * dissipator(a)
        H_m, c_ops = to_numeric_master(L, h, 3; backend = MockNumericBackend())
        @test H_m isa MockEagerOperator
        @test only(c_ops).data ≈ 2 .* expected_destroy
        _, td_c_ops = to_numeric_master(
            κ * dissipator(a), h, 3; backend = MockNumericBackend(), time_parameter = Dict(κ => t -> 4.0),
        )
        @test only(td_c_ops)(0.5) ≈ 2 .* expected_destroy
    end

    @testset "minimal raw-matrix backend (2 hooks)" begin
        h = FockSpace(:c) ⊗ PauliSpace(:q)
        @qnumbers a::Destroy(h, 1) σx::Pauli(h, 1, 2)
        M = to_numeric(a' * a + σx, h, (2, 2); backend = RawMatrixBackend())
        @test M isa SparseMatrixCSC{ComplexF64, Int}
        # ForwardKron puts subsystem 1 on the left: kron(n_op, I_2) + kron(I_3, σx).
        expected_M = kron(diagm(0 => ComplexF64[0, 1, 2]), Matrix{ComplexF64}(I, 2, 2)) +
            kron(Matrix{ComplexF64}(I, 3, 3), ComplexF64[0 1; 1 0])
        @test Matrix(M) ≈ expected_M

        # Raw-vector `numeric_expect` and `numeric_average` for both single vector and vector of vectors.
        hf = FockSpace(:f)
        af = Destroy(hf, :a)
        v1 = ComplexF64[0, 1, 0]
        v2 = ComplexF64[0, 0, 1]
        @test numeric_average(af' * af, v1) ≈ 1.0
        @test numeric_average(af' * af, [v1, v2]) ≈ ComplexF64[1.0, 2.0]

        L = hamiltonian_action(a' * a) + dissipator(a)
        S = to_numeric(L, h, (2, 2); backend = RawMatrixBackend())
        @test S isa SparseMatrixCSC{ComplexF64, Int}
        @test size(S) == (36, 36)
        @variables κ
        @test_throws ArgumentError to_numeric(κ * a' * a, h, (2, 2); backend = RawMatrixBackend(), time_parameter = Dict(κ => t -> t))
        @test_throws ArgumentError to_numeric_master(κ * dissipator(a), h, (2, 2); backend = RawMatrixBackend(), time_parameter = Dict(κ => t -> 1.0))
        # Product dims validated in core before calling backend's `numeric_basis`.
        @test_throws ArgumentError to_numeric(a, h, (2,); backend = RawMatrixBackend())
    end

    @testset "public backend hooks, basis validation, and sites forwarding" begin
        b = FockBasis(3)
        ψ = fockstate(b, 0)
        @test numeric_backend(ψ) isa QuantumOpticsBackend
        @test numeric_basis(ψ) == b
        @test numeric_subbases(QuantumOpticsBackend(), b) == (b,)

        # Offset FockBasis and mismatched QOB basis checks
        h = FockSpace(:c)
        a = Destroy(h, :a)
        boff = FockBasis(5, 2)
        @test to_numeric(a, boff) == destroy(boff)
        @test to_numeric(Position(PhaseSpace(:x), :x), boff) ≈ (destroy(boff) + create(boff)) / sqrt(2)
        @test_throws ArgumentError to_numeric(a, SpinBasis(1 // 2))
        @test_throws ArgumentError to_numeric(Position(PhaseSpace(:x), :x), NLevelBasis(3))
        @test_throws ArgumentError to_numeric(Pauli(PauliSpace(:p), :σ, 1), SpinBasis(1))

        # Wrong-sized operator substitution rejected on QOB composite bases
        hcomp = FockSpace(:a) ⊗ NLevelSpace(:b, 2)
        ac = Destroy(hcomp, :a, 1)
        σc = Transition(hcomp, :σ, 1, 2, 2)
        bcomp = FockBasis(2) ⊗ NLevelBasis(2)
        @test_throws DimensionMismatch to_numeric(ac + σc, bcomp; operators = Dict(ac => destroy(FockBasis(2))))

        # Positional sites form forwards kwargs for Op, QExpr, and NumericMap
        ha = NLevelSpace(:atom, 2)
        i = Index(ha, :i, 2, ha)
        σi = IndexedOperator(Transition(ha, :σ, 2, 2), i)
        bb = NLevelBasis(2) ⊗ NLevelBasis(2)
        sites = Dict(1 => [1, 2])
        @test to_numeric(Transition(ha, :σ, 2, 2), bb, Dict(1 => [2])) == embed(bb, 2, transition(NLevelBasis(2), 2, 2))
        @test to_numeric(cos(Σ(σi, i)), bb, sites).data ≈ cos(Matrix(to_numeric(Σ(σi, i), bb, sites).data))
        Lidx = Σ(dissipator(σi), i)
        @test to_numeric(Lidx, bb, sites; op_type = dense).data isa Matrix
        @variables κ
        @test_throws ArgumentError to_numeric(κ * Lidx, bb, sites; time_parameter = Dict(κ => t -> 1.0))

        # QuantumToolbox superoperator supports op_type = SO.concretize
        Lqtb = to_numeric(dissipator(a), h, 2; backend = QuantumToolboxBackend(), op_type = SO.concretize)
        @test Lqtb isa SparseMatrixCSC{ComplexF64, Int}
        @test Lqtb == to_numeric(dissipator(a), h, 2; backend = QuantumToolboxBackend()).data

        hp = FockSpace(:a) ⊗ FockSpace(:b)
        ap = Destroy(hp, :a, 1)
        @test_throws ArgumentError to_numeric(ap, hp, [2]; backend = QuantumOpticsBackend())
        @test_throws ArgumentError to_numeric(ap, hp, [2, 3, 99]; backend = QuantumOpticsBackend())
        @test_throws "to_numeric" to_numeric(ap, :not_a_basis)
        @test_throws "numeric_average" numeric_average(ap, :not_a_state)
    end

    @testset "HilbertSpace form (uniform entry)" begin
        h = FockSpace(:fock)
        @qnumbers a::Destroy(h)
        b = FockBasis(7)
        ψ = coherentstate(b, 0.2 + 0.1im)

        @test dat(to_numeric(a' * a, h, 7; backend = QuantumOpticsBackend())) ==
            dat(to_numeric(a' * a, b))
        @test numeric_average(a' * a, ψ) ≈
            expect(to_numeric(a' * a, h, 7; backend = QuantumOpticsBackend()), ψ)

        hp = FockSpace(:c) ⊗ NLevelSpace(:atom, 3, 1)
        ap = Destroy(hp, :a, 1)
        σp = Transition(hp, :σ, 1, 2, 2)
        bp = FockBasis(4) ⊗ NLevelBasis(3)
        @test dat(to_numeric(ap' * σp, hp, (4, 3); backend = QuantumOpticsBackend())) ==
            dat(to_numeric(ap' * σp, bp))
    end
end
