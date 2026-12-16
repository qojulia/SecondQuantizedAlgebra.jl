using SecondQuantizedAlgebra
import SecondQuantizedAlgebra: numeric_backend, numeric_basis, numeric_expect,
    numeric_zero, numeric_add_term!, numeric_superoperator, numeric_superoperator_td,
    numeric_matrix, implicit_dimensions
using QuantumOpticsBase
using Symbolics: @variables
using LinearAlgebra: diagm, dot, kron
using Test

dat(x) = dense(x).data

struct MockNumericBackend <: SecondQuantizedAlgebra.NumericBackend end
struct MockEagerOperator
    data::Matrix{ComplexF64}
end
struct MockBasis
    dims::Vector{Int}
end
struct MockKet
    basis::MockBasis
    data::Vector{ComplexF64}
end
mock_identity(n) = ComplexF64[i == j for i in 1:n, j in 1:n]
mock_destroy(n) = ComplexF64[j == i + 1 ? sqrt(Float64(i)) : 0.0 for i in 1:n, j in 1:n]
SecondQuantizedAlgebra.numeric_basis(::MockNumericBackend, ::FockSpace, cutoff) = MockBasis([Int(cutoff) + 1])
SecondQuantizedAlgebra.numeric_basis(::MockNumericBackend, h::NLevelSpace, _) = MockBasis([h.n])
function SecondQuantizedAlgebra.numeric_basis(be::MockNumericBackend, h::ProductSpace, dims)
    ds = Int[]
    for (s, d) in zip(h.spaces, dims)
        append!(ds, numeric_basis(be, s, d).dims)
    end
    return MockBasis(ds)
end
SecondQuantizedAlgebra.numeric_num_subsystems(::MockNumericBackend, b::MockBasis) = length(b.dims)
SecondQuantizedAlgebra.numeric_subbasis(::MockNumericBackend, b::MockBasis, slot::Int) =
    1 <= slot <= length(b.dims) ? b.dims[slot] : throw(ArgumentError("mock basis has no subsystem slot $slot"))
function SecondQuantizedAlgebra.numeric_operator(::MockNumericBackend, op::SecondQuantizedAlgebra.Op, n::Int)
    SecondQuantizedAlgebra.is_destroy(op) && return mock_destroy(n)
    SecondQuantizedAlgebra.is_create(op) && return Matrix{ComplexF64}(mock_destroy(n)')
    if SecondQuantizedAlgebra.is_transition(op)
        i, j = SecondQuantizedAlgebra.transition_levels(op)
        m = zeros(ComplexF64, n, n)
        m[i, j] = 1.0
        return m
    end
    return mock_identity(n)
end
function SecondQuantizedAlgebra.numeric_embed(::MockNumericBackend, b::MockBasis, slot::Int, leaf)
    before = prod(b.dims[1:(slot - 1)]; init = 1)
    after = prod(b.dims[(slot + 1):end]; init = 1)
    return kron(mock_identity(after), kron(leaf, mock_identity(before)))
end
SecondQuantizedAlgebra.numeric_identity(::MockNumericBackend, b::MockBasis) = mock_identity(prod(b.dims))
function SecondQuantizedAlgebra.numeric_assemble(::MockNumericBackend, b::MockBasis, terms)
    n = prod(b.dims)
    result = zeros(ComplexF64, n, n)
    for (coefficient, factors) in terms
        term = isempty(factors) ? mock_identity(n) : foldl(*, factors)
        result .+= coefficient .* term
    end
    return result
end
SecondQuantizedAlgebra.numeric_materialize(::MockNumericBackend, assembled, ::SecondQuantizedAlgebra.EagerOperator) =
    MockEagerOperator(assembled)
SecondQuantizedAlgebra.numeric_materialize(::MockNumericBackend, assembled::MockEagerOperator, ::SecondQuantizedAlgebra.EagerOperator) =
    assembled
SecondQuantizedAlgebra.numeric_materialize(
    ::MockNumericBackend, assembled, ::typeof(identity),
) = assembled
SecondQuantizedAlgebra.numeric_zero(::MockNumericBackend, b::MockBasis) =
    MockEagerOperator(zeros(ComplexF64, prod(b.dims), prod(b.dims)))
function SecondQuantizedAlgebra.numeric_add_term!(
        ::MockNumericBackend, b::MockBasis, acc::MockEagerOperator, coefficient::ComplexF64, factors,
    )
    term = isempty(factors) ? mock_identity(prod(b.dims)) : foldl(*, factors)
    acc.data .+= coefficient .* term
    return acc
end
SecondQuantizedAlgebra.numeric_backend(::MockBasis) = MockNumericBackend()
SecondQuantizedAlgebra.numeric_basis(b::MockBasis) = b
SecondQuantizedAlgebra.numeric_backend(::MockKet) = MockNumericBackend()
SecondQuantizedAlgebra.numeric_basis(ψ::MockKet) = ψ.basis
SecondQuantizedAlgebra.numeric_expect(::MockNumericBackend, numop::Matrix{ComplexF64}, ψ::MockKet) =
    ComplexF64(dot(ψ.data, numop, ψ.data))
SecondQuantizedAlgebra.numeric_matrix(::MockNumericBackend, op::MockEagerOperator) = op.data
function SecondQuantizedAlgebra.numeric_superoperator(::MockNumericBackend, b::MockBasis, terms)
    n = prod(b.dims)
    out = zeros(ComplexF64, n^2, n^2)
    for (c, left, right) in terms
        out .+= c .* kron(transpose(right), left)
    end
    return out
end
function SecondQuantizedAlgebra.numeric_superoperator_td(::MockNumericBackend, b::MockBasis, td_terms)
    n = prod(b.dims)
    return t -> begin
        out = zeros(ComplexF64, n^2, n^2)
        for (c, left, right) in td_terms
            val = c isa Function ? ComplexF64(c(t)) : c
            out .+= val .* kron(transpose(right), left)
        end
        out
    end
end

@testset "Numeric backend interface" begin
    @testset "third-party static backend contract" begin
        h = FockSpace(:mock)
        @qnumbers a::Destroy(h)

        eager = to_numeric(2 * a, h, 3; backend = MockNumericBackend())
        lazy = to_numeric(2 * a, h, 3; backend = MockNumericBackend(), op_type = identity)
        @test eager isa MockEagerOperator
        @test eager.data == 2 .* mock_destroy(4)
        @test lazy == eager.data

        # Direct basis and custom state dispatch
        mb = MockBasis([4])
        @test to_numeric(a' * a, mb).data ≈ diagm(0 => ComplexF64[0, 1, 2, 3])
        ψ = MockKet(mb, ComplexF64[0, 0, 1, 0])
        @test to_numeric(a' * a, ψ).data ≈ diagm(0 => ComplexF64[0, 1, 2, 3])
        @test numeric_average(a' * a, ψ) ≈ 2.0
        @test numeric_average(average(a' * a), ψ) ≈ 2.0
        @test SecondQuantizedAlgebra.expect(a' * a, ψ) ≈ 2.0

        # Eager indexed sums via public 5-arg numeric_add_term! and explicit sites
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

        # Time-dependent superoperator via numeric_superoperator_td
        @variables κ
        L_td = κ * dissipator(a)
        S_td = to_numeric(L_td, h, 2; backend = MockNumericBackend(), time_parameter = Dict(κ => t -> 2.0 * t))
        S_static = to_numeric(dissipator(a), h, 2; backend = MockNumericBackend())
        @test S_td(1.5) ≈ 3.0 * S_static
    end

    @testset "public backend hooks and product dims validation" begin
        b = FockBasis(3)
        ψ = fockstate(b, 0)
        @test numeric_backend(ψ) isa QuantumOpticsBackend
        @test numeric_basis(ψ) == b
        @test SecondQuantizedAlgebra.numeric_num_subsystems(QuantumOpticsBackend(), b) == 1

        h = FockSpace(:a) ⊗ FockSpace(:b)
        a = Destroy(h, :a, 1)
        @test_throws ArgumentError to_numeric(a, h, [2]; backend = QuantumOpticsBackend())
        @test_throws ArgumentError to_numeric(a, h, [2, 3, 99]; backend = QuantumOpticsBackend())
        @test_throws "to_numeric" to_numeric(a, :not_a_basis)
        @test_throws "numeric_average" numeric_average(a, :not_a_state)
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
