using ExactScalars
using ExactScalars: ExactScalar, ExactLU, ExactLDLT, charpoly, expim, is_native,
    native_scalar, rref, to_cnum, to_float_scalar, to_num
using Symbolics: Symbolics, @variables
using LinearAlgebra: SingularException, det, tr, dot, norm, rank, nullspace, rmul!, lmul!,
    Symmetric, Hermitian, issymmetric, ishermitian, lu, ldlt
using Test

to_complex(c::ExactScalar) = is_native(c) ? to_float_scalar(native_scalar(c)) :
    ComplexF64(Symbolics.value(real(to_num(c))), Symbolics.value(imag(to_num(c))))

@testset "Coefficient linear algebra" begin
    @testset "determinant expands by minors" begin
        @variables x y z θ

        @test isequal(det(reshape(ExactScalar[to_cnum(x)], 1, 1)), to_cnum(x))
        @test isequal(det(ExactScalar[to_cnum(x) to_cnum(y); to_cnum(0) to_cnum(2)]), to_cnum(2x))
        @test isequal(det(ExactScalar[to_cnum(x) to_cnum(1); to_cnum(2) to_cnum(y)]), to_cnum(x * y - 2))
        @test isequal(
            det(
                ExactScalar[
                    to_cnum(x) to_cnum(1) to_cnum(0)
                    to_cnum(0) to_cnum(y) to_cnum(2)
                    to_cnum(3) to_cnum(0) to_cnum(z)
                ],
            ),
            to_cnum(x * y * z + 6),
        )
        @test iszero(det(ExactScalar[to_cnum(x) to_cnum(y); to_cnum(x) to_cnum(y)]))
        @test_throws DimensionMismatch det(ExactScalar[to_cnum(x) to_cnum(y)])

        # The expansion must agree with the pivoted LU that plain numbers take.
        numeric = ComplexF64[1 2 3 4; 5 1 6 7; 8 9 1 2; 3 4 5 1]
        symbolic = ExactScalar[to_cnum(numeric[i, j]) for i in axes(numeric, 1), j in axes(numeric, 2)]
        @test to_complex(det(symbolic)) ≈ det(numeric)

        # Four rows exercise the recursion past the hand-written 1x1 and 2x2 bases.
        @test isequal(
            det(
                ExactScalar[
                    to_cnum(x) to_cnum(1) to_cnum(0) to_cnum(0)
                    to_cnum(0) to_cnum(y) to_cnum(1) to_cnum(0)
                    to_cnum(0) to_cnum(0) to_cnum(x) to_cnum(1)
                    to_cnum(1) to_cnum(0) to_cnum(0) to_cnum(y)
                ],
            ),
            to_cnum(x^2 * y^2 - 1),
        )

        # Lower triangular takes the diagonal-product short circuit.
        @test isequal(
            det(
                ExactScalar[
                    to_cnum(x) to_cnum(0) to_cnum(0)
                    to_cnum(1) to_cnum(y) to_cnum(0)
                    to_cnum(2) to_cnum(3) to_cnum(z)
                ],
            ),
            to_cnum(x * y * z),
        )

        # Exact phases cancel through the expansion instead of expanding to trigonometry.
        @test isone(det(ExactScalar[expim(θ) to_cnum(0); to_cnum(0) expim(-θ)]))

        # 5x5 and 7x7 determinants exercise O(n^4) Bird algorithm cleanly
        numeric5 = ComplexF64[
            2 1 0 3 1
            1 3 2 0 1
            0 1 4 2 0
            2 0 1 5 2
            1 2 0 1 3
        ]
        sym5 = ExactScalar[to_cnum(numeric5[i, j]) for i in 1:5, j in 1:5]
        @test to_complex(det(sym5)) ≈ det(numeric5)
        @test isequal(det(sym5), ExactScalar(round(Int, real(det(numeric5)))))

        @variables a b
        M7 = fill(to_cnum(0), 7, 7)
        for i in 1:7
            M7[i, i] = to_cnum(a)
            M7[i, mod1(i + 1, 7)] = to_cnum(b)
        end
        @test isequal(det(M7), to_cnum(a^7 + b^7))

        @test isequal(tr(ExactScalar[to_cnum(x) to_cnum(1); to_cnum(2) to_cnum(y)]), to_cnum(x + y))
    end

    @testset "adjoint and transpose of a coefficient" begin
        @variables x y θ

        @test isequal(transpose(to_cnum(x)), to_cnum(x))
        @test isequal(adjoint(to_cnum(x)), conj(to_cnum(x)))
        @test isequal(to_cnum(2im)', to_cnum(-2im))
        @test isequal(expim(θ)', expim(-θ))

        A = ExactScalar[to_cnum(x) to_cnum(im); to_cnum(0) to_cnum(y)]
        @test isequal(transpose(A), ExactScalar[to_cnum(x) to_cnum(0); to_cnum(im) to_cnum(y)])
        @test isequal(A', ExactScalar[to_cnum(x) to_cnum(0); to_cnum(-im) to_cnum(y)])
        @test isequal((A')', A)
        @test issymmetric(ExactScalar[to_cnum(x) to_cnum(1); to_cnum(1) to_cnum(y)])
        @test ishermitian(ExactScalar[to_cnum(x) to_cnum(im); to_cnum(-im) to_cnum(y)])

        # The canonicality condition the `Bogoliubov` docstring states, written as written.
        @variables u v
        S = ExactScalar[to_cnum(u) to_cnum(v); to_cnum(v) to_cnum(u)]
        J = ExactScalar[to_cnum(1) to_cnum(0); to_cnum(0) to_cnum(-1)]
        @test isequal(
            S * J * S',
            ExactScalar[to_cnum(u^2 - v^2) to_cnum(0); to_cnum(0) to_cnum(v^2 - u^2)],
        )
    end

    @testset "inner products and norms" begin
        @variables x y θ

        # `dot` conjugates its first argument.
        @test isequal(dot(to_cnum(im), to_cnum(2)), to_cnum(-2im))
        @test isequal(dot(to_cnum(im), 2), to_cnum(-2im))
        @test isequal(dot(im, to_cnum(2)), to_cnum(-2im))
        @test isequal(dot(ExactScalar[to_cnum(x), to_cnum(y)], ExactScalar[to_cnum(x), to_cnum(y)]), to_cnum(x^2 + y^2))

        # `norm` is exact where `abs` is, and refuses where a magnitude has no order.
        @test to_complex(to_cnum(norm(ExactScalar[to_cnum(3), to_cnum(4)]))) ≈ 5
        @test isone(to_cnum(norm(ExactScalar[expim(θ)])))
        @test_throws MethodError norm(ExactScalar[to_cnum(x)])
    end

    @testset "symmetric and hermitian wrappers" begin
        @variables x y

        @test isequal(
            Matrix(Symmetric(ExactScalar[to_cnum(x) to_cnum(1); to_cnum(1) to_cnum(y)])),
            ExactScalar[to_cnum(x) to_cnum(1); to_cnum(1) to_cnum(y)],
        )
        @test isequal(
            Matrix(Hermitian(ExactScalar[to_cnum(x) to_cnum(im); to_cnum(-im) to_cnum(y)])),
            ExactScalar[to_cnum(x) to_cnum(im); to_cnum(-im) to_cnum(y)],
        )
    end

    @testset "a coefficient broadcasts as a scalar" begin
        @variables x y

        A = ExactScalar[to_cnum(x) to_cnum(1); to_cnum(2) to_cnum(y)]
        doubled = ExactScalar[to_cnum(2x) to_cnum(2); to_cnum(4) to_cnum(2y)]

        @test isequal(A .* to_cnum(2), doubled)
        @test isequal(to_cnum(2) .* A, doubled)
        @test isequal(A .+ to_cnum(1), ExactScalar[to_cnum(x + 1) to_cnum(2); to_cnum(3) to_cnum(y + 1)])
        @test isequal(rmul!(copy(A), to_cnum(2)), doubled)
        @test isequal(lmul!(to_cnum(2), copy(A)), doubled)
    end

    @testset "ExactLU, \\, inv, rref, rank & nullspace" begin
        @variables x::Real y::Real z::Real a::Real b::Real c::Real d::Real

        # Symbolic 3x3 exact LU factorization: A[p, :] == L * U and det agrees.
        A3 = ExactScalar[
            to_cnum(x) to_cnum(1) to_cnum(0)
            to_cnum(2) to_cnum(y) to_cnum(1)
            to_cnum(0) to_cnum(3) to_cnum(z)
        ]
        F = lu(A3)
        @test F isa ExactLU
        @test isequal(A3[F.p, :], F.L * F.U)
        @test isequal(F.det, det(A3))
        @test isequal(F.det, to_cnum(x * y * z - 3x - 2z))

        # Exact solve, \, F \ b, F \ B, and inv on symbolic 3x3 and 4x4 matrices.
        rhs = ExactScalar[to_cnum(a), to_cnum(b), to_cnum(c)]
        sol = A3 \ rhs
        @test isequal(A3 * sol, rhs)
        @test isequal(F \ rhs, sol)
        @test_throws DimensionMismatch F \ ExactScalar[to_cnum(a), to_cnum(b)]

        invA3 = inv(A3)
        I3 = ExactScalar[i == j ? ExactScalar(1) : ExactScalar(0) for i in 1:3, j in 1:3]
        @test isequal(A3 * invA3, I3)
        @test isequal(invA3 * A3, I3)
        @test isequal(A3 \ I3, invA3)
        @test isequal(F \ I3, invA3)

        # 4x4 symbolic Bareiss solve & det.
        A4 = ExactScalar[
            to_cnum(x) to_cnum(1) to_cnum(0) to_cnum(0)
            to_cnum(0) to_cnum(y) to_cnum(1) to_cnum(0)
            to_cnum(0) to_cnum(0) to_cnum(x) to_cnum(1)
            to_cnum(1) to_cnum(0) to_cnum(0) to_cnum(y)
        ]
        F4 = lu(A4)
        @test isequal(A4[F4.p, :], F4.L * F4.U)
        @test isequal(F4.det, to_cnum(x^2 * y^2 - 1))
        invA4 = inv(A4)
        I4 = ExactScalar[i == j ? ExactScalar(1) : ExactScalar(0) for i in 1:4, j in 1:4]
        @test isequal(A4 * invA4, I4)

        # Singular matrix throws SingularException and has exact nullspace & rank.
        S = ExactScalar[
            to_cnum(1) to_cnum(2) to_cnum(x)
            to_cnum(2) to_cnum(4) to_cnum(2x)
            to_cnum(3) to_cnum(6) to_cnum(3x)
        ]
        @test_throws SingularException S \ rhs
        @test_throws SingularException lu(S) \ rhs
        @test_throws SingularException inv(S)
        @test iszero(lu(S).det)
        @test rank(S) == 1
        N = nullspace(S)
        @test size(N) == (3, 2)
        @test all(iszero, S * N)

        # Rank-2 symbolic 3x3 matrix.
        S2 = ExactScalar[
            to_cnum(1) to_cnum(0) to_cnum(x)
            to_cnum(0) to_cnum(1) to_cnum(y)
            to_cnum(1) to_cnum(1) to_cnum(x + y)
        ]
        R, pivots, _ = rref(S2)
        @test pivots == [1, 2]
        @test rank(S2) == 2
        N2 = nullspace(S2)
        @test size(N2) == (3, 1)
        @test all(iszero, S2 * N2)
        @test isequal(N2[:, 1], ExactScalar[-to_cnum(x), -to_cnum(y), ExactScalar(1)])
    end

    @testset "Samuelson-Berkowitz charpoly and Cayley-Hamilton" begin
        @variables λ::Real a::Real b::Real c::Real d::Real x::Real y::Real

        # 2x2 symbolic characteristic polynomial.
        M2 = ExactScalar[to_cnum(a) to_cnum(b); to_cnum(c) to_cnum(d)]
        p2 = charpoly(M2)
        @test length(p2) == 3
        @test isequal(p2[1], det(M2))
        @test isequal(p2[2], -tr(M2))
        @test isone(p2[3])
        @test isequal(charpoly(M2, λ), to_cnum(λ^2 - (a + d) * λ + a * d - b * c))

        # 3x3 Cayley-Hamilton: p(M3) == 0.
        M3 = ExactScalar[
            to_cnum(x) to_cnum(1) to_cnum(0)
            to_cnum(2) to_cnum(y) to_cnum(im)
            to_cnum(0) to_cnum(-im) to_cnum(1)
        ]
        p3 = charpoly(M3)
        @test length(p3) == 4
        @test isequal(p3[1], -det(M3))
        @test isequal(p3[3], -tr(M3))
        @test isone(p3[4])
        I3 = ExactScalar[i == j ? ExactScalar(1) : ExactScalar(0) for i in 1:3, j in 1:3]
        ch3 = p3[1] .* I3 + p3[2] .* M3 + p3[3] .* (M3 * M3) + p3[4] .* (M3 * M3 * M3)
        @test all(iszero, ch3)

        # 4x4 numerical/symbolic matrix.
        M4 = ExactScalar[
            to_cnum(x) to_cnum(1) to_cnum(0) to_cnum(0)
            to_cnum(0) to_cnum(y) to_cnum(1) to_cnum(0)
            to_cnum(0) to_cnum(0) to_cnum(x) to_cnum(1)
            to_cnum(1) to_cnum(0) to_cnum(0) to_cnum(y)
        ]
        p4 = charpoly(M4)
        @test isequal(p4[1], det(M4))
        @test isequal(p4[4], -tr(M4))
        @test isone(p4[5])
    end

    @testset "Exact Hermitian LDL' factorization (1x1 and 2x2 Bunch-Kaufman)" begin
        @variables κ::Real γ::Real g::Real Δ::Real

        # Symbolic 2x2 Hermitian Kossakowski matrix: zero sqrt!
        K = ExactScalar[
            to_cnum(κ) to_cnum(g) + im * to_cnum(Δ)
            to_cnum(g) - im * to_cnum(Δ) to_cnum(γ)
        ]
        F = ldlt(K)
        @test F isa ExactLDLT
        @test isequal(K[F.p, F.p], F.L * F.D * F.L')
        @test F.block_sizes == [1, 1]
        @test isequal(F.D[1, 1] * F.D[2, 2], det(K))
        Fh = ldlt(Hermitian(K))
        @test isequal(K[Fh.p, Fh.p], Fh.L * Fh.D * Fh.L')

        # Zero-diagonal indefinite Pauli σ_y: exercises 2x2 Bunch-Kaufman pivot with zero sqrt!
        σy = ExactScalar[ExactScalar(0) ExactScalar(-im); ExactScalar(im) ExactScalar(0)]
        Fy = ldlt(σy)
        @test isequal(σy[Fy.p, Fy.p], Fy.L * Fy.D * Fy.L')
        @test Fy.block_sizes == [2]

        # 3x3 Hermitian indefinite with zero diagonal block + third row/col coupling.
        H3 = ExactScalar[
            ExactScalar(0) to_cnum(g) to_cnum(1)
            to_cnum(g) ExactScalar(0) to_cnum(im)
            to_cnum(1) to_cnum(-im) ExactScalar(0)
        ]
        F3 = ldlt(H3)
        @test isequal(H3[F3.p, F3.p], F3.L * F3.D * F3.L')
        @test 2 in F3.block_sizes

        # Rank-deficient PSD matrix (singular Kossakowski matrix).
        K_sing = ExactScalar[
            to_cnum(κ) to_cnum(κ)
            to_cnum(κ) to_cnum(κ)
        ]
        Fs = ldlt(K_sing)
        @test isequal(K_sing[Fs.p, Fs.p], Fs.L * Fs.D * Fs.L')
        @test iszero(Fs.D[2, 2])

        # Non-Hermitian matrix is rejected.
        @test_throws ArgumentError ldlt(ExactScalar[ExactScalar(1) ExactScalar(2); ExactScalar(3) ExactScalar(4)])
        @test_throws ArgumentError ldlt(ExactScalar[ExactScalar(im) ExactScalar(0); ExactScalar(0) ExactScalar(1)])
    end
end
