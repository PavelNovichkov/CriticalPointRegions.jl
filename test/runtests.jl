using Nemo: QQ, evaluate, polynomial_ring
using CriticalPointRegions
import CriticalPointRegions as CPR
using Test

# One-loop equal-mass bubble near threshold, q² = 4 − 4y: a facet region with two
# master integrals and the potential region, a quadratic pinch, with one.
_, (x1, x2), (y,) = polynomial_ring(QQ, :x => 1:2, [:y])
bubble = x1 + x2 + (x1 + x2)^2 - (4 - 4y) * x1 * x2

# Soft post-Minkowskian box, u₁·u₂ = 1 + λ: two hidden points swapped by λ → e^{2πi}λ.
# Its pinch x₃ = x₄ is positive, the pinch x₃ = −x₄ of the crossed box is not.
_, (z1, z2, z3, z4), (λ,) = polynomial_ring(QQ, :x => 1:4, [:λ])
box = z1 + z2 + z1 * z2 + z3^2 + z4^2 - 2 * (1 + λ) * z3 * z4
crossed_box = z1 + z2 + z1 * z2 + z3^2 + z4^2 + 2 * (1 + λ) * z3 * z4

@testset "CriticalPointRegions.jl" begin
    include("AquaTest.jl")
    include("ExplicitImportsTest.jl")

    @testset "Family" begin
        f = Family(bubble, y)
        @test f.x == [x1, x2]
        @test length(f.ν) == 2
        @test_throws ArgumentError Family(bubble, x1 + 1)              # λ not a generator
        @test_throws ArgumentError Family(x1 + x1 * y, y)              # G lacks x₂
        @test_throws DimensionMismatch Family(bubble, y; ν=[1.0])
    end

    @testset "count_critical_points" begin
        @test CPR.count_critical_points(evaluate(bubble, [y], [0]), [x1, x2]) == 2
        @test CPR.count_critical_points(x1 + x2 + (x1 + x2)^2 - 3 * x1 * x2, [x1, x2]) == 3
    end

    @testset "polyhedral start with fixed seeds" begin
        f = Family(box, λ)
        @test CPR.critical_points(f, 0.3) == CPR.critical_points(f, 0.3)
    end

    @testset "face-twist guard" begin
        # The hard region of the bubble claiming three points, its face twist has two.
        face = evaluate(bubble, [y], [0])
        wrong = Region(QQ.([0, 0]), QQ(0), QQ(0), QQ(0), 3, true, [[1], [2], [3]], face, [])
        @test_throws ErrorException CPR.check_face_twist(Family(bubble, y), wrong)
    end

    @testset "orders as multiples of 1/q, extrapolation to λ = 0" begin
        @test CPR.on_lattice([0.4999, 0.5003], 2; tol=0.01) == QQ(1, 2)
        @test isnothing(CPR.on_lattice([0.45, 0.5003], 2; tol=0.01))
        s = [inv(big(2))^k for k in 1:4]
        c, δc = CPR.extrapolate_to_zero(s, 3 .+ 2s .- s .^ 2)    # exact for a quadratic
        @test c ≈ 3 && abs(δc) < 1e-60
    end

    @testset "simplex" begin
        # x + y is maximal under x + 2y ≤ 4, 3x + y ≤ 6 where both constraints are tight.
        @test CPR.simplex([1 2; 3 1], [4, 6], [1, 1]) == [8//5, 6//5]
        # x₁² − x₁x₂ and x₁x₂ + x₂ have a one-signed sum, x₁² − x₁x₂ alone has none.
        c = CPR.one_signed_multipliers([x1^2 - x1 * x2, x1 * x2 + x2])
        @test CPR.one_signed(sum(c .* [x1^2 - x1 * x2, x1 * x2 + x2]))
        @test iszero(CPR.one_signed_multipliers([x1^2 - x1 * x2]))
    end

    @testset "positivity" begin
        potential = (; w=QQ.([0, 0, -1//2, -1//2]), g=QQ(0), h=QQ(-1))
        @test isnothing(CPR.certificate(Family(box, λ), potential))
        y⁰, ν = CPR.positive_limit(Family(box, λ), potential)
        @test all(>(0), y⁰) && y⁰[3] ≈ y⁰[4]
        # The solution found is a critical point of the class at its ν.
        r = first(regions(Family(box, λ; ν)))
        @test (r.w, r.g, r.h) == (potential.w, potential.g, potential.h)
        @test any(y -> isapprox(y, y⁰; rtol=1e-4), r.y0)

        @test CPR.is_positive(Family(crossed_box, λ), potential) === false
        @test isnothing(CPR.positive_limit(Family(crossed_box, λ), potential))

        # Masses 1 and 1 + y, q² = (m₁ + m₂)² − y³: the pinch moves with y, and the test
        # is inconclusive.
        moving = x1 + x2 + (x1 - (1 + y) * x2)^2 + y^3 * x1 * x2
        c = (; w=QQ.([-3, -3]), g=QQ(-3), h=QQ(-3))
        @test ismissing(CPR.is_positive(Family(moving, y), c))
    end

    @testset "threshold bubble" begin
        hidden, facet = regions(Family(bubble, y))
        @test (hidden.w, hidden.g_w, hidden.g, hidden.h, hidden.N) ==
            ([-1, -1], -2, -1, -1, 1)
        @test hidden.face == (x1 - x2)^2
        @test (facet.w, facet.g_w, facet.g, facet.h, facet.N) == ([0, 0], 0, 0, 0, 2)
        @test facet.cycles == [[1], [2]]
        @test hidden.positive === facet.positive === true
        @test sprint(show, hidden) ==
            "Region(w = (-1, -1), g_w = -2, g = -1, h = -1, N = 1, positive = true)"
        @test startswith(
            sprint(show, MIME("text/plain"), hidden),
            "Hidden region, N = 1\n  w = (-1, -1),  g_w = -2,  g = -1,  h = -1\n  positive: true\n",
        )
    end

    @testset "post-Minkowskian box" begin
        hidden, facet = regions(Family(box, λ))
        @test (hidden.w, hidden.g_w, hidden.g, hidden.h, hidden.N) ==
            ([0, 0, -1//2, -1//2], -1, 0, -1, 2)
        @test hidden.positive === true
        @test hidden.cycles == [[1, 2]]
        @test facet.N == 2
    end
end
