# Soft (classical) one-loop box and crossed box of post-Minkowskian scattering in
# the velocity expansion:  u₁² = u₂² = 1,  u₁·u₂ = y = 1 + λ,  q·uᵢ = 0,  q² = −1.
# Propagators ℓ², (ℓ − q)², 2u₁·ℓ and ∓2u₂·ℓ (box / crossed box).
using CriticalPointRegions
using Nemo: QQ, polynomial_ring

_, x, (λ,) = polynomial_ring(QQ, :x => 1:4, [:λ])
x1, x2, x3, x4 = x
y = 1 + λ
for (name, σ) in (("box", -1), ("crossed box", 1))
    # U = x₁ + x₂,  F = −q²x₁x₂ + (x₃u₁ + σx₄u₂)²
    G = x1 + x2 + x1 * x2 + x3^2 + x4^2 + 2σ * y * x3 * x4
    println(name, ":  G = ", G)
    rs = regions(Family(G, λ))
    println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
    foreach(display, rs)
end
