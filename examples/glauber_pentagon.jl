# One-loop five-point integral of Jantzen-Smirnov-Smirnov with a Glauber region:
# propagators k²−m², (k∓p)², (k∓q)²,  p² = q² = 0,  2p·q = Q² = 1,  λ = m² → 0.
using CriticalPointRegions
using Nemo: QQ, polynomial_ring

_, x, (msq,) = polynomial_ring(QQ, :x => 1:5, [:msq])
x1, x2, x3, x4, x5 = x                               # k, k − p, k + p, k − q, k + q
U = x1 + x2 + x3 + x4 + x5
# F = m²x₁U − ∑ (qᵢ − qⱼ)² xᵢxⱼ, where (p ∓ q)² = ∓1 are the only nonzero (qᵢ − qⱼ)²
F = msq * x1 * U + (x2 - x3) * (x4 - x5)
G = U + F
println("G = ", G)

f = Family(G, msq)
rs = regions(f)
println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
foreach(display, rs)
println("ν = ", f.ν, "  d = ", f.d)
