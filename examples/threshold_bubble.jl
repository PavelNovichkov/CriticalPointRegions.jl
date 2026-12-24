# One-loop equal-mass bubble near threshold:  q² = 4m² − 4y,  m = 1,  y → 0.
using CriticalPointRegions
using Nemo: QQ, polynomial_ring

_, x, (y,) = polynomial_ring(QQ, :x => 1:2, [:y])
x1, x2 = x
q² = 4 - 4y
U = x1 + x2
F = U * (x1 + x2) - q² * x1 * x2
G = U + F
println("G = ", G)

f = Family(G, y)
rs = regions(f)
println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
foreach(display, rs)
