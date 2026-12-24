# Two-loop threshold example of Beneke-Smirnov (hep-ph/9711391), eq. (16):
# massive lines k ± q/2, l ± q/2 (m = 1) and a massless line k − l,
# q² = 4m² − 4y,  y → 0.
using CriticalPointRegions
using Nemo: QQ, polynomial_ring

_, x, (y,) = polynomial_ring(QQ, :x => 1:5, [:y])
x1, x2, x3, x4, x5 = x  # k + q/2, k − q/2, l + q/2, l − q/2, k − l
q² = 4 - 4y
U = (x1 + x2) * (x3 + x4) + (x1 + x2 + x3 + x4) * x5
F =
    U * (x1 + x2 + x3 + x4) -
    q² * (x1 * x2 * (x3 + x4 + x5) + x3 * x4 * (x1 + x2 + x5) + x5 * (x1 * x4 + x2 * x3))
G = U + F
println("G = ", G)

f = Family(G, y)
rs = regions(f)
println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
foreach(display, rs)
