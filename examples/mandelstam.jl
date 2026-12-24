# Three-loop Mandelstam graph G_tt of Gardi-Herzog-Jones-Ma (2407.13738) in the Regge
# limit  t = s₁₃ = λ s, all legs on shell.  U and F follow from the spanning trees and
# 2-forests of the graph.
using CriticalPointRegions
using Nemo: QQ, polynomial_ring

_, x, (λ,) = polynomial_ring(QQ, :x => 0:9, [:λ])
x0, x1, x2, x3, x4, x5, x6, x7, x8, x9 = x
U =
    (x0 + x1) * (x2 + x3) * (x4 + x5) +
    (x0 + x1) * (x2 + x3) * (x6 + x7) +
    (x0 + x1) * (x4 + x5) * (x6 + x7) +
    (x2 + x3) * (x4 + x5) * (x6 + x7) +
    (x0 + x1 + x4 + x5) * (x2 + x3 + x6 + x7) * (x8 + x9)
Fs12 = (x0 * x5 - x1 * x4) * (x2 * x7 - x3 * x6)
Fs13 =
    (x0 * x3 - x1 * x2) * (x4 * x7 - x5 * x6) +
    (x0 + x1 + x4 + x5) * (x3 * x7 * x8 + x2 * x6 * x9) +
    (x2 + x3 + x6 + x7) * (x1 * x5 * x8 + x0 * x4 * x9) +
    x8 * x9 * (x0 + x1 + x4 + x5) * (x2 + x3 + x6 + x7)
G = U + Fs12 + 3//7 * λ * Fs13

f = Family(G, λ)
@time rs = regions(f)
println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
foreach(display, rs)
