# Three-loop crown graph G•• of Gardi-Herzog-Jones-Ma (2407.13738), eq. (3.24):
# on-shell expansion  p₁² = λ, p₂² = p₃² = p₄² = 0  ("onshell"),  or
# Regge limit  t = s₁₃ = λ s  with all legs on shell  ("regge").
using CriticalPointRegions
using Nemo: QQ, polynomial_ring

limit = get(ARGS, 1, "onshell")
_, x, (λ,) = polynomial_ring(QQ, :x => 0:7, [:λ])
x0, x1, x2, x3, x4, x5, x6, x7 = x
U =
    (x0 + x1) * (x2 + x3) * (x4 + x5) +
    (x0 + x1) * (x2 + x3) * (x6 + x7) +
    (x0 + x1) * (x4 + x5) * (x6 + x7) +
    (x2 + x3) * (x4 + x5) * (x6 + x7)
Fp1 =
    x0 * x1 * ((x2 + x3) * (x4 + x5) + (x2 + x3) * (x6 + x7) + (x4 + x5) * (x6 + x7)) +
    (x1 * x2 * x4 + x0 * x3 * x5) * (x6 + x7)
Fs12 = (x0 * x5 - x1 * x4) * (x2 * x7 - x3 * x6)
Fs13 = (x0 * x3 - x1 * x2) * (x4 * x7 - x5 * x6)
mS, mT = 1, 3//7                                    # −s₁₂, −s₁₃ at generic values
F = limit == "onshell" ? λ * Fp1 + mS * Fs12 + mT * Fs13 : mS * Fs12 + λ * mT * Fs13
G = U + F

f = Family(G, λ)
rs = regions(f)
println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
foreach(display, rs)
