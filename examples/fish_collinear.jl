# Two-loop five-point non-planar double box ("Fish") in the collinear limit
# p₃ ∥ p₂ of Chen et al. (2026) and Gardi (arXiv:2609.29442, Sec. 3.2.1), in the
# kinematic chart of Henn et al.:
#   s₁₂ = s z,  s₂₃ = ∓4λ²,  s₃₄ = −s χ (z − 1),  s₄₅ = s,  s₁₅ = s χ + c λ.
# "spacelike":  s > 0, z > 1, −1 < χ < 0  (Gardi finds a hidden region);
# "timelike":   s < 0, 0 < z < 1, χ > 0   (crossed channel, no hidden region).
# Edges (Gardi's labels): x₁ = v₁v₃, x₂ = v₁v₅, x₃ = v₂v₃, x₄ = v₂v₅, x₅ = v₃v₄,
# x₆ = v₅v₄, with external momenta Pᵢ (all incoming) at vertex vᵢ.
using CriticalPointRegions
using Nemo: QQ, ComplexField, evaluate, polynomial_ring

channel = get(ARGS, 1, "spacelike")
s, z, χ, σ23 = channel == "spacelike" ? (1, 13//7, -3//11, -1) : (-1, 4//7, 3//11, 1)
c = 5//3

_, x, (λ,) = polynomial_ring(QQ, :x => 1:6, [:λ])
x1, x2, x3, x4, x5, x6 = x
s12, s23, s34, s45, s15 = s * z, 4σ23 * λ^2, -s * χ * (z - 1), s * 1, s * χ + c * λ
U = (x1 + x2) * (x3 + x4 + x5 + x6) + (x3 + x4) * (x5 + x6)
F =
    s12 * x2 * x3 * (x5 + x6) - s34 * x3 * x6 * (x1 + x2) - s45 * x2 * x5 * (x3 + x4) -
    (s23 * x5 + s15 * x6) * (x1 * x4 - x2 * x3)
G = U + F

# Gardi's eq. (3.20): the λ = 0 part of F
f1, f2 = x2 * x5 + χ * x1 * x6, (z - 1) * x3 - x4
F0 = s * f1 * f2 + s * z * (χ + 1) * x2 * x3 * x6
println(channel, " channel;  F − F₀ at λ = 0:  ", evaluate(F, [λ], [0]) - F0)

f = Family(G, λ)
rs = regions(f)
println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
foreach(display, rs)

# f₁ and f₂ at the leading coefficients of the hidden regions
CC = ComplexField()
at(p, y) = round(ComplexF64(evaluate(p, CC.([y; 0]))); sigdigits=3)
for r in rs
    r.g == r.g_w && continue
    println(r)
    for (j, y) in enumerate(r.y0)
        println("   y0[$j]:  f₁ = $(at(f1, y))   f₂ = $(at(f2, y))")
    end
end
