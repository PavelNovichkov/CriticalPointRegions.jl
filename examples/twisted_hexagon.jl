# One-loop massless six-point "twisted hexagon" of Gardi (arXiv:2609.29442, Sec. 3.3)
# near the physical self-crossing surface, and its twisted-box boundary x₀ = x₃ = 0.
# Double scattering  x p₁ + y p₂ → p₄ + p₅,  (1−x) p₁ + (1−y) p₂ → p₃ + p₆  fixes
#   s₃₆ = (1−x)(1−y),  s₄₅ = x y,  s₁₄₅ = −y(1−x),  s₂₄₅ = −x(1−y)   (s₁₂ = 1),
# and a transverse recoil shifts each of them by −λΛ,  Λ = x y (1−x)(1−y).
# The invariants multiplying x₀ or x₃ are held on the pinch relations
#   x s₁₅ = y s₂₄,  (1−x) s₁₆ = (1−y) s₂₃.
# "box":      F = −s₁₄₅ x₁x₄ − s₃₆ x₁x₅ − s₄₅ x₂x₄ − s₂₄₅ x₂x₅ ;
# "hexagon":  adds the x₀ and x₃ terms of Gardi's eq. (3.68).
using CriticalPointRegions
using Nemo: QQ, ComplexField, evaluate, polynomial_ring

graph = get(ARGS, 1, "box")
labels = graph == "box" ? [1, 2, 4, 5] : 0:5           # the box is the boundary x₀ = x₃ = 0
R, x, (λ,) = polynomial_ring(QQ, :x => labels, [:λ])
x0, x1, x2, x3, x4, x5 = (get(Dict(zip(labels, x)), e, zero(R)) for e in 0:5)
ξ, η = 2//5, 3//7
Λ = ξ * η * (1 - ξ) * (1 - η)
s36, s45, s145, s245 = ((1 - ξ) * (1 - η), ξ * η, -η * (1 - ξ), -ξ * (1 - η)) .- λ * Λ
s24, s23, s156 = -1//3, -1//4, -2//9
s15, s16 = η * s24 / ξ, (1 - η) * s23 / (1 - ξ)

box = -(s145 * x1 * x4 + s36 * x1 * x5 + s45 * x2 * x4 + s245 * x2 * x5)
G =
    sum(x) + box -
    (s16 * x0 * x2 + s156 * x0 * x3 + s23 * x0 * x4 + s15 * x1 * x3 + s24 * x3 * x5)
println(graph, ":  G = ", G)

f = Family(G, λ)
rs = regions(f)
println("N = ", sum(r.N for r in rs), " critical points in ", length(rs), " regions")
foreach(display, rs)

# Hidden classes sit on the pinch f₁ = f₂ = 0 of the face s₁₄₅x₁x₄ + … ; a class
# with x₀, x₃ suppressed by λ^{1/2} also needs the next layer L, which is positive
# on the positive orthant, to vanish.
f₁, f₂ = s145 * x4 + s36 * x5, s36 * x1 + s245 * x2
L = x1 + x2 + x4 + x5 - (s16 * x0 * x2 + s23 * x0 * x4 + s15 * x1 * x3 + s24 * x3 * x5)
CC = ComplexField()
at(p, y) = round(ComplexF64(evaluate(p, CC.([y; 0]))); sigdigits=3)     # λ = 0
for r in rs
    r.g == r.g_w && continue
    println(r)
    for (j, y) in enumerate(r.y0)
        println("   y0[$j]:  f₁ = $(at(f₁, y))   f₂ = $(at(f₂, y))   L = $(at(L, y))")
    end
end
