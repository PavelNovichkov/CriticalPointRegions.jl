"""
Find the regions of a Feynman integral from the critical points of its integrand, as
proposed in the paper "Critical Points and Asymptotic Expansions of Feynman Integrals" by
Pavel P. Novichkov.

For the Lee–Pomeransky polynomial `G` and the small parameter `λ`,

    foreach(display, regions(Family(G, λ)))

prints all regions.  See `Family` for the input, `regions` for the options, and `Region`
for the output.
"""
module CriticalPointRegions

using LinearAlgebra: Diagonal, I, SingularException, det, norm
using Random: Xoshiro
using SparseArrays: SparseMatrixCSC, sparse
using Nemo:
    QQ,
    QQFieldElem,
    QQMPolyRingElem,
    coeff,
    coefficients,
    derivative,
    exponent_vectors,
    factor,
    gens,
    nvars,
    polynomial_ring,
    var_index,
    vars
import HomotopyContinuation as HC
using PrecompileTools: @compile_workload, @setup_workload

export Family, Region, regions

# ---------------------------------------------------------------------------
# Polynomials
#
# The polynomials are exact and belong to the Nemo ring of G.  For the numerical solution,
# they are converted to HomotopyContinuation expressions, in which the variables z_i stand
# for the generators of the ring.

"""
The exponents (as columns of a matrix) and the floating-point coefficients of the terms
of p.  The variables `vars` are generators of the Nemo ring of p or HomotopyContinuation
variables; p must not depend on any others.
"""
function numeric_terms(p::QQMPolyRingElem, vars)
    idx = var_index.(vars)
    terms = map(zip(coefficients(p), exponent_vectors(p))) do (c, e)
        sum(e) == sum(e[idx]) ||
            throw(ArgumentError("$p depends on generators other than $vars"))
        return e[idx], Float64(c)
    end
    return reduce(hcat, first.(terms); init=zeros(Int, length(idx), 0)), last.(terms)
end

numeric_terms(p::HC.Expression, vars) = HC.exponents_coefficients(p, vars)

"""The terms `c_α y^α` of p at `vars = y`."""
function term_values(p, vars, y)
    α, c = numeric_terms(p, vars)
    return [cⱼ * prod(y .^ α[:, j]) for (j, cⱼ) in enumerate(c)]
end

"""The value of p at `vars = y` as a complex number."""
evaluate_numeric(p, (vars, y)::Pair) = sum(term_values(p, vars, y); init=zero(ComplexF64))

"""
Options of all calls of `HC.solve`.  The systems are interpreted and not compiled: their
type is then the same for every family, so that Julia compiles the solver only once.
"""
const hc_options = (; compile=false, show_progress=false)

"""
    polyhedral_solve(sys; seeds=1:3, kwargs...)

All isolated solutions of `sys` with non-zero components, computed by polyhedral homotopy
continuation.  Its random choices are fixed by the first of the `seeds`; if no start system
is found, the next seed is tried.
"""
function polyhedral_solve(sys; seeds=1:3, kwargs...)
    # The polyhedral start system comes from the mixed cells of a random lifting of
    # the monomials.  With ten or more variables, the integer arithmetic of the
    # mixed cells overflows for some liftings, and then MixedSubdivisions.jl gives
    # up instead of drawing another lifting: HC.solve throws "Cannot compute a start
    # system" (about one seed in four for examples/mandelstam.jl).  So we retry with
    # the next seed; fixed seeds also make every run return the same points.
    for seed in seeds
        try
            return HC.solve(
                sys;
                start_system=:polyhedral,
                only_torus=true,
                seed=UInt32(seed),
                hc_options...,
                kwargs...,
            )
        catch e
            e isa OverflowError && seed != last(seeds) || rethrow()
        end
    end
end

"""The HomotopyContinuation variables `z_i` for the generators of a Nemo ring."""
hc_variables(R) = [HC.Variable(:z, i) for i in 1:nvars(R)]

hc_variables(p::QQMPolyRingElem) = hc_variables(parent(p))

"""The Nemo polynomial p as a HomotopyContinuation expression in the variables `z_i`."""
function expression(p::QQMPolyRingElem)
    z = hc_variables(p)
    monomial((c, e)) = Rational{BigInt}(c) * prod(z .^ e)
    return sum(monomial, zip(coefficients(p), exponent_vectors(p)); init=HC.Expression(0))
end

# ---------------------------------------------------------------------------
# Families and critical points

"""
    Family(G, λ; ν, d)

The family of Feynman integrals with the Lee–Pomeransky polynomial `G` and the small
parameter `λ`.

`G = U + F` is the sum of the Symanzik polynomials, given as a Nemo polynomial with rational
coefficients.  `λ` is a generator of its ring, and the other generators are the edge
parameters x, one for each propagator.  `G` has to depend on all of them, since otherwise
the integrals are scaleless.

The propagator powers `ν` and the dimension `d` have to be generic: only then do the
critical points count the master integrals.  The default values are generic.  Another
generic choice changes the limits `y0` of the critical points, but not the regions.
"""
struct Family
    G::QQMPolyRingElem
    x::Vector{QQMPolyRingElem}
    λ::QQMPolyRingElem
    ν::Vector{Float64}
    d::Float64
    function Family(G, λ; ν=nothing, d=4 - 2 * 0.1376)
        R = parent(G)
        λ in gens(R) || throw(ArgumentError("λ = $λ is not a generator of the ring of G"))
        absent = setdiff(gens(R), vars(G))
        isempty(absent) ||
            throw(ArgumentError("G does not depend on the generators $absent"))
        x = filter(!=(λ), gens(R))
        ν = something(ν, generic_exponents(length(x)))
        length(ν) == length(x) || throw(
            DimensionMismatch("$(length(ν)) exponents ν for the $(length(x)) variables $x"),
        )
        return new(G, x, λ, ν, d)
    end
end

generic_exponents(E) = [1 + 0.1 * sin(7.3 * e + 1.1) for e in 1:E]

"""
The critical-point equations νₑ G − (d/2) xₑ ∂ₑG = 0 as HomotopyContinuation expressions.
"""
function critical_equations(G, x, ν, d)
    g = expression(G)
    return [ν[e] * g - d / 2 * expression(x[e] * derivative(G, x[e])) for e in eachindex(x)]
end

"""The critical-point equations of the family f, with λ as a parameter."""
function critical_system(f::Family)
    z = hc_variables(f.G)
    return HC.System(
        critical_equations(f.G, f.x, f.ν, f.d);
        variables=z[var_index.(f.x)],
        parameters=[z[var_index(f.λ)]],
    )
end

"""
Whether the solution `vars = vals` of the critical-point equations is a critical point: G
and all edge parameters xₑ, whose values are `xs`, must be non-zero.
"""
function is_critical_point(G, vars, vals, xs; tol=1e-9)
    return all(abs(xᵢ) > tol for xᵢ in xs) &&
           abs(evaluate_numeric(G, vars => vals)) > tol * max(1, maximum(abs, xs))
end

function is_critical_point(f::Family, xs, λv; kwargs...)
    return is_critical_point(f.G, [f.x; f.λ], [xs; λv], xs; kwargs...)
end

"""All critical points of the family f at λ = λv."""
function critical_points(f::Family, λv; kwargs...)
    res = polyhedral_solve(critical_system(f); target_parameters=[λv], kwargs...)
    return filter(
        xs -> is_critical_point(f, xs, λv), HC.solutions(res; only_nonsingular=true)
    )
end

"""
    count_critical_points(P, x; ν, d)

The number of critical points of the twist x^ν P^{−d/2}, where the polynomial P depends
only on the generators `x` of its ring.
"""
function count_critical_points(P, x; ν=generic_exponents(length(x)), d=4 - 2 * 0.1376)
    sys = HC.System(
        critical_equations(P, x, ν, d); variables=hc_variables(P)[var_index.(x)]
    )
    res = polyhedral_solve(sys)
    return count(
        xs -> is_critical_point(P, x, xs, xs), HC.solutions(res; only_nonsingular=true)
    )
end

# ---------------------------------------------------------------------------
# Following the critical points
#
# As λ → 0, u = log x becomes linear in log λ, so we follow the critical points in the
# variables u and log λ.  In terms of the monomials T_α = c_α(λ) e^{⟨α,u⟩} of G, the
# gradient of log Φ with respect to u, which vanishes at the critical points, and the
# Hessian are
#     ν − (d/2) ⟨α⟩,    H = −(d/2) (⟨α αᵀ⟩ − ⟨α⟩⟨α⟩ᵀ),    ⟨·⟩ = ∑_α (·) T_α / ∑_α T_α.

"""
The polynomial `G = ∑_α c_α(λ) x^α`: the exponents α as the columns of a sparse matrix, and
each `c_α(λ)` as the vector of its coefficients, starting with that of λ⁰.
"""
struct Support
    α::SparseMatrixCSC{Int,Int}
    c::Vector{Vector{Rational{BigInt}}}
end

function Support(f::Family)
    ix, iλ = var_index.(f.x), var_index(f.λ)
    coeffs = Dict{Vector{Int},Dict{Int,Rational{BigInt}}}()
    for (c, e) in zip(coefficients(f.G), exponent_vectors(f.G))
        cα = get!(coeffs, e[ix], Dict{Int,Rational{BigInt}}())
        cα[e[iλ]] = get(cα, e[iλ], 0) + Rational{BigInt}(c)
    end
    exps = collect(keys(coeffs))
    return Support(
        sparse(reduce(hcat, exps)),
        [[get(coeffs[a], k, 0) for k in 0:maximum(keys(coeffs[a]))] for a in exps],
    )
end

poly_eval(c, λ) = foldr((cₖ, acc) -> cₖ + λ * acc, c; init=zero(λ))
poly_tlog_derivative(c, λ) = λ * poly_eval([k * c[k + 1] for k in 1:(length(c) - 1)], λ)

"""The monomials `T_α`, their derivatives `λ∂_λ T_α`, and their sum G at (u, λ)."""
function weights(S::Support, u, λ)
    m = exp.(transpose(S.α) * u)
    T = [poly_eval(c, λ) for c in S.c] .* m
    dT = [poly_tlog_derivative(c, λ) for c in S.c] .* m
    return T, dT, sum(T)
end

"""
The gradient of log Φ with respect to u, the Hessian H, the derivative `λ∂_λ` of the
gradient, and G at (u, λ).
"""
function gradient_hessian(S::Support, ν, d, u, λ)
    T, dT, Σ = weights(S, u, λ)
    mean = S.α * T / Σ
    cov = Matrix(S.α * Diagonal(T) * transpose(S.α)) / Σ - mean * transpose(mean)
    dmean = S.α * dT / Σ - mean * sum(dT) / Σ
    return ν - d / 2 * mean, -d / 2 * cov, -d / 2 * dmean, Σ
end

"""
Refine the critical point u at λ by Newton's method.  Returns the result and whether the
iteration has converged; it stops at a step that is not finite or longer than `maxstep`,
since then the initial u is not close to a critical point.
"""
function newton(S, ν, d, u, λ; tol=big(10)^-50, maxiter=30, maxstep=1)
    for _ in 1:maxiter
        g, H, _, _ = gradient_hessian(S, ν, d, u, λ)
        all(isfinite, g) && all(isfinite, H) || return u, false
        δ = H \ g
        norm(δ) < maxstep || return u, false
        u -= δ
        norm(δ) < tol && return u, true
    end
    return u, false
end

"""
Follow the critical point u from λₐ along λ = λₐ e^{κt}, 0 ≤ t ≤ T: for κ = −1 towards
λ = 0, for κ = i around it.  Returns u at t = T and the last step size.

Each step extrapolates u along the tangent `du/dt = −κ H⁻¹ λ∂_λ(ν − (d/2) ⟨α⟩)` and corrects
it by Newton's method.  The step size starts at `h`, doubles up to `hmax` when a step
succeeds, and is halved when it fails.
"""
function continue_path(S::Support, ν, d, u, λₐ, κ, T; h=big(0.05), hmax=big(1))
    t = zero(T)
    while t < T
        step = min(h, T - t)
        _, H, ∂g, _ = gradient_hessian(S, ν, d, u, λₐ * exp(κ * t))
        upred = u - κ * step * (H \ ∂g)
        unew, ok = newton(S, ν, d, upred, λₐ * exp(κ * (t + step)); maxiter=8)
        if ok && norm(unew - upred) < 0.1
            u, t = unew, t + step
            h = min(2h, hmax)
        else
            h /= 2
            h < big(10)^-12 &&
                error("step size underflow at t = $t; a higher `precision` may help")
        end
    end
    return u, h
end

"""
Follow the critical point x₀ from λ₀ along the straight line towards λ = 0 over `decades`
decades.  Returns the record of the path: `per_decade` checkpoints for every decade.
"""
function log_track(S::Support, ν, d, x₀, λ₀; decades=30, per_decade=1, precision=512)
    record = setprecision(BigFloat, precision) do
        νb, db, λ₀b = big.(ν), big(d), Complex{BigFloat}(λ₀)
        u, ok = newton(S, νb, db, log.(Complex{BigFloat}.(x₀)), λ₀b)
        ok || error("start point does not refine")
        return [checkpoint(S, νb, db, u, λ₀b)]
    end
    return extend!(record, S, ν, d; decades, per_decade, precision)
end

"""
The critical point u at λ, together with log|λ|, log|x|, log|G| and log|det H|, whose
slopes tend to w, g and h.
"""
function checkpoint(S::Support, ν, d, u, λ)
    _, H, _, Σ = gradient_hessian(S, ν, d, u, λ)
    logλ, logx = Float64(log(abs(λ))), Float64.(real.(u))
    logG, logH = Float64(log(abs(Σ))), Float64(log(abs(det(H))))
    return (; λ, u, logλ, logx, logG, logH)
end

"""Continue the record of a critical point over `decades` more decades."""
function extend!(record, S::Support, ν, d; decades, per_decade=1, precision=512)
    setprecision(BigFloat, precision) do
        νb, db, Δ, h = big.(ν), big(d), log(big(10)) / per_decade, big(0.05)
        (; u, λ) = record[end]
        for _ in 1:(decades * per_decade)
            u, h = continue_path(S, νb, db, u, λ, -1, Δ; h, hmax=Δ)
            λ *= exp(-Δ)
            push!(record, checkpoint(S, νb, db, u, λ))
        end
    end
    return record
end

"""
The permutation σ of the critical points when λ goes once around zero, starting at the end
of their records: the point i moves to the point σ[i].
"""
function monodromy_permutation(f::Family, records; precision=512)
    S = Support(f)
    ends = [r[end].u for r in records]
    σ = zeros(Int, length(ends))
    Threads.@threads :greedy for i in eachindex(ends)
        σ[i] = setprecision(BigFloat, precision) do
            λs = Complex{BigFloat}(records[i][end].λ)
            u0, _ = newton(S, big.(f.ν), big(f.d), Complex{BigFloat}.(ends[i]), λs)
            u1, _ = continue_path(S, big.(f.ν), big(f.d), u0, λs, im, 2 * big(π))
            argmin([maximum(abs, exp.(u1 - v) .- 1) for v in ends])
        end
    end
    return σ
end

"""
The weight w, the orders g and h, and the limit y⁰ of a critical point, or `nothing` if its
record has not converged yet.  The point belongs to a cycle of q points under the
permutation of the critical points when λ goes around zero.

By Puiseux's theorem, the points of the cycle are the branches of a single series in
s = λ^{1/q}, so w, g and h are multiples of 1/q.  They are the slopes of log|x|, log|G| and
log|det H| between the last three checkpoints, which have to agree with the same multiple
within `tol`/q.  The limit y⁰ is the value of λ^{−w} x at s = 0, extrapolated from the last
`m` checkpoints to the relative accuracy `ctol`.
"""
function scaling(rec, q; tol=0.01, m=5, ctol=1e-12)
    K = length(rec)
    K >= m || return nothing
    slopes(f) =
        [(f(rec[k]) - f(rec[k - 1])) / (rec[k].logλ - rec[k - 1].logλ) for k in (K - 1):K]
    w = [on_lattice(slopes(r -> r.logx[e]), q; tol) for e in eachindex(rec[K].logx)]
    g, h = (on_lattice(slopes(f), q; tol) for f in (r -> r.logG, r -> r.logH))
    any(isnothing, [w; g; h]) && return nothing
    last_m = rec[(K - m + 1):K]
    logλ = [log(r.λ) for r in last_m]
    x_λw = [exp.(r.u .- BigFloat.(w) .* l) for (r, l) in zip(last_m, logλ)]
    y0, δy0 = extrapolate_to_zero(exp.(logλ ./ q), x_λw)
    maximum(abs.(δy0) ./ abs.(y0)) < ctol || return nothing
    return (; w=QQFieldElem.(w), g, h, y0=ComplexF64.(y0))
end

"""
The multiple of 1/q closest to the last of the slopes, or `nothing` unless all of them
agree with it within `tol`/q.
"""
function on_lattice(slopes, q; tol)
    n = round(Int, q * last(slopes))
    return all(abs(q * s - n) < tol for s in slopes) ? QQ(n, q) : nothing
end

"""
The value at s = 0 of the polynomial through the points (sⱼ, yⱼ), computed by Neville's
scheme, and an error estimate: the change of this value when the first point is left out.
"""
function extrapolate_to_zero(s, y)
    p, n = copy(y), length(s)
    for k in 1:(n - 1), j in 1:(n - k)
        p[j] = (s[j] * p[j + 1] - s[j + k] * p[j]) / (s[j] - s[j + k])
    end
    return p[1], p[1] - p[2]
end

# ---------------------------------------------------------------------------
# Classes of critical points

"""
The monomials of G sorted by their order under the scaling x = λ^w y,

    G(λ^w y; λ) = λ^{g_w} ∑_δ λ^δ G^{(δ)}(y).

Returns the pairs (δ, G^{(δ)}) with increasing δ and the order `g_w` of the dominant
monomials.  The first polynomial, `G^{(0)} = G_w`, is the face polynomial.
"""
function layers(G, x, λ, w)
    ix, iλ, y = var_index.(x), var_index(λ), gens(parent(G))
    weight(e) = sum(e[ix] .* w) + e[iλ]
    g_w = minimum(weight, exponent_vectors(G))
    L = Dict{typeof(g_w),typeof(G)}()
    for (c, e) in zip(coefficients(G), exponent_vectors(G))
        δ, e₁ = weight(e) - g_w, [e[1:(iλ - 1)]; 0; e[(iλ + 1):end]]          # λ = 1
        L[δ] = get(L, δ, zero(G)) + c * prod(y .^ e₁)
    end
    return sort([(δ, Gδ) for (δ, Gδ) in L]; by=first), g_w
end

"""
The face polynomial `G_w`, which collects the dominant monomials of G under the scaling
x = λ^w y, and their order `g_w`.
"""
function face_polynomial(G, x, λ, w)
    L, g_w = layers(G, x, λ, w)
    return last(first(L)), g_w
end

"""
Follow the critical points `starts` from λ₀ over `decades` decades towards λ = 0, by
default all critical points.  Returns their records.
"""
function track_all(f::Family, λ₀, starts=critical_points(f, λ₀); decades=30, kwargs...)
    S = Support(f)
    records = Vector{Any}(undef, length(starts))
    Threads.@threads :greedy for i in eachindex(starts)
        records[i] = log_track(S, f.ν, f.d, starts[i], λ₀; decades, kwargs...)
    end
    return records
end

"""
The scaling of the critical points `starts` at λ₀, that is, w, g, h and y⁰ for each of them
(see `scaling`), and their permutation σ when λ goes around zero.

The critical points are followed towards λ = 0 over 6 decades, and then over 4 more at a
time until all of them have converged, but over at most `decades` decades.
"""
function scaling_limits(f::Family, λ₀, starts; decades=30, precision=512)
    S, K = Support(f), min(6, decades)
    records = track_all(f, λ₀, starts; decades=K, precision)
    while true
        check_distinct_ends(records)
        σ = monodromy_permutation(f, records; precision)
        isperm(σ) || error("monodromy matching failed: two endpoints go to the same point")
        q = zeros(Int, length(σ))
        foreach(C -> q[C] .= length(C), cycles(σ, eachindex(σ)))
        data = scaling.(records, q)
        all(!isnothing, data) && return data, σ
        K < decades || error(
            "orders of the points $(findall(isnothing, data)) not converged after " *
            "$decades decades; track further (`decades`) or at a higher `precision`",
        )
        more = min(4, decades - K)
        Threads.@threads :greedy for r in records
            extend!(r, S, f.ν, f.d; decades=more, precision)
        end
        K += more
    end
end

"""
Throw an error if two critical points end up at the same point: they are distinct, so one
of them must have jumped to the path of the other.
"""
function check_distinct_ends(records)
    ends = [r[end].u for r in records]
    gap = minimum(
        (maximum(abs, a - b) for (i, a) in enumerate(ends) for b in ends[(i + 1):end]);
        init=Inf,
    )
    return gap > 1e-8 || error("two trajectories end at the same point: path jumping")
end

"""Group the critical points into classes with equal (w, g, h)."""
function classes(data)
    groups = Dict{Any,Vector{Int}}()
    for (i, v) in enumerate(data)
        push!(get!(groups, (v.w, v.g, v.h), Int[]), i)
    end
    return groups
end

# ---------------------------------------------------------------------------
# Positivity
#
# A class is positive if, for some generic ν and d, it contains a critical point whose limit
# y⁰ = lim λ^{−w} x (as λ → 0 from above) has only positive components.  In the functions
# below, the class c is any object with the fields w, g and h.

"""
Whether the hidden class c of the family f is positive: `false` if a `certificate` excludes
it, `true` if a `positive_limit` is found, and `missing` otherwise.
"""
function is_positive(f::Family, c)
    isnothing(certificate(f, c)) || return false
    return isnothing(positive_limit(f, c)) ? missing : true
end

"""Whether p is non-zero and all its coefficients have the same sign."""
one_signed(p) = !iszero(p) && allequal(sign.(coefficients(p)))

"""
The multipliers of a linear combination of the `vanishing_polynomials` whose coefficients
have the same sign, or `nothing` if there is none.  Such a combination cannot vanish at a
positive y⁰, so its existence shows that the class c is not positive.
"""
function certificate(f::Family, c)
    ps = vanishing_polynomials(f, c)
    multipliers = one_signed_multipliers(ps)
    return one_signed(sum(multipliers .* ps)) ? multipliers : nothing
end

"""
Polynomials that vanish at the limits y⁰ of the hidden class c: `G_w` and `xₑ ∂ₑG_w`, by the
Landau equations, and, if g₁ < g, the terms G₁ of G of the next order `g₁ > g_w`.

To see that G₁(y⁰) = 0, consider a critical point x(λ) of the class.  There, G is of order
λ^g, and by the critical-point equations, so are all xₑ ∂ₑG.  Differentiating G(x(λ); λ)
with respect to log λ then shows that `λ∂_λ G` is O(λ^g) as well.  Therefore, the
combination

    (λ∂_λ + ∑ₑ wₑ xₑ ∂ₑ − g_w) G = (g₁ − g_w) λ^{g₁} (G₁(y⁰) + o(1)),

in which the dominant monomials drop out, is O(λ^g), and G₁(y⁰) = 0 follows from g₁ < g.
The terms of the orders between g₁ and g need not vanish.
"""
function vanishing_polynomials(f::Family, c)
    ((_, G_w), (δ, G₁)), g_w = layers(f.G, f.x, f.λ, c.w)
    landau = [G_w; [x * derivative(G_w, x) for x in f.x]]
    return g_w + δ < c.g ? [landau; G₁] : landau
end

"""
Rational multipliers cⱼ with |cⱼ| ≤ 1 for which all coefficients of ∑ⱼ cⱼ pⱼ are
non-negative and their sum is maximal.  If this combination of the polynomials pⱼ is zero,
no combination has coefficients of the same sign.  The linear program is that of
arXiv:2311.16907, Sec. IV B.
"""
function one_signed_multipliers(ps)
    monomials = unique(reduce(vcat, collect.(exponent_vectors.(ps))))
    A = [Rational{BigInt}(coeff(p, α)) for α in monomials, p in ps]
    m, n = size(A)
    b = vec(sum(A; dims=1))
    z = simplex([-A A; I(2n)], [zeros(Int, m); ones(Int, 2n)], [b; -b])  # c = z₊ − z₋
    return QQ.(z[1:n] - z[(n + 1):end])
end

"""
A point z ≥ 0 at which ⟨b, z⟩ is maximal under the constraints A z ≤ a, where a ≥ 0 and the
maximum has to be finite.  This is the simplex method in exact arithmetic; Bland's rule for
the choice of i and j guarantees that it terminates.
"""
function simplex(A, a, b)
    m, n = size(A)
    T = Rational{BigInt}[A I(m) a; -b' zeros(Int, 1, m + 1)]
    basis = collect((n + 1):(n + m))
    while (j = findfirst(<(0), T[end, 1:(n + m)])) !== nothing
        i = argmin(i -> (T[i, end] / T[i, j], basis[i]), findall(>(0), T[1:m, j]))
        T[i, :] /= T[i, j]
        foreach(k -> T[k, :] -= T[k, j] * T[i, :], setdiff(1:(m + 1), i))
        basis[i] = j
    end
    return [sum(T[findall(==(j), basis), end]) for j in 1:n]
end

"""
A positive limit y⁰ of a critical point of the class c and the generic ν for which it
occurs, or `nothing` if none is found in the given number of `trials`.

Any x is a critical point for suitable ν (see `critical_exponents`).  We take x = λ₁^w y
with y close to a random `positive_pinch`, follow this critical point to λ → 0 at fixed ν,
and check that it belongs to the class.  At a relative distance `∼ λ₁^{g − g_w}` from the
pinch, the derivatives of the dominant monomials are of the same order λ₁^g as G, while the
dominant monomials themselves add up to much less, as they should in the class.

All equations are real, so the critical point stays real and positive, unless it collides
with another one.  Then the tracking fails, and the next trial starts.
"""
function positive_limit(f::Family, c; λ₁=1e-5, trials=50, rng=Xoshiro(1))
    S, w = Support(f), Float64.(c.w)
    G_w, g_w = face_polynomial(f.G, f.x, f.λ, c.w)
    for _ in 1:trials
        v = positive_pinch(G_w, f.x, rng)
        isnothing(v) && continue
        u = v + 0.1 * λ₁^Float64(c.g - g_w) * randn(rng, length(v)) + w * log(λ₁)
        ν = critical_exponents(S, f.d, u, λ₁)
        record = try
            log_track(S, ν, f.d, exp.(u), λ₁; decades=6)
        catch e
            e isa Union{ErrorException,SingularException} ? continue : rethrow()
        end
        a, b = record[(end - 1):end]
        slope(order) = (order(b) - order(a)) / (b.logλ - a.logλ)
        orders = [slope(r -> r.logx); slope(r -> r.logG); slope(r -> r.logH)]
        in_class = isapprox(orders, Float64.([c.w; c.g; c.h]); rtol=0, atol=0.01)
        in_class && all(isreal, b.u) || continue
        return Float64.(real(exp.(b.u - w * log(b.λ)))), ν
    end
    return nothing
end

"""
The logarithm of a positive solution y of the Landau equations `G_w = yₑ ∂ₑG_w = 0`, or
`nothing` if the iteration does not converge.

We apply the Gauss–Newton method from a random point, to the equations divided by the sums
of the absolute values of their terms.  The solutions are not isolated, so the steps are
damped by the norm of the residuals to keep them from running away along the solutions.
"""
function positive_pinch(G_w, x, rng)
    equations = filter(!iszero, [G_w; [xₑ * derivative(G_w, xₑ) for xₑ in x]])
    terms = [numeric_terms(p, x) for p in equations]
    u = randn(rng, length(x))
    for _ in 1:100
        rows = map(terms) do (α, c)
            t = c .* exp.(α' * u)
            r = sum(t) / sum(abs, t)
            return (r, (α * (t - r * abs.(t)))' / sum(abs, t))
        end
        r, J = first.(rows), reduce(vcat, last.(rows))
        isfinite(norm(r)) && all(isfinite, J) || return nothing
        norm(r) < 1e-13 && return u
        u -= [J; norm(r) * I] \ [r; zero(u)]
    end
    return nothing
end

"""The powers νₑ = (d/2) xₑ ∂ₑG / G for which x = e^u is a critical point at λ."""
function critical_exponents(S::Support, d, u, λ)
    T, _, G = weights(S, u, λ)
    return Float64.(d / 2 * (S.α * T) / G)
end

# ---------------------------------------------------------------------------
# Regions

"""
    Region

A class of critical points with the same scaling as λ → 0, which corresponds to a region
of the expansion by regions.

The scaling is given by the weight w, defined by x ≈ y⁰ λ^w, and by the orders (leading
powers of λ) of two functions at the critical points: g is the order of G, and h that of
det H, where H is the Hessian of log(x^ν G^{−d/2}) with respect to log x.  The contribution
of the region starts at λ^μ with

    μ = ⟨ν, w⟩ − (d/2) g − h/2.

# Fields

- `w`: the weight.
- `g_w`: the order of the dominant monomials of G under the scaling x = λ^w y.
- `g`: the order of G.  If `g = g_w`, the region is a facet region.  If `g > g_w`, the
  dominant monomials cancel at y⁰, and the region is hidden.
- `h`: the order of det H.
- `N`: the number of critical points, which is the number of master integrals of the region.
- `positive`: whether, for some generic ν and d, the class contains a critical point whose
  limit y⁰ has only positive components (as λ → 0 from above).  A hidden region is expected
  to contribute to the Feynman integral only if its class is positive in this sense; facet
  classes always are.  The value `false` is proven in exact arithmetic, `true` rests on a
  numerical solution, and `missing` means that the test is inconclusive.
- `cycles`: the cycles in which the critical points are permuted when λ goes once around
  zero, as indices into `y0`.
- `face`: the face polynomial `G_w`, which collects the dominant monomials of G.
- `y0`: the limits y⁰ = lim λ^{−w} x of the critical points.
"""
struct Region
    w::Vector{QQFieldElem}
    g_w::QQFieldElem
    g::QQFieldElem
    h::QQFieldElem
    N::Int
    positive::Union{Bool,Missing}
    cycles::Vector{Vector{Int}}
    face::QQMPolyRingElem
    y0::Vector{Vector{ComplexF64}}
end

"""Whether r is a facet region, `g = g_w`, and not a hidden one, `g > g_w`."""
is_facet(r::Region) = r.g == r.g_w

"""
    regions(f::Family; λ₀=0.3cis(0.7), decades=30, precision=512)

Find the regions of the family `f`.  Returns a vector of `Region`s, sorted by g and w.

All critical points are computed at λ = λ₀ and followed along the straight line to λ = 0
until their scaling (w, g, h) and their limits y⁰ have converged.  Those with the same
scaling form a `Region`.

# Options

- `λ₀`: a generic complex number, for which the critical points do not collide on the way.
- `decades`: the maximal number of decades in λ over which the critical points are followed.
- `precision`: the precision of the arithmetic in bits.  It has to be high, since the
  dominant monomials of hidden classes cancel ever more closely as λ → 0.

If a critical point does not converge, an error is thrown; then increase `decades` or
`precision`.  As a consistency check, every facet class must have as many critical points
as its face twist `y^ν G_w^{−d/2}`, where `G_w` is the face polynomial.  If this check
fails, try another `λ₀` or a higher `precision`.
"""
function regions(f::Family; λ₀=0.3 * cis(0.7), decades=30, precision=512)
    data, σ = scaling_limits(f, λ₀, critical_points(f, λ₀); decades, precision)
    rs = [region(f, key, idx, data, σ) for (key, idx) in classes(data)]
    foreach(r -> check_face_twist(f, r), filter(is_facet, rs))
    return sort(rs; by=r -> (r.g, r.w))
end

"""
The region of the class (w, g, h), which consists of the critical points `idx`.  Their
limits are taken from `data`, and σ is their permutation when λ goes around zero.
"""
function region(f::Family, (w, g, h), idx, data, σ)
    face, g_w = face_polynomial(f.G, f.x, f.λ, w)
    y0 = [data[i].y0 for i in idx]
    order = sortperm(y0; by=p -> fmt.(p))
    idx, y0 = idx[order], y0[order]
    positive = g == g_w || is_positive(f, (; w, g, h))
    return Region(w, g_w, g, h, length(idx), positive, cycles(σ, idx), face, y0)
end

"""
Throw an error unless the facet class r has as many critical points as its face twist
`y^ν G_w^{−d/2}`.  The two numbers are equal, so a mismatch signals a numerical failure.
"""
function check_face_twist(f::Family, r::Region)
    n = count_critical_points(r.face, f.x; ν=f.ν, d=f.d)
    n == r.N || error(
        "the facet region w = $(fmt(r.w)) has $(r.N) critical points, but its face " *
        "twist has $n; try another λ₀ or a higher `precision`",
    )
    return nothing
end

"""The cycles of the permutation σ on the points `idx`, as positions in `idx`."""
function cycles(σ, idx)
    pos = Dict(i => j for (j, i) in enumerate(idx))
    all(i -> haskey(pos, σ[i]), idx) || error("the monodromy mixes regions")
    seen, out = falses(length(idx)), Vector{Int}[]
    for j in eachindex(idx)
        seen[j] && continue
        C = [j]
        while (next = pos[σ[idx[C[end]]]]) != j
            push!(C, next)
        end
        seen[C] .= true
        push!(out, C)
    end
    return out
end

# ---------------------------------------------------------------------------
# Printing

function fmt(q::QQFieldElem)
    return isinteger(q) ? string(numerator(q)) : "$(numerator(q))/$(denominator(q))"
end
fmt(v::AbstractVector{QQFieldElem}) = "(" * join(fmt.(v), ", ") * ")"

"""
Print z with `sigdigits` significant digits, without a real or imaginary part that is
smaller than 10⁻¹⁰ |z|.
"""
function fmt(z::Complex; sigdigits=4)
    keep(t) = abs(t) > 1e-10 * abs(z) ? round(t; sigdigits) : 0.0
    re, imz = keep(real(z)), keep(imag(z))
    return imz == 0 ? string(re) : string(Complex(re, imz))
end

function Base.show(io::IO, r::Region)
    print(io, "Region(w = ", fmt(r.w), ", g_w = ", fmt(r.g_w), ", g = ", fmt(r.g))
    return print(io, ", h = ", fmt(r.h), ", N = ", r.N, ", positive = ", r.positive, ")")
end

function Base.show(io::IO, ::MIME"text/plain", r::Region)
    lines = [
        "$(is_facet(r) ? "Facet" : "Hidden") region, N = $(r.N)",
        "  w = $(fmt(r.w)),  g_w = $(fmt(r.g_w)),  g = $(fmt(r.g)),  h = $(fmt(r.h))",
        "  positive: $(r.positive)",
        "  cycles: " * join("(" * join(C, " ") * ")" for C in r.cycles),
        "  face: $(factor(r.face))",
        ["  y0[$j] = (" * join(fmt.(p), ", ") * ")" for (j, p) in enumerate(r.y0)]...,
    ]
    return print(io, join(lines, "\n"))
end

# ---------------------------------------------------------------------------
# Precompilation: the bubble near threshold has a facet region and a hidden one, so that all
# parts of the code are compiled at installation and not at the first call of `regions`.

@setup_workload begin
    _, (x1, x2), (y,) = polynomial_ring(QQ, :x => 1:2, [:y])
    @compile_workload begin
        for r in regions(Family(x1 + x2 + (x1 + x2)^2 - (4 - 4y) * x1 * x2, y))
            sprint(show, MIME("text/plain"), r)
        end
    end
end

end
