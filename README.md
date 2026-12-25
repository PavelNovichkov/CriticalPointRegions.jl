# CriticalPointRegions.jl

CriticalPointRegions.jl finds the regions of a Feynman integral, in the sense of the
expansion by regions, including hidden ones such as the potential, Glauber and Landshoff
regions.  It accompanies the paper

> Pavel P. Novichkov, *Critical Points and Asymptotic Expansions of Feynman Integrals*,
> [arXiv:2612.41201](https://arxiv.org/abs/2612.41201).

For generic propagator powers ν and dimension d, the number of master integrals equals the
number of critical points of the integrand x^ν G(x; λ)^(−d/2) in the Lee–Pomeransky (LP)
representation.  As the small parameter λ goes to zero, each critical point scales as a
power of λ, and the paper proposes that those with the same scaling correspond to a
region.  The package computes the critical points numerically and follows them to λ = 0.

## Installation

Julia 1.13.5 or later is required, since earlier versions
[can deadlock](https://github.com/JuliaLang/julia/issues/62753) on several threads.  The
package is not registered, so install it by its URL, together with Nemo.jl, which provides
the polynomials:

```julia
using Pkg
Pkg.add(url="https://github.com/PavelNovichkov/CriticalPointRegions.jl")
Pkg.add("Nemo")
```

## Usage

The input is the LP polynomial G = U + F, the sum of the Symanzik polynomials, with
rational coefficients.  Its variables are the edge parameters x, one for each propagator,
and λ.  For example, for the one-loop bubble with propagators of mass 1 near threshold,
q² = 4 − 4λ:

```julia
using CriticalPointRegions
using Nemo: QQ, polynomial_ring

_, (x1, x2), (λ,) = polynomial_ring(QQ, :x => 1:2, [:λ])
U = x1 + x2
F = U * (x1 + x2) - (4 - 4λ) * x1 * x2
rs = regions(Family(U + F, λ))
foreach(display, rs)
```

```
Hidden region, N = 1
  w = (-1, -1),  g_w = -2,  g = -1,  h = -1
  positive: true
  cycles: (1)
  face: (x[1] - x[2])^2
  y0[1] = (0.06831, 0.06831)
Facet region, N = 2
  w = (0, 0),  g_w = 0,  g = 0,  h = 0
  positive: true
  cycles: (1)(2)
  face: x[1]^2 - 2*x[1]*x[2] + x[1] + x[2]^2 + x[2]
  y0[1] = (-0.2423 + 0.1552im, -0.2552 - 0.1058im)
  y0[2] = (-0.2423 - 0.1552im, -0.2552 + 0.1058im)
```

The first region is the potential one, and the second is the hard one.  `N` is the number
of master integrals of the region, while `w`, `g` and `h` describe the scaling of the
corresponding critical points.  The contribution of the region starts at λ^μ with

    μ = ⟨ν, w⟩ − (d/2) g − h/2.

For ν = (1, 1) and d = 4 − 2ε, this gives μ = 1/2 − ε for the potential region and μ = 0
for the hard one.

A hidden region is expected to contribute to the Feynman integral itself only if it is
`positive`.  To drop those that are not, but keep those for which the test is inconclusive
(`missing`), use

```julia
filter(r -> r.positive !== false, rs)
```

All options and fields are described in the docstrings `?Family`, `?regions` and `?Region`.

## Examples

`examples/` has a script for each family studied in the paper.  To run one from a clone of
this repository, use

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia -t auto --project=. examples/threshold_bubble.jl
```

The largest family, `mandelstam.jl`, takes about six minutes on 32 cores.
