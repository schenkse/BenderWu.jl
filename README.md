# BenderWu.jl

[![Julia ≥ 1.10](https://img.shields.io/badge/Julia-≥1.10-9558B2?logo=julia)](https://julialang.org)
[![No dependencies](https://img.shields.io/badge/dependencies-none-brightgreen)](Project.toml)

BenderWu.jl computes perturbation series for the energy levels and wave functions of one-dimensional quantum systems with polynomial potentials.
It solves the Bender-Wu recursion relations, so the first 100 orders of the anharmonic oscillator take about a tenth of a second in exact rational arithmetic.
You can also work in `Float64`, or in `BigFloat` at any precision.

```julia
using BenderWu

pot = Potential([2 => 1//2, 4 => 1//1])   # V(x) = x²/2 + x⁴
[ε_l(pot, 0, l) for l in 0:2:8]
# 5-element Vector{Rational{BigInt}}:
#       1//2
#       3//4
#     -21//8
#     333//16
#  -30885//128
```

These are the first five terms of the ground-state energy of the quartic anharmonic oscillator,

$$
E_0(g) = \frac{1}{2} + \frac{3}{4} g^2 - \frac{21}{8} g^4 + \frac{333}{16} g^6 - \frac{30885}{128} g^8 + \dots \tag{1}
$$

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/schenkse/BenderWu.jl", rev="stable")
```

The `stable` branch follows the latest release, and `Pkg.update()` moves you to each new one.
To stay on a single release, pass its tag instead, for example `rev="v1.2.1"`.
BenderWu.jl needs Julia 1.10 or later and has no dependencies.

## Conventions

BenderWu.jl expands in the coupling $g$ of

$$
H(g) = -\frac{1}{2}\frac{d^2}{dx^2} + \frac{V(gx)}{g^2},
\qquad
V(x) = \sum_{p \ge 2} c_p\, x^p. \tag{2}
$$

A term $c_p x^p$ of $V$ enters $H(g)$ as $c_p\, g^{p-2} x^p$.
The quadratic term carries no coupling and sets the frequency $\omega = \sqrt{2 c_2}$, so $c_2$ must be positive.
For each level $\nu = 0, 1, 2, \dots$ the package computes the coefficients of

$$
E_\nu(g) = \sum_{l \ge 0} \varepsilon_l^{(\nu)} g^l, \tag{3}
$$

and `ε_l(pot, ν, l)` returns $\varepsilon_l^{(\nu)}$.
Order $l = 0$ is the harmonic oscillator, $\varepsilon_0^{(\nu)} = \omega(\nu + \tfrac12)$.
Odd orders vanish because $H(g)$ is invariant under $g \to -g$, $x \to -x$.

The index `l` counts powers of $g$, which is often not the coupling you think in.
For $V = \tfrac12 x^2 + x^p$ the natural coupling is $\lambda = g^{p-2}$, and order $k$ in $\lambda$ sits at $l = k(p-2)$.
That is $l = 2k$ for a quartic and $l = 4k$ for a sextic.

With several anharmonic terms, $\varepsilon_l^{(\nu)}$ can only be nonzero if $l$ is a sum of the exponents $p - 2$ of the terms present, with repeats allowed.
For $V = \tfrac12 x^2 + x^6 + x^8$ the exponents are 4 and 6.
So $l = 2$ vanishes, and $l = 6$ picks up the first-order contribution of $x^8$:

```julia
pot = Potential([2 => 1//2, 6 => 1//1, 8 => 1//1])
ε_l(pot, 0, 2)   # 0//1
ε_l(pot, 0, 4)   # 15//8, which is ⟨0|x⁶|0⟩
ε_l(pot, 0, 6)   # 105//16, which is ⟨0|x⁸|0⟩
```

The expansion is always around a harmonic minimum at $x = 0$.
For a potential with its minimum elsewhere, shift $x$ first.
The symmetric double well $V = \tfrac12 x^2 (1 - x)^2$, for example, gives $H(g) = -\tfrac12 \partial_x^2 + \tfrac12 x^2 (1 - g x)^2$ with minima at $x = 0$ and $x = 1/g$:

```julia
dw = Potential([2 => 1//2, 3 => -1//1, 4 => 1//2])
[ε_l(dw, 0, l) for l in 0:2:8]   # 1//2, -1//1, -9//2, -89//2, -5013//8
```

This series only knows about one well.
The tunnelling splitting between the two lowest levels is nonperturbative in $g$ and does not appear at any order.

## Defining a potential

`Potential` takes the coefficients either as `power => coefficient` pairs or as a dense vector that starts at $x^2$:

```julia
Potential([2 => 1//2, 4 => 1//1])   # V(x) = x²/2 + x⁴
Potential([1//2, 0//1, 1//1])       # the same potential; entry n multiplies x^(n+1)
```

The coefficient type decides the arithmetic.

| Coefficients | Arithmetic | Good for | Keep in mind |
|---|---|---|---|
| `Rational`, e.g. `1//2` | exact | exact coefficients at any order | $2 c_2$ must be the square of a rational, so that $\omega$ is rational |
| `BigFloat` | any precision you set | high orders when $\omega$ is irrational | build the potential inside `setprecision`, see [Precision](#precision) |
| `Float64` | double precision | quick checks at low order | polynomial fits in $\nu$ go wrong by order 30, see [below](#energy-as-a-polynomial-in-ν) |

Integer coefficients become `Float64`.
`Rational{Int}` becomes `Rational{BigInt}`, so high orders cannot overflow.

`A_kl` and `ε_l` cache their results on the `Potential`.
Create one per potential and reuse it, also across threads.
If memory runs short during a long sweep, `clear_cache!(pot)` empties the cache.

## Usage

### Energy at a single order

`ε_l(pot, ν, l)` computes one coefficient.
It caches every intermediate value, so later queries on the same potential are cheap.

```julia
pot = Potential([2 => 0.5, 4 => 1.0])
ε_l(pot, 1, 0)   # 1.5, which is ω(ν + 1/2)
ε_l(pot, 0, 2)   # 0.75, which is ⟨0|x⁴|0⟩
ε_l(pot, 2, 2)   # 9.75
```

### Many orders at once

`energy_coeffs(pot, ν, N)` returns every energy coefficient up to order $N$ for one level, with order $l$ in entry $l + 1$:

```julia
pot = Potential([2 => 1//2, 3 => 1//1, 4 => 1//1])
ε = energy_coeffs(pot, 0, 150)   # exact, in about 13 ms on 8 threads
```

For rational potentials it runs the recurrence modulo many primes, in parallel on all Julia threads, and recovers the exact result with a proven bound.
At $N = 150$ this is about 40 times faster than exact rational arithmetic on one thread, and about 120 times faster on eight.
`find_epoly` uses the same method.
[docs/certified-energies.md](docs/certified-energies.md) has the derivation and the measurements.

If you also need the wave-function coefficients, fill preallocated arrays with `fill_Akl!`:

```julia
pot = Potential([2 => 1//2, 4 => 1//1])
ν, N = 0, 100
Akl, ε = initialize_Akl_eps(pot, ν, N)
fill_Akl!(Akl, ε, pot, ν, N)
ε[9] == ε_l(pot, ν, 8)   # true, ε[l+1] holds order l
```

At $N = 100$ in `Float64` this is about 100 times faster than calling `ε_l` order by order.
You can reuse `Akl` and `ε` for other levels, orders or potentials, as long as they are at least as large as `initialize_Akl_eps` would make them, have the potential's element type and do not overlap.

### Example: large-order growth

Bender and Wu found that the coefficients of the quartic oscillator grow factorially.
For the ground state,

$$
\varepsilon_{2k}^{(0)} \sim (-1)^{k+1} \sqrt{\frac{6}{\pi^3}}\; 3^k\, \Gamma\left(k + \tfrac{1}{2}\right), \qquad k \to \infty. \tag{4}
$$

The block above computed the exact coefficients up to $k = 50$.
Compare them with the asymptotic formula:

```julia
Γhalf(k) = factorial(big(2k)) * sqrt(big(π)) / (4^big(k) * factorial(big(k)))   # Γ(k + 1/2)
asymptotic(k) = (-1)^(k+1) * sqrt(6 / big(π)^3) * 3^big(k) * Γhalf(k)
[Float64(ε[2k+1] / asymptotic(k)) for k in (10, 25, 50)]
# 0.832, 0.944, 0.973
```

The ratio tends to 1, with the leading correction $1 - \tfrac{95}{72k}$.

### Energy as a polynomial in ν

At fixed order, $\varepsilon_l^{(\nu)}$ is a polynomial in $\nu$.
`find_epoly(pot, l)` returns its coefficients, lowest power first:

```julia
pot = Potential([2 => 1//2, 4 => 1//1])
p = find_epoly(pot, 2)        # [3//4, 3//2, 3//2], so ε₂(ν) = 3/4 + 3ν/2 + 3ν²/2
evaluate_epoly(3, p)          # 75//4, equal to ε_l(pot, 3, 2)
epoly_taylor_derivatives(p)   # [3//2, 3//1], the first and second derivative at ν = 0
```

Use exact or high-precision coefficients here, because fitting a polynomial to values at integer $\nu$ is ill-conditioned.
For the quartic in `Float64`, the worst coefficient is off by about $10^{-12}$ at order 10, by $5 \times 10^{-6}$ at order 20, and by more than 100% at order 30.
The values suffer too: `find_epoly` samples $\nu = 0, \dots, l/2 + 1$, and at order 50 the `Float64` polynomial has a relative error of $6 \times 10^{-4}$ at the sampled level $\nu = 5$.
Beyond the sampled levels it extrapolates poorly, with a relative error of about 90% at $\nu = 50$.
With `BigFloat`, the bits you need grow with the order.
At order 50 it takes about 160 bits for $\tfrac12 x^2 + x^4$ and 320 for $\tfrac12 x^2 + x^3 + x^4$.

### Wave functions

The perturbed eigenstates are

$$
\psi_\nu(x) = e^{-\omega x^2/2} \sum_{l \ge 0} g^l \sum_{k \ge 0} A_{k,l}^{(\nu)} x^k, \tag{5}
$$

normalized by $A_{\nu,0}^{(\nu)} = 1$ and $A_{\nu,l}^{(\nu)} = 0$ for $l > 0$, not to unit norm.
`eigenstate_coeffs(pot, ν, N)` returns all coefficients up to order $N$ as a matrix, with $A_{k,l}^{(\nu)}$ in `Akl[k+1, l+1]`.
`A_kl(pot, ν, k, l)` returns a single coefficient.

```julia
pot = Potential([2 => 1//2, 4 => 1//1])
Akl = eigenstate_coeffs(pot, 0, 2)
Akl[3, 3], Akl[5, 3]   # (-3//4, -1//4), so ψ₀ = e^(-x²/2) (1 - g² (3x²/4 + x⁴/4) + …)
```

### Precision

A `BigFloat` potential computes at the precision and rounding mode that were active when you built it.
Build it inside `setprecision`:

```julia
polys = setprecision(BigFloat, 256) do
    pot = Potential([2 => BigFloat(1//2), 4 => BigFloat(1)])
    [find_epoly(pot, l) for l in 0:2:50]
end
```

Calling the potential under a different precision throws an `ArgumentError`.
For more digits, build a new potential.
Start from exact values as well.
`BigFloat(0.1)` carries the rounding error of the `Float64` literal `0.1`, and no precision setting removes it, so write `BigFloat(1//10)`.

## Function reference

| Function | Returns |
|---|---|
| `Potential(coeffs)` | a potential from `power => coefficient` pairs or a dense vector starting at $x^2$ |
| `clear_cache!(pot)` | `pot` with its cache emptied |
| `ε_l(pot, ν, l)` | the energy coefficient $\varepsilon_l^{(\nu)}$ |
| `energy_coeffs(pot, ν, N)` | the energy coefficients $\varepsilon_l^{(\nu)}$ for $l \le N$, with order `l` in entry `l+1` |
| `initialize_Akl_eps(pot, ν, N)` | zeroed arrays `(Akl, ε)` sized for orders up to `N` |
| `fill_Akl!(Akl, ε, pot, ν, N)` | `nothing`, and fills $\varepsilon_l^{(\nu)}$ into `ε[l+1]` and $A_{k,l}^{(\nu)}$ into `Akl[k+1, l+1]` |
| `find_epoly(pot, l)` | the coefficients of $\varepsilon_l^{(\nu)}$ as a polynomial in $\nu$ |
| `evaluate_epoly(ν, p)` | the polynomial `p` at `ν` |
| `epoly_taylor_derivatives(p)` | the derivatives of `p` at $\nu = 0$, with the `k`-th derivative in entry `k` |
| `eigenstate_coeffs(pot, ν, N)` | the wave-function coefficients $A_{k,l}^{(\nu)}$ for $l \le N$ in `Akl[k+1, l+1]` |
| `A_kl(pot, ν, k, l)` | a single wave-function coefficient $A_{k,l}^{(\nu)}$ |
| `max_k(pot, ν, l)` | the largest $k$ for which $A_{k,l}^{(\nu)}$ can be nonzero |

Every function has a docstring with the details; type `?ε_l` in the REPL.

## Performance

In exact rational arithmetic and up to order 50, BenderWu.jl is between 4 and 300 times faster than the Mathematica package `BenderWu.m` by Sulejmanpasic and Ünsal, depending on the potential and the order.
The quartic ground state to order 50 takes 14 ms here and 110 ms in Mathematica.
[BENCHMARKS.md](BENCHMARKS.md) has the full comparison, and [benchmark/README.md](benchmark/README.md) explains how to rerun it.
These benchmarks time `fill_Akl!`.
`energy_coeffs` computes the same energies much faster, see [docs/certified-energies.md](docs/certified-energies.md).

## References

- C. M. Bender and T. T. Wu, "Anharmonic oscillator", [Phys. Rev. 184, 1231 (1969)](https://doi.org/10.1103/PhysRev.184.1231).
- C. M. Bender and T. T. Wu, "Anharmonic oscillator. II. A study of perturbation theory in large order", [Phys. Rev. D 7, 1620 (1973)](https://doi.org/10.1103/PhysRevD.7.1620).
- T. Sulejmanpasic and M. Ünsal, "Aspects of perturbation theory in quantum mechanics: The BenderWu Mathematica package", [Comput. Phys. Commun. 228, 273 (2018)](https://doi.org/10.1016/j.cpc.2017.11.018), [arXiv:1608.08256](https://arxiv.org/abs/1608.08256).

## Contributing

Bug reports and pull requests are welcome.
[CONTRIBUTING.md](CONTRIBUTING.md) covers the development setup, tests and the release process.

## License and acknowledgements

BenderWu.jl is released under the [MIT license](LICENSE).

> **Built with LLMs:** This project was developed with the help of AI coding tools, primarily [Claude Code](https://claude.ai/code) by Anthropic. All code has been reviewed and is maintained by the author.
