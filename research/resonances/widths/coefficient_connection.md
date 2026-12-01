# Joint coefficient asymptotics and the missing connection constant

This note studies the primary recurrence route. All differential and difference
asymptotics below are **formal derivations** unless marked otherwise. The exact
scaling identities are algebraic identities. The numerical checks support the
local approximations, not a physical width theorem.

## 1. Exact scaling and the three modes

For the even solution write `k=0,2,4,...`, and keep `k` as the spatial Taylor
index, not physical perturbation order. With

$$
\psi=e^{-\beta x^2/2}\sum a_kx^k,\quad
\kappa=gk,\quad c_k=g^{-k/2}a_k,
$$
the exact recurrence is

$$
(\kappa^2+3g\kappa+2g^2)c_{k+2}
-[2\beta\kappa+g(\beta-2E)]c_k
+(\beta^2-1)c_{k-2}+2c_{k-4}=0. \tag{1}
$$
The spacing in `κ` is `2g`. Put

$$
c_k=A(\kappa)e^{\Phi(\kappa)/g},\quad
p=2\Phi',\quad z=e^p.
$$
The leading symbol and its polynomial version are

$$
D=\kappa^2z-2\beta\kappa+(\beta^2-1)z^{-1}+2z^{-2},
\quad z^2D=\kappa^2z^3-2\beta\kappa z^2+(\beta^2-1)z+2. \tag{2}
$$
For `β=1` and positive `κ` near zero the branches are

$$
z_H=2/\kappa-1/2+O(\kappa),\qquad
z_\pm=\pm\kappa^{-1/2}+1/4+O(\kappa^{1/2}).
$$
The positive branches merge at

$$
\kappa_*=16/27,\quad z_*=9/4,
$$
and become a conjugate pair for larger real `κ`. The third root at the merger
is `-9/8`. At large positive `κ` all three roots approach the three branches of
`z³=-2/κ²`. Thus the coefficient problem has three tail modes. This does not
make the even origin problem three dimensional. Its negative-index conditions
and `a₀=1` select a single sequence for each energy. Arbitrary three-value tail
data need not extend to an origin-regular homogeneous Schrödinger solution.

## 2. Transport, including the energy

Taylor expansion of (1), retaining terms of order `g`, gives

$$
2D_p\frac{A'}A+D_{pp}p'+3\kappa z-\beta+2E=0, \tag{3}
$$
where

$$
D_p=\kappa^2z-(\beta^2-1)z^{-1}-4z^{-2},\quad
D_{pp}=\kappa^2z+(\beta^2-1)z^{-1}+8z^{-2}.
$$
In particular, `∂E log A=-∫dκ/Dp`, up to an energy dependent normalization
constant for each mode. Energy enters transport even though it is absent from
the leading characteristic equation. Integrating only the leading eikonal
cannot yield a quantization condition.

## 3. An independent contour construction

The coefficient definition gives an exact Cauchy representation

$$
c_k=\frac1{2\pi i}\oint
e^{\beta q^2/(2g)}\Psi(q)q^{-k}\frac{dq}{q},\quad q=\sqrt g\,x. \tag{4}
$$
Use this as a second construction, not as an assumption about the unknown
connection coefficients. In the forbidden region the scaled Schrödinger
equation has leading momentum `p₀(q)=q√(1-2q²)`. Let

$$
y=q^2,\quad s^2=1-2y,\quad
S=(1-s^3)/6,\quad G=\log\frac{q}{1+s}.
$$
The locally continued spatial solution with exponent `+S/g` has transport
`(qs)^(-1/2)exp(-EG)`. Its Cauchy saddle obeys

$$
\kappa=y(\beta+s),\quad z=1/y. \tag{5}
$$
Eliminating `y,s` reproduces (2) exactly. The Legendre exponent is

$$
\Phi=\beta y/2+(1-s^3)/6-(\kappa/2)\log y,
\quad \Phi'=\tfrac12\log z. \tag{6}
$$
The saddle transport, apart from its constant and the common factor
`√(g/2π)`, is

$$
A=\frac{e^{-EG}}{\sqrt{qs\,H}},\qquad
H=q\frac{d\kappa}{dq}=2\kappa-\frac{2y^2}{s}. \tag{7}
$$
Square roots and logarithms must continue along the saddle path. Setting
`s=κ/y-β` allows all three coefficient branches to be evaluated with this
single formula. Direct substitution of (7) into (3) verifies transport.
This is also checked against the original difference equation below.

Equation (4) makes the global gap precise. A generic origin solution has two
spatial components with unknown coefficients. Saddle integration maps those
coefficients to coefficient-tail modes. A local saddle expansion does not
determine the original coefficients or which steepest-descent contours occur.
The latter depend on deformation of the original closed Cauchy contour around
the spatial branch structure and the outgoing-sector prescription. Taking a
particular saddle contribution with unit multiplier silently supplies that
missing information.

### A cycle action can nevertheless be obtained

The spectral curve itself contains a candidate action without a fitted or
supplied value. Continue from `q=0,s=+1` to the turning point `s=0` and back to
`q=0,s=-1`. Then

$$
\Delta S=\frac{1-(-1)^3}{6}-\frac{1-1^3}{6}=\frac13
=2\int_0^{1/\sqrt2}q\sqrt{1-2q^2}\,dq. \tag{8}
$$
This follows from the recurrence spectral curve through (5)-(6). The Gaussian
term cancels on this cycle, so its value is independent of `β`. The logarithmic
Legendre term must be continued on the same branch, and its endpoint is
singular; (8) describes the spatial period and does not normalize a coefficient
solution at `κ=0`. Calling `exp(-1/3g)` the physical energy displacement still
requires showing that this is the cycle selected by outgoing matching. It is
an identified candidate action, not a derivation of the width or its power.

## 4. The discrete merger has a local Airy model

At the double root for `β=1`,

$$
D_\kappa=2/3,\quad D_{pp}=64/27.
$$
Remove the exponential `z*^(k/2)` and let `t=κ-κ*`. On the scale
`t=O(g^(2/3))`, the leading equation for the remaining amplitude `v` is

$$
\frac{128}{27}g^2 v''+\frac23t\,v=0,
\quad v_{\sigma\sigma}-\sigma v=0,
\quad \sigma=-\left(\frac9{64}\right)^{1/3}\frac{t}{g^{2/3}}. \tag{9}
$$
The first omitted terms, including the energy term in (1), are relatively
`O(g^(1/3))` on bounded `σ` intervals. The third root stays separated and does
not enter this leading two-mode model. The usual Airy connection matrix would
relate *specified normalized local bases*. Choosing which Airy function
represents the physical outgoing solution is an additional step.

The merger is not the physical barrier turning point. By (5) it occurs at
`q²=4/9,s=1/3`. The physical turning point `q²=1/2,s=0` instead maps to `κ=1/2`.
The merger is a coalescence of Cauchy saddles, rather than a zero of the spatial
momentum. Its normalized Airy conversion therefore cannot simply be identified
with the outgoing spatial turning-point connection. A change of `β` moves
these coefficient saddles. This is one reason a local rule based only on the
real double root cannot fix a gauge-independent width.

## 5. Discriminating numerical checks

`coefficient_modes.jl` uses Julia 1.13.3 and only standard libraries. Its
`coefficient_modes.txt` output records 35 passing assertions. This calculation
uses Float64 because its purpose is to test algebraic local errors, not to
resolve an exponentially small imaginary energy.

First, it substitutes the eikonal (6) and transport (7) into the exact recurrence
at `E=1/2,β=1`. The residual is divided by the sum of the absolute values of
the three nonzero recurrence terms. All three branches were checked before
and after the merger. Representative residuals divided by `g²` are

| κ | branch | g=.001 | g=.0005 | g=.00025 |
|---|---|---:|---:|---:|
| .2 | largest positive | 4.879 | 4.871 | 4.867 |
| .4 | smaller positive | 35.62 | 35.76 | 35.83 |
| .58 | larger positive | 3017 | 3113 | 3179 |
| .61 | complex pair, either | 2300 | 2168 | 2114 |
| .8 | negative | 1.613 | 1.610 | 1.608 |
| .8 | complex pair, either | 15.45 | 15.39 | 15.36 |

The limiting residual coefficient grows near the merger, as predicted by the
singularity `Dp=0`. Retaining transport is necessary for this `O(g²)` residual;
an eikonal alone leaves an `O(g)` error. These checks also test its energy
dependent factor at the chosen energy. They do not determine its arbitrary
normalization or test outgoing mode selection.

Second, it initializes the three normalized recurrence entries at the left
edge of `|κ-κ*|≤2g^(2/3)` using the entire Airy solution with `v(0)=1,v'(0)=0`.
It propagates (1) exactly in Float64 after removing `z*^(k/2)` and compares the
whole profile through the merger. The maximum absolute discrepancy divided by
the maximum Airy amplitude is

| g | relative profile error | error / g^(1/3) |
|---:|---:|---:|
| 1e-3 | .6420 | 6.420 |
| 1e-4 | .3188 | 6.868 |
| 1e-5 | .1479 | 6.863 |
| 1e-6 | .06911 | 6.911 |
| 1e-7 | .03202 | 6.898 |
| 1e-8 | .01497 | 6.948 |

At `g=1e-8`, sampled normalized values are

| κ | recurrence | Airy approximation |
|---:|---:|---:|
| .5925833000 | 1.195257030 | 1.195257030 |
| .5925926000 | .994099175 | 1.000000000 |
| .5926018800 | .801254787 | .819184704 |

The initialization selects an arbitrary local Airy combination and sets its
scale. Thus this demonstrates the local uniform model and its predicted error
order across the transition. It is deliberately not presented as a numerical
measurement of the physical Stokes constant. No resonance energy, tunneling
action, or known width was used to initialize this check.

## 6. Precise unresolved step and error standard

The missing lemma is a *normalized, global connection lemma*: starting from
`a₀=1,a₋₂=a₋₄=0` at an actual specified reference energy, identify the coefficient
of the spatial incoming solution in the large-index basis, continue its
canonical normalization through the `κ=0` singular limit and the saddle
mergers, and relate it to the positive-ray outgoing Jost basis. It must track
the Cauchy contour multipliers, phases, and the two parity-related escape ends.
The incoming coefficient must vanish at the resonance.

More explicitly, let `Jin(E,g)` be the incoming coefficient of the exact even
origin solution in a fixed unit-flux basis. For an actual reference energy
`Eref`, rather than an unevaluated formal BW series, one needs a normalized
asymptotic expression for

$$
\delta E=-\frac{J_{\rm in}(E_{\rm ref},g)}
{\partial_EJ_{\rm in}(E_{\rm ref},g)}+\cdots. \tag{10}
$$
Rescaling the outgoing basis cancels from this ratio if done consistently, but
unknown *relative* saddle weights do not. An algebraic absolute error `O(g^N)`
in a root is much larger than the expected displacement for every fixed `N`.
A suitable result would control the *connection ratio* in (10) to relative
`O(g)` after its exponential scale has been separated, and to `O(g²)` to
justify its first fluctuation correction. This work supplies neither estimate.
The local residual and Airy profile checks cannot replace it.

Both a direct discrete WKB calculation and an independent Cauchy contour
construction have therefore been carried far enough to identify a specific
gap. The contour construction exposes their common spectral curve; it does
not remove the global connection problem. The outcome is not an impossibility
theorem for extended BW recursions.

## 7. Input accounting and status

| quantity | input or derivation here | status |
|---|---|---|
| Hamiltonian, parity, origin normalization | supplied physical problem | input |
| outgoing sectors, `exp(-iEt)` convention | must be imposed on the spatial basis | physical input |
| scaled characteristic equation and transport | derived from the exact recurrence | formal local calculation |
| local Airy equation and scale | derived by a two-root expansion | formal, numerically checked |
| cycle period `1/3` | derived from the characteristic curve | exact curve identity, physical identification conditional |
| coupling power `g^(-1/2)` | not determined by this connection calculation | unresolved here |
| absolute prefactor and outgoing sign | not supplied or fitted in this calculation | unresolved here |
| Stokes multiplier and two-channel count | require the normalized global connection lemma | unresolved here |
| known width or numerical resonance energy | not used in local checks | absent |

No novelty claim is made. The equations belong to discrete WKB and coefficient
saddle analysis. The literature comparison in the main report must decide
which aspects reproduce earlier Bender-Wu difference-equation and Hill-series
work. The useful result here is an explicit correspondence and a checked
description of what the local recurrence does and does not fix.
