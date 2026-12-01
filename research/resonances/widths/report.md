# Analytic resonance widths and extended Bender-Wu recursions

Continuation of the original [resonance investigation](../report.md), executed
from [RESONANCE_WIDTHS_HANDOFF.md](../RESONANCE_WIDTHS_HANDOFF.md) on the existing `research/resonances` branch.
The starting commit was `65c4ccc45e2dc4add4735872a6f93704c8673c1f`.
The original report, code, and results are preserved. No production code or Git
history was changed. The two untracked task documents present at the start
were left in place.

## Result and limits

The extended inner BW hierarchy retains an exponentially small energy
displacement, but leaves its amplitude arbitrary. The joint small-coupling,
large-spatial-index recurrence has three asymptotic modes, an energy-dependent
transport equation, and a local Airy model. Its spectral curve yields the
candidate action `1/3`. We did **not** obtain the normalized global coefficient
connection that determines the physical coupling power, prefactor, and sign.
The missing step is specified below. This is a failure of the connection
calculation attempted here, not an impossibility theorem about BW extensions.

An independent spatial construction derives the familiar leading width from
the differential equation and outgoing matching. Its next transport calculation
also gives the first fluctuation correction, conditional on canonical
simple-turning-point WKB normalization. This is explicitly a formal WKB
derivation. It does not remove semiclassical matching by rewriting it as BW.

A separate, working exact-arithmetic prototype reconstructs eight fluctuation
orders from BW energy polynomials using the **supplied** Dunne-Unsal relation
and normalized quartic quantization condition. It agrees with independent
fixed-coupling spectral calculations. This is a useful possible package
extension, but neither the identity nor its connection normalization was
derived from the local recurrence in this investigation.

One correction to the original report matters throughout. Outgoing and
incoming states of the same unstable Hamiltonian share the same real formal
perturbative series. Reversing the sign of the quartic coupling changes that
series. The ambiguity concerns the outgoing prescription, not the sign of
the potential coefficient.

Statuses used here are **exact identity**, **formal derivation**, **numerical
evidence**, and **unresolved**. There is no theorem here giving uniform relative
error control on an exponentially small width.

## Conventions and baseline

The problem is

$$
H=-\tfrac12\partial_x^2+\tfrac12x^2-gx^4,\quad g>0,
\qquad \psi(t,x)=e^{-iEt}\psi(x),\quad
E=E_R-i\Gamma/2.
$$
Thus decay has `Im E < 0` and the total width is `Γ = -2 Im E`. Ground-state
initial data are `ψ(0)=1, ψ′(0)=0`. Substitution of
`ψ=exp(-βx²/2)u` gives the exact equation

$$
u''-2\beta xu'+[2E-\beta+(\beta^2-1)x^2+2gx^4]u=0,
$$
and the exact coefficient recurrence

$$
(k+2)(k+1)a_{k+2}
=(2\beta k+\beta-2E)a_k-(\beta^2-1)a_{k-2}-2ga_{k-4}.
\tag{1}
$$
Negative-index coefficients vanish. The polynomial potential passed to the
package is `Potential([1//2, 0//1, -1//1])`. Its BW coupling is `λ`, with
physical coupling `g=λ²`. Hence `ε_l(pot,ν,2m)` is the coefficient of `g^m`.
Throughout, `k` is spatial Taylor index, `l=2m` BW order, `m` physical order,
and `ν` oscillator level. Precision-bound `BigFloat` inputs are rebuilt in
each context; the experiments serialize precision changes.

At positive infinity, outgoing behavior has phase

$$
\psi_{\rm out}\sim x^{-1}
\exp\left[i\left(\sqrt{2g}\,x^3/3-x/(2\sqrt{2g})+\cdots\right)\right].
$$
It decays when continued into `0 < arg x < π/3`. For an even potential,
parity continues this solution to negative infinity, where its current is
negative and therefore also outgoing. The pair of subdominant sectors has
centers `π/6` and `7π/6`. Reversing both sectors conjugates the energy.
The Gaussian `β` changes the coefficient representation; it does not define
these physical sectors.

The pre-existing focused suite passes all 12 tests under Julia 1.13.3.
Low-order checks independently give

$$
e_0=\tfrac12,\quad e_1=-\tfrac34,\quad e_2=-\tfrac{21}8,
\quad e_3=-\tfrac{333}{16},\quad
P_1=(x^4+3x^2)/4.
$$
Two reproduced references, with componentwise convergence checks, are

| `g` | `Re E₀` | `Im E₀` | `Γ₀` |
|---|---:|---:|---:|
| .1 | .39744062982085457359 | -.044706147533224686813 | .089412295066449373626 |
| .001 | .49924735394256461218 | -4.3190198552337055875e-144 | 8.6380397104674111750e-144 |

These roots are validation data, not inputs to the analytical connection
calculations. Root discovery uses BW real-energy seeds and ground-state
continuation from small coupling, with independent complex scaling as a check.
No excited-state spectral claim is made.

## Inner hierarchy and its free amplitude

Introduce `η` independently of `g`,

$$
E=E_{\rm pert}+\eta\mathcal E+O(\eta^2),\quad
\psi=e^{-x^2/2}(P+\eta Q+O(\eta^2)),\quad L=\partial_x^2-2x\partial_x.
$$
Expanding in physical order `m` gives the exact formal hierarchy

$$
LQ_m=-2x^4Q_{m-1}-2\sum_{j=1}^m e_jQ_{m-j}
-2\sum_{j=0}^m\mathcal E_jP_{m-j}.
\tag{2}
$$
Use origin-zero data for every `Q_m`. A reusable basis is the sensitivity
series `R=Σg^mR_m`, where

$$
LR_m=-2x^4R_{m-1}-2\sum_{j=1}^m e_jR_{m-j}-2P_m,
\quad Q_m=\sum_{j=0}^m\mathcal E_jR_{m-j}.
\tag{3}
$$
For any source `f`, the origin-zero inverse of `L` is

$$
(L^{-1}f)(x)=\int_0^x e^{s^2}\int_0^s e^{-t^2}f(t)\,dt\,ds.
\tag{4}
$$
This handles non-polynomial functions without introducing a growing catalog
of special-function identities. In Taylor coefficients,

$$
(k+2)(k+1)r_{k+2,m}=2kr_{k,m}-2r_{k-4,m-1}
-2\sum_{j=1}^me_jr_{k,m-j}-2p_{k,m}.
\tag{5}
$$
For example,

$$
R_0'=-2e^{x^2}\int_0^x e^{-t^2}dt,\quad
R_0\sim-\frac{\sqrt\pi}{2x}e^{x^2},\quad
r_{2n,0}=-\frac{2^{2n-1}(n-1)!}{(2n)!}.
$$
The prototype verifies equations (3)-(5) through `m=3`, spatial degree 32,
using exact rationals. Higher sensitivities retain logarithms and subleading
terms through the integral representation; a fixed-`x` Taylor truncation
cannot be evaluated at `x∼g^(-1/2)` as an asymptotic matching approximation.
See [inner_uniform.md](inner_uniform.md) and [inner_checks.jl](inner_checks.jl).

Polynomial support would eliminate the correction. A nonconstant polynomial
`Q₀` has a highest-degree term retained by `L`, so it cannot solve
`LQ₀=-2𝓔₀` unless `𝓔₀=0`. Applying this argument inductively removes the
whole linear energy displacement. Non-polynomial sensitivities are necessary.

They are not sufficient. Multiplying `η(g)` by any nonzero formal factor and
dividing `𝓔,Q` by it preserves every local equation. No `∂g` occurs in the
Schrödinger equation, so even the exponential scale of `η` is undetermined
here. Origin normalization removes the homogeneous wavefunction addition,
but leaves an energy displacement to be fixed globally. An outgoing basis
can also be rescaled; a physical connection ratio must cancel that choice.

`Epert` remains formal in these manipulations. We do not evaluate an exact
function at a divergent series. A global Newton-like connection calculation
would require an actual reference energy or a stated summation prescription;
changing that prescription shifts exponentially small terms between sectors.

## Coefficient-space connection attempt

Set `κ=gk`, `c_k=g^(-k/2)a_k`. Equation (1) becomes

$$
(\kappa^2+3g\kappa+2g^2)c_{k+2}
-[2\beta\kappa+g(\beta-2E)]c_k
+(\beta^2-1)c_{k-2}+2c_{k-4}=0.
\tag{6}
$$
This is an exact rescaling, with `κ` spacing `2g`. For
`c_k=A(κ)exp[Φ(κ)/g]`, put `p=2Φ′`, `z=exp p`. The leading symbol is

$$
D=\kappa^2z-2\beta\kappa+(\beta^2-1)z^{-1}+2z^{-2}=0.
\tag{7}
$$
At `β=1`, the three small-`κ` branches are
`2/κ-1/2+…`, `κ^(-1/2)+1/4+…`, and `-κ^(-1/2)+1/4+…`.
The two positive branches coalesce at `κ*=16/27, z*=9/4`, leaving a third
root `-9/8`. Beyond the merger they form a conjugate pair. All three large-`κ`
branches tend to the roots of `z³=-2/κ²`.

Keeping the next terms gives the formal transport equation

$$
2D_p A'/A+D_{pp}p'+3\kappa z-\beta+2E=0.
\tag{8}
$$
This is where energy first enters. Leading eikonals alone cannot quantize it.
Near the merger, removal of `z*^(k/2)` gives

$$
\frac{128}{27}g^2v''+\frac23(\kappa-\kappa_*)v=0,
\quad \sigma=-\left(\frac9{64}\right)^{1/3}
\frac{\kappa-\kappa_*}{g^{2/3}},\quad v_{\sigma\sigma}=\sigma v.
\tag{9}
$$
The local omitted terms are of relative order `g^(1/3)` on bounded `σ`
intervals. Selecting an Airy combination by the desired final sign would
insert the physical connection information rather than derive it.

We attempted an independent connection construction using the exact Cauchy
coefficient integral. Let `q=√g x`, `y=q²`, `s²=1-2y`. Its saddle equations are

$$
c_k=\frac1{2\pi i}\oint e^{\beta q^2/(2g)}\Psi(q)q^{-k}\frac{dq}{q},
\qquad \kappa=y(\beta+s),\quad z=1/y.
\tag{10}
$$
Eliminating `y,s` gives precisely (7). The saddle exponent and transport are

$$
\Phi=\frac{\beta y}{2}+\frac{1-s^3}{6}-\frac\kappa2\log y,
\quad
A\propto\frac{\exp[-E\log(q/(1+s))]}{\sqrt{qsH}},
\quad H=2\kappa-2y^2/s.
\tag{11}
$$
Direct substitution checks (8). Continuing the curve from `s=+1` at `q=0`,
through `s=0`, back to `s=-1` gives a period

$$
\Delta S=\frac13=2\int_0^{1/\sqrt2}q\sqrt{1-2q^2}\,dq.
\tag{12}
$$
This candidate action comes from the characteristic curve, without fitting
widths or inserting its known value. The Gaussian cancels from the cycle.
It does not establish the cycle's physical multiplier. Notably, the coefficient
merger maps to `q²=4/9`; the spatial turning point `q²=1/2` maps to `κ=1/2`.
The coefficient Airy merger is a Cauchy saddle merger, not the spatial escape
turning point. A gauge change moves it. Equating these connections is invalid.

Concrete checks substitute all three eikonal/transport modes into (6) on both
sides of the merger. Their normalized residual is `O(g²)`, with the expected
growth of its coefficient near the merger. Propagating a normalized local
Airy profile through the exact recurrence gives maximum relative profile
errors `.148`, `.0691`, `.0320`, `.0150` at `g=10^-5,…,10^-8`, consistent
with `6.9g^(1/3)`. These are arbitrary local Airy data, not outgoing data.
There are 35 passing assertions. Full equations, tables, and limitations are
in [coefficient_connection.md](coefficient_connection.md) and
[coefficient_modes.txt](coefficient_modes.txt).

The unresolved lemma is a **normalized global connection** from the
origin-selected sequence through the singular `κ→0` limit and saddle mergers
to a unit-flux incoming/outgoing spatial basis. It must determine Cauchy
contour multipliers, including phases. If `Jin` is the incoming coefficient,
one needs, at an actual specified reference energy,

$$
\delta E=-J_{\rm in}(E_{\rm ref},g)/
\partial_EJ_{\rm in}(E_{\rm ref},g)+\cdots.
\tag{13}
$$
We have not calculated this ratio from the recurrence. Absolute `O(g^N)` root
errors for any fixed `N` would swamp the desired displacement. What is needed
is relative control after separating the exponential, `O(g)` for the leading
term and `O(g²)` for its first correction. Neither the local Airy experiment
nor fixed-coupling termination supplies that estimate.

## Continuous oscillator index and independent spatial matching

Let `Dα(y)` satisfy `Dα″=(y²/4-B)Dα`, `B=α+1/2`, and set
`ψ=Dα(y(x))/√y′(x)`. The transformed equation is the exact identity

$$
y'^2(y^2/4-B)-\tfrac12\{y,x\}=x^2-2gx^4-2E,
\tag{14}
$$
where `{y,x}` is the Schwarzian derivative. Polynomial recursion in this
equation gives, at first order,

$$
y=\sqrt2[x-g(x^3+3Bx)/4]+O(g^2),\qquad
E=B-g(3B^2/2+3/8)+O(g^2).
\tag{15}
$$
These identities are checked exactly at four rational indices. The second
parabolic-cylinder exponential has a coefficient proportional to
`1/Γ(1/2-B)`. A small complex `δB` retains it, with `δE=E_BδB`, but (14)
alone does not determine `δB`. Its global relation to outgoing data is still
required. This reproduces the division between local coordinate recursion
and global quantization in [uniform WKB](https://arxiv.org/abs/1401.5202).

The scaled equation makes the independent spatial calculation transparent,

$$
-\tfrac12 g^2\Psi''+(q^2/2-q^4)\Psi=gE\Psi.
$$
Put `s=√(1-2q²)`, `p₀=qs`, `S=(1-s³)/6`. Matching the harmonic tail to
the first outer transport solution gives

$$
\Psi\sim\sqrt{\frac2{s(1+s)}}e^{-S/g}.
\tag{16}
$$
At the outer turn the coefficient of the solution growing toward the well
is therefore `C=2^(1/4)exp[-1/(6g)]` in the `p₀^(-1/2)` normalization.
The local Airy functions have growing/decaying coefficients in the ratio
`1 : 1/2`; the outgoing combination is `Bi+i Ai`. On the allowed side it
has positive phase and current. This fixes the relative forbidden-region
coefficient as `i/2`. Its current in the original coordinate is
`j=|C|²/√g`. The norm inside the well is `√π` at leading order. The two
escape ends then give

$$
\Gamma=\frac{2j}{\sqrt\pi}
\sim2\sqrt{\frac2{\pi g}}e^{-1/(3g)},\qquad
\operatorname{Im}E=-\sqrt{\frac2{\pi g}}e^{-1/(3g)}.
\tag{17}
$$
Here the power, prefactor, and sign have a transparent origin. Airy
asymptotics supply the normalized simple-turning-point connection; they are
not inferred from the coefficient merger or from the known width. Reversing
the outgoing phase gives `Bi-i Ai` and the conjugate displacement.

The next transport equation, derived from the Riccati equation, gives

$$
\log\Psi=-S/g+\tfrac12\log\frac2{s(1+s)}
+g[V(s)-17/12]+\cdots,
\quad
V=\frac5{12s^3}+\frac1{2s^2}+\frac1{4s}+\frac1{2(s+1)}.
\tag{18}
$$
The constant follows by harmonic matching, `V(1)=17/12`. Turning-point
normalization must retain the finite term of `V`, not merely its poles.
Expanding the action about the energy-shifted turn and the next canonical
WKB transport gives this same `V`; the endpoint prescription uses the
continued simple-turning WKB primitive. In that formal convention,

$$
C=2^{1/4}e^{-1/(6g)}[1-17g/12+\cdots],\qquad
N=\sqrt\pi[1+9g/8+\cdots],
$$
and hence

$$
\Gamma\sim2\sqrt{\frac2{\pi g}}e^{-1/(3g)}
[1-(17/6+9/8)g+\cdots]
=2\sqrt{\frac2{\pi g}}e^{-1/(3g)}[1-95g/24+\cdots].
\tag{19}
$$
The derivation and endpoint accounting are in [inner_uniform.md](inner_uniform.md).
An [independent audit](audit.md) checks the primitive, its finite terms, the
scaled current, the sign, and the two escape channels.
Equation (19) is a **formal spatial WKB result**, conditional on its stated
canonical endpoint normalization. Exact source/primitive checks and numerical
width agreement support it, but do not prove uniform exponentially accurate
matching. This route derives the asymptotic quantities from the differential
equation using semiclassical tools. It relaxes the original wish to avoid
semiclassical matching; it does not complete equation (13).

## Established reconstruction from exact BW polynomials

Use the already normalized quartic quantization condition, in the stable
coupling `λ`,

$$
\frac1{\Gamma(1/2-B)}=\frac1{\sqrt{2\pi}}
\left(\frac4\lambda\right)^B e^{-\mathcal A},\qquad
E_B=3\lambda B+3\lambda^2\mathcal A_\lambda.
\tag{20}
$$
These are supplied relations, checked against equations 29 and 37 of
[Gahramanov and Tezgin](https://arxiv.org/abs/1512.08466).
Setting `λ=-g` gives

$$
E_B=-3gB-3g^2\mathcal A_g,\quad
\mathcal A=\frac1{3g}+C(B)+\sum_{m\ge1}a_m(B)g^m,
\quad a_m=-e'_{m+1}(B)/(3m).
\tag{21}
$$
The coefficient `-3` already fixes the action through the constant term
`E_B=1+…`. It would be incorrect to call this an extraction of the action
from BW alone. Also, differentiation does not fix `C(B)`. We choose `C=0`
because equation (20) uses that connection normalization. A different `C`
multiplies the amplitude by `exp[-C(B)]`.

For the outgoing lip `λ=-g-i0`, `log(4/λ)=log(4/g)+iπ`. The reciprocal
gamma pole at `B=ν+1/2+δB` gives

$$
\delta B=-\frac i{\nu!\sqrt{2\pi}}
(4/g)^{\nu+1/2}e^{-\mathcal A}+\cdots.
$$
Consequently the leading exponential sector of the total width is

$$
\Gamma_\nu^{(1)}=2\sqrt{\frac2{\pi g}}\frac{(4/g)^\nu}{\nu!}
e^{-1/(3g)}F_\nu(g),\quad
F_\nu=\left.E_Be^{-\sum a_mg^m}\right|_{B=\nu+1/2}.
\tag{22}
$$
The two channels are already included in this normalized quantization
condition; multiplying (22) by another factor of two would be wrong.

The module [WidthReconstruction.jl](WidthReconstruction.jl) calls the actual
`find_epoly(2m,pot)` API and differentiates its polynomial in `ν`. Since
`B=ν+1/2`, the derivatives are identical. It uses exact `Rational{BigInt}`
arithmetic and

$$
h_0=1,\quad h_m=-\frac1m\sum_{j=1}^m ja_jh_{m-j},\quad
f_m=\sum_{j=0}^me_j'h_{m-j},\quad e_0'=1.
$$
The output begins

$$
\begin{aligned}
e'_1&=-3/2,&e'_2&=-59/8,&e'_3&=-1041/16,\\
a_1&=59/24,&a_2&=347/32,\\
F_0&=1-\frac{95}{24}g-\frac{13259}{1152}g^2
-\frac{8956043}{82944}g^3
-\frac{11481557783}{7962624}g^4+\cdots.
\end{aligned}
$$
All eight generated orders, checks of the differential identities, and the
comparison with the independent iterative BW path are saved in
[reconstruction.txt](results/reconstruction.txt). The excited-state symbolic
check gives `f₁(ν)=-(102ν²+174ν+95)/24` for `ν=0,…,4`; it does not claim
to identify excited numerical roots. These reproduce published results in
[arXiv:1608.08119](https://arxiv.org/abs/1608.08119), section 3.2.

`F` is an asymptotic fluctuation series within the first exponential sector.
Neither increasing its order indefinitely at fixed `g` nor using (22)
alone computes the full complex energy. Other sectors, their logarithms,
and a summation convention are separate requirements.

## Large-order extraction without inserting the action

For completeness, consider an alternative which uses only a finite BW
coefficient list plus a **dispersion assumption**. Let
`E_st(λ)` be the stable-coupling energy. On its negative cut the outgoing
lower lip has `Im E_st(-s-i0)=-ρ(s)`, while the upper lip has `+ρ(s)`.
A subtracted Cauchy dispersion relation therefore gives, at large order,

$$
c_m\sim\frac{(-1)^{m+1}}\pi\int_0^\infty
\rho(s)s^{-m-1}ds,\quad e_m=(-1)^mc_m
\sim-\frac1\pi\int_0^\infty\rho(s)s^{-m-1}ds.
$$
Inserting a single dominant form
`ρ(s)∼C s^(-b)exp(-A/s)(1+Σd_js^j)` and changing variable `t=A/s`
gives

$$
e_m\sim-\frac C\pi A^{-m-b}\Gamma(m+b)
\left[1+\sum_{j\ge1}d_jA^j
\frac{\Gamma(m+b-j)}{\Gamma(m+b)}\right].
\tag{23}
$$
This derives the sign and cut convention rather than assuming them. Competing
cycles or singularities would require additional terms. A real coefficient
list alone does not choose outgoing over incoming; that uses the cut lip.

We generated ground-state coefficients through physical order 140 exactly,
then fitted ratios to `αm+β+Σ c_j/m^j` at six spaced orders. No action,
power, or width normalization is inserted in this fit. It estimates
`A=1/α`, `b=1+β/α`; the ratio's first inverse-power coefficient is `-d₁`.
Representative four-inverse-power fits are

| largest `m` | estimated `A` | estimated `b` | raw estimated `C` | corrected estimated `C` |
|---:|---:|---:|---:|---:|
| 60 | .333333477109 | .500136161587 | .779349646882 | .796781858351 |
| 100 | .333333335841 | .500004195175 | .787178159841 | .797749145837 |
| 140 | .333333333570 | .500000566940 | .790281181664 | .797826254519 |

The raw normalization still has its predicted `O(1/m)` fluctuation bias.
The output also corrects it using the **fitted**, rather than supplied,
`d₁`. For comparison only, `sqrt(2/π)=.797884560803…`. Parameter errors
in `A,b` are amplified in the normalization estimate. Changing fit order and
window matters, especially at low `m`. This is finite-data numerical
evidence under (23), not analytic asymptotics of the BW recursion and not a
new proof of a resurgent relation.

## Numerical discrimination and asymptotic residuals

All new Julia runs used Julia 1.13.3 on an Apple M1 Pro, one Julia thread,
with the existing research environment. The spectral script records eight
BLAS threads. No dependency installation was required. Timings include
compilation and are reproducibility records, not controlled benchmarks.

Taylor termination uses `N=1800`, 512 bits for `g≥.005`, and `N=3000`,
900 bits for `.002,.001`. Each root is recomputed with `N+400`, an extra
160 bits, a second Gaussian `exp(-iπ/3)` versus `exp(-iπ/4)`, and the
opposite Gaussian prescription for the conjugate problem. Every comparison
resolves the imaginary component by at least 25 relative decimal digits.
The code records individual rather than combined changes. These checks
support the printed 20-digit values; they are not rigorous error bounds.

Independent complex scaling increases the full harmonic-basis cutoff before
parity reduction. In particular, at `g=.001`, 900 bits,

| full cutoff `M` | `Im E` | relative digits versus Taylor result |
|---:|---:|---:|
| 400 | +1.14413518417e-129 | wrong sign and scale |
| 600 | -4.31901985523e-144 | 58 |
| 800 | -4.31901985523e-144 | 127 |

Changing precision and rotation independently at `M=800` confirms over 126
digits. At `.1` and `.02`, increased cutoffs `200,300,400` also converge
componentwise. No assumption that convergence of `Re E` certifies `Im E`
is used. See [spectral.txt](results/spectral.txt) for all energies and settings.

For a truncation `S_M=Σ_{m=0}^M f_mg^m`, the measured relative total-width
errors `Γ^(1)[S_M]/Γ_spectral - 1` are

| `g` | `M=0` | `M=2` | `M=4` | `M=8` |
|---:|---:|---:|---:|---:|
| .1 | 1.013 | -.0153 | -.523 | -9.382 |
| .05 | .357 | .0493 | .0188 | -.0265 |
| .02 | .0929 | .00135 | .000152 | .0000133 |
| .01 | .0426 | .000131 | .00000314 | 1.13e-8 |
| .005 | .0205 | .0000148 | 8.49e-8 | 1.74e-11 |
| .002 | .00803 | 8.95e-7 | 8.05e-10 | 4.05e-15 |
| .001 | .00399 | 1.10e-7 | 2.45e-11 | 7.62e-18 |

More orders can make the approximation worse; at `.1` the eighth-order
truncation even predicts a negative width. This is why the prototype requires
an explicit truncation and offers no accuracy certification.

The spectral ratio `Fexact=-Im E/[sqrt(2/(πg))exp(-1/(3g))]` also tests
the *power of the remainder*. For `.005,.002,.001`,
`(Fexact-S₂)/g³ = -115.8521,-110.9607,-109.4434`, approaching
`f₃=-107.9769845`. For the same couplings,
`(Fexact-S₄)/g⁵ = -26618.30,-24953.60,-24450.83`, approaching
`f₅=-23970.76135`. Higher algebraic terms account for the visible approach.
These residuals support the claimed fluctuation order; they cannot isolate
further exponential sectors from a finite asymptotic subtraction.

## Input accounting by route

No numerical energies or fitted constants enter the symbolic recurrences or
the spatial leading matching. All fitted quantities occur only in the
explicit large-order experiment.

| Route | supplied information | quantities obtained | missing or conditional information | validation |
|---|---|---|---|---|
| Finite ordinary BW | Hamiltonian, polynomial support, oscillator normalization | real `e_m`, polynomial `P_m` | exponential sector absent | exact low orders |
| Extended inner hierarchy | Hamiltonian, origin data; free `η𝓔` | non-polynomial sensitivity functions | action, amplitude, power, sign all free | exact substitution through `m=3` |
| Joint coefficient connection | exact recurrence, origin data; outgoing sectors specified as target | characteristic curve, transport, local Airy scale, candidate period `1/3` | global contour/Stokes multipliers, physical power/prefactor/sign | `O(g²)` residuals and `O(g^(1/3))` transition profile |
| Spatial/continuous-index route | differential equation, oscillator origin matching, outgoing phase, canonical simple-turning Airy/WKB normalization | formal action, `g^(-1/2)`, normalization, sign; conditional first correction | uniform relative error control; higher-turning continuation theorem used as asymptotic tool | exact transport identities, flux audit, spectral residuals |
| Established reconstruction | BW polynomials **plus** normalized quartic quantization, DU coefficient `-3`, `C(B)=0`, outgoing lip | exact fluctuation coefficients; first-exponential width after truncation | supplied relations already contain action and connection normalization; summation and other sectors separate | published rational coefficients and spectral widths |
| Large-order fit | finite BW list, single-cut dispersion and one-dominant-sector assumptions, chosen lip | fitted action, power, normalization, first fluctuation | not a normalized recurrence derivation; systematic fit error unbounded | window/order comparison; known constants only for validation |
| Fixed-coupling spectral solver | potential, physical sectors, truncation and precision | complex spectral root | numerical convergence, root identity and tiny-component checks needed | independent complex scaling, gauge/angle/sign checks |

## Prior work, feasibility, and recommendation

The [literature audit](literature.md) records primary equations, conventions,
and access limitations. Bender and Wu's [1973 paper](https://doi.org/10.1103/PhysRevD.7.1620)
already derives large-order perturbative behavior using difference equations
and generating functions, independently of its WKB analysis. Its publisher
PDF could not be accessed; a damaged OCR transcript permits only a structural
comparison. It would be unjustified to claim a new recurrence origin for the
quartic exponential without an equation-level comparison.

[Znojil's Hill-determinant analysis](https://arxiv.org/abs/math-ph/0410009),
sections 4.1-4.3, explicitly treats Gaussian-dependent coefficient dominance,
spatial growing modes, and two-coefficient termination. It is close prior art
to the original report's selection discussion. The mechanism should not be
claimed as new. Its fixed-coupling results do not fill our small-coupling
connection gap. Killingbeck's 2007 Hill-series paper was not available in
full; we make no equation-level priority claim concerning it.

The continuous-index construction reproduces the logic of uniform WKB.
The reconstruction reproduces known quartic formulas. The new artifacts are
an implementation and a checked account of the relation between coefficient
saddles and the spatial curve, including the distinction between their
turning points. No claim of a new analytic width formula or publishable
connection theorem is supported by this investigation.

A minimal useful package proposal is an explicitly named
`quartic_width_fluctuations(M; ν=0)` returning exact `f₀,…,f_M`, with
documentation that its derivation uses the quartic reconstruction identity.
Evaluation should require a user-selected truncation and state that it is
the first exponential sector. The existing `Potential`, `find_epoly`, and
exact arithmetic already suffice. This should stay a quartic-specific
research helper until there is demand and a clear accuracy policy; the
unchanged DU identity is not valid for arbitrary higher-degree potentials.

Sensitivity tables and coefficient connection modes are useful research
objects, but an API called `connection_coefficient` would promise a quantity
we have not determined. A numerical resonance solver is a separate project
requiring explicit outgoing sectors, state continuation, and componentwise
convergence control. The old wrapper's level-selection and general-potential
Gaussian limitations remain outside the scope of this continuation.

Extended BW relations can therefore represent the width sector and expose
its candidate action, while a global outgoing connection remains necessary.
Here it was derived formally in spatial WKB, supplied in the established
reconstruction, and enforced numerically in the fixed-coupling solver. It
was not derived as a normalized coefficient-space connection. The code and
the precise missing lemma make that distinction testable.

## Reproduction

From the repository root, using the existing research Julia environment:

```sh
julia --project=research/resonances research/resonances/test/runtests.jl
julia --project=research/resonances research/resonances/widths/inner_checks.jl
julia --project=research/resonances research/resonances/widths/coefficient_modes.jl
julia --project=research/resonances research/resonances/widths/check_reconstruction.jl
julia --project=research/resonances research/resonances/widths/check_spectral.jl
```

The new code uses the existing package and Julia standard libraries. It does
not need Python, a symbolic package, downloaded data, or background services.
The scripts contain their exact inputs and assertions; concise outputs are
preserved alongside them. The run times describe single runs with compilation,
not a speed comparison between methods.
