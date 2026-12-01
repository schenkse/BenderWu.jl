# Inner sensitivity and a spatial connection calculation

This note separates an exact local extension of BW from a formal spatial WKB connection. The latter derives the ground-state action, prefactor, sign, and first correction from the differential equation, but uses the canonical simple-turning-point connection. It does **not** solve the requested coefficient-space connection problem or prove an exponentially accurate error bound.

## Exact inner hierarchy

Write the origin-normalized solution as

$$
\psi=e^{-x^2/2}u,\qquad
Lu+(2E-1+2gx^4)u=0,\qquad L=\partial_x^2-2x\partial_x.
$$
At the formal ground energy $E_{\rm pert}=\sum e_mg^m$, the polynomial solution is $P=\sum P_mg^m$, with $P_0=1$ and $P_m(0)=0$ for $m>0$. In this note $m$ is physical order, so package order is $l=2m$. Direct substitution gives

$$
LP_m=-2x^4P_{m-1}-2\sum_{j=1}^me_jP_{m-j}.
$$
The first data are

$$
e_0=\tfrac12,\quad e_1=-\tfrac34,\quad e_2=-\tfrac{21}8,
\quad e_3=-\tfrac{333}{16},\qquad P_1=\tfrac14x^4+\tfrac34x^2.
$$
Differentiate the exact origin-normalized regular solution with respect to energy before inserting formal series. Its formal sensitivity $R=\sum R_mg^m$ obeys

$$
LR_m=-2x^4R_{m-1}-2\sum_{j=1}^me_jR_{m-j}-2P_m,
\qquad R_m(0)=R'_m(0)=0.
\tag{I1}
$$
The inverse with these initial data is explicit,

$$
\mathcal G f(x)=\int_0^x e^{s^2}\int_0^s e^{-t^2}f(t)\,dt\,ds,
\qquad L\mathcal G f=f.
\tag{I2}
$$
Thus nested Gaussian integrals form a usable basis at every order. No finite special-function closure is needed. If $\mathcal E=\sum\mathcal E_mg^m$, the first exponential sector is

$$
Q_m=\sum_{j=0}^m\mathcal E_jR_{m-j}.
$$
This gives exactly the hierarchy in the handoff. For Taylor coefficients, with all negative indices zero,

$$
(k+2)(k+1)r_{m,k+2}=2kr_{m,k}
-2r_{m-1,k-4}-2\sum_{j=1}^me_jr_{m-j,k}-2p_{m,k}.
\tag{I3}
$$
Some explicitly checked sensitivity coefficients are

| $m$ | $[x^2]R_m$ | $[x^4]R_m$ | $[x^6]R_m$ | $[x^8]R_m$ |
|---|---:|---:|---:|---:|
| 0 | $-1$ | $-1/3$ | $-4/45$ | $-2/105$ |
| 1 | 0 | $-1/4$ | $-1/10$ | $1/84$ |
| 2 | 0 | $-7/8$ | $-59/160$ | $-67/672$ |
| 3 | 0 | $-111/16$ | $-93/32$ | $-3511/4480$ |

At order zero,

$$
R'_0=-2e^{x^2}\int_0^xe^{-t^2}\,dt,\qquad
[x^{2n}]R_0=-\frac{2^{2n-1}(n-1)!}{(2n)!}.
$$
In particular, the large positive real $x$ expansion includes both pieces

$$
R_0\sim-\frac{\sqrt\pi}{2x}e^{x^2}
\left(1+\frac1{2x^2}+\frac3{4x^4}+\cdots\right)
+\log x+C+\frac1{4x^2}+\cdots.
\tag{I4}
$$
The logarithm is smaller than the exponential on this ray, but is part of the decaying-wave energy derivative after restoring the Gaussian. It cannot be discarded in a matching problem without checking its role.

**Proved local freedom.** There is no $\partial_g$ in the equation. Multiplying $\eta$ by any nonzero function $h(g)$, and dividing $\mathcal E$ and $Q$ by it, leaves the same sector. The local hierarchy fixes neither the action nor a scalar amplitude. Multiplication of a chosen outgoing basis also changes its connection coefficient, but not its zero. Origin normalization removes homogeneous additions to $R_m$; it does not remove the freedom in $\mathcal E_m$.

Requiring $Q_m$ to remain polynomial forces every $\mathcal E_m$ to vanish. At the first nonzero sector order its equation is $LQ_m=-2\mathcal E_m$. A nonconstant polynomial has a nonzero highest-degree term under $L$; a constant has zero image. Hence no such polynomial exists unless $\mathcal E_m=0$.

For an actual regular solution and actual outgoing/incoming solutions, the missing quantity is

$$
J(E,g)=\frac{W[\psi_{\rm reg},f_{\rm out}]}{W[f_{\rm in},f_{\rm out}]},
\qquad J(E,g)=0.
\tag{I5}
$$
If an actual reference energy $E_{\rm ref}$ is specified and lies sufficiently close to a simple root, its leading displacement is $-J(E_{\rm ref},g)/J_E(E_{\rm ref},g)$. A formal $E_{\rm pert}$ is not an argument of an actual function. Any use of this formula beyond formal series must specify a reference or summation convention. Different references can shift exponentially small terms between the baseline and displacement.

## Continuous oscillator index

Let $D_{B-1/2}(y)$ solve

$$
D''+(B-y^2/4)D=0.
$$
For $\psi=(y')^{-1/2}D(y)$, direct differentiation gives the exact coordinate equation

$$
y'^2\left(\frac{y^2}{4}-B\right)-\frac12\{y,x\}
=x^2-2gx^4-2E(B,g),
\quad
\{y,x\}=\frac{y'''}{y'}-\frac32\left(\frac{y''}{y'}\right)^2.
\tag{I6}
$$
An odd local coordinate and regularity determine a polynomial hierarchy. In particular,

$$
y=\sqrt2\left[x-\frac g4(x^3+3Bx)\right]+O(g^2),
\quad E(B,g)=B-g\left(\frac32B^2+\frac38\right)+O(g^2).
\tag{I7}
$$
For $y=\sqrt2[x+gf]$, the first-order coordinate equation is

$$
2xf+2(x^2-2B)f'-\tfrac12f'''=-2x^4-2e_1(B).
$$
Taking $f=ax^3+bx$ gives $a=-1/4$, $b=-3B/4$, and the energy above. At $B=1/2$, normalization by $\sqrt{y'(0)/y'(x)}$ reproduces $P_1$ exactly.

The even origin solution is locally represented by

$$
\psi_{\rm even}=\sqrt{\frac{y'(0)}{y'(x)}}
\frac{D_{B-1/2}(y)+D_{B-1/2}(-y)}{2D_{B-1/2}(0)}.
\tag{I8}
$$
The growing part of $D_{B-1/2}(-y)$ is proportional to $1/\Gamma(1/2-B)$. At $B=1/2+\delta B$, its derivative reproduces the $-\sqrt\pi\delta B\,e^{x^2/2}/(2x)$ in (I4). Thus continuous index retains the solution which polynomial BW excludes, and $\delta E=E_B\delta B$. It still needs (I5); replacing Hermite polynomials by $D$ alone supplies no outgoing quantization condition. Standard function conventions were checked against [DLMF 12.2](https://dlmf.nist.gov/12.2).

At barrier scale $q=\sqrt g\,x$, write $y=u(q,g)/\sqrt g$. Then (I6) becomes

$$
u'^2(u^2/4-gB)-\frac{g^2}{2}\{u,q\}
=q^2-2q^4-2gE.
\tag{I9}
$$
Its leading solution is $u_0^2=\tfrac23[1-(1-2q^2)^{3/2}]$, with $u_0\sim\sqrt2q$. This is a uniform WKB Liouville coordinate. Its Taylor expansion around zero gives the inner coordinate; continuation to the turning point is the additional global step. The distinction between local coordinate recursion and global quantization is also central in [Dunne and Ünsal, sections II and III](https://arxiv.org/html/1401.5202v2).

## Independent spatial connection through the first fluctuation

**Formal derivation, conditional on canonical simple-turning-point connection.** This construction is ordinary spatial WKB, not a new recurrence method. It supplies no fitted action, width, or normalization. Its asymptotic connection tool is accounted for below.

The scaled equation is

$$
\Psi''=g^{-2}(q^2-2q^4-2gE)\Psi.
$$
Set $s=\sqrt{1-2q^2}$ and $p_0=qs$. In the forbidden interval away from both endpoints, put

$$
\partial_q\log\Psi=-p_0/g+S_0+gS_1+\cdots.
$$
Using $E=1/2-3g/4+\cdots$, direct substitution yields

$$
S_0=\frac{1-p'_0}{2p_0},\qquad
S_1=\frac{-3/2+S'_0+S_0^2}{2p_0}.
\tag{I10}
$$
The primitives, fixed by matching at the inner endpoint, are

$$
\Psi_{\rm well}\sim
\sqrt{\frac{2}{s(1+s)}}
\exp\left[-\frac{1-s^3}{6g}\right]
\left\{1+g[V(s)-17/12]+O(g^2)\right\},
\tag{I11}
$$
$$
V(s)=\frac5{12s^3}+\frac1{2s^2}+\frac1{4s}+\frac1{2(s+1)},
\qquad V(1)=\frac{17}{12}.
\tag{I12}
$$
In the overlap $q=\sqrt g\,x$, (I11) expands to $e^{-x^2/2}[1+gP_1(x)+\cdots]$. It is not legitimate to continue this fixed-order expansion all the way to $s=0$: $gV$ diverges there.

To fix the outer normalization instead, retain the displaced turning point. Let $\epsilon=gE$,

$$
p(q,\epsilon)=\sqrt{q^2-2q^4-2\epsilon},\quad
b(\epsilon)^2=\frac{1+\sqrt{1-16\epsilon}}4,\quad
K(q,\epsilon)=\int_q^{b(\epsilon)}p(t,\epsilon)\,dt.
$$
Differentiating a contour around the moving simple turning point, and then taking its real boundary value, gives the finite-part expansion

$$
K=\frac{s^3}{6}-\epsilon\operatorname{atanh}s
-\frac{\epsilon^2}{2}\left[-\frac2s+\frac{s}{1-s^2}
+3\operatorname{atanh}s\right]+O(\epsilon^3).
\tag{I13}
$$
For example, $\int_q^{1/\sqrt2}p_0^{-1}=\operatorname{atanh}s$. The second derivative integral has a nonintegrable endpoint on the real axis; its finite part is the bracket in (I13). This is the Taylor expansion of the moving-endpoint integral, not a freely chosen subtraction constant. Independent endpoint-smoothed quadrature at $q=0.3$ gives remainders divided by $\epsilon^3$ of $-33.853,-33.640,-33.534$ at $\epsilon=0.001,0.0005,0.00025$.

The canonical left-growing WKB wave, with its exponent referenced to that turning point, has logarithm

$$
\log\Psi_T=-\tfrac12\log p+K/g
-g\mathop{\rm FP}\int_q^{b(\epsilon)}T_1(t,\epsilon)\,dt+\cdots,
\quad T_1=-\frac{p''}{4p^2}+\frac{3p'^2}{8p^3}.
\tag{I14}
$$
At $\epsilon=0$, a primitive for $T_1dq$ is

$$
H(s)=\frac5{12s^3}-\frac38\left[\frac{s}{1-s^2}
+\operatorname{atanh}s\right],
$$
whose finite endpoint part is zero. Combining (I13), the amplitude $p^{-1/2}$, and this quantum term yields

$$
\log\Psi_T=\frac{s^3}{6g}-\frac12\log(qs)
-\frac12\operatorname{atanh}s+gV(s)+O(g^2).
\tag{I15}
$$
The same function $V$, including its finite last term, occurs in (I11) and (I15). Subtracting the two expressions at any fixed intermediate $q$ cancels all matching-location dependence. Their ratio is

$$
\Psi_{\rm well}=C_T\Psi_T,\qquad
C_T=2^{1/4}e^{-1/(6g)}\left[1-\frac{17}{12}g+O(g^2)\right].
\tag{I16}
$$
This also explains why dropping the singular pieces of $V$ and guessing its remaining constant is unsafe.

### Outgoing sign and the two escape channels

Near the outer simple turning point, the Liouville reduction gives the Airy equation. Choose its real argument $z>0$ on the forbidden side. The two saddle contributions of the Airy contour integral yield

$$
\operatorname{Ai}(z)\sim\frac{e^{-\zeta}}{2\sqrt\pi z^{1/4}},\quad
\operatorname{Bi}(z)\sim\frac{e^{+\zeta}}{\sqrt\pi z^{1/4}},\quad
\zeta=2z^{3/2}/3.
$$
On the allowed side, $\operatorname{Bi}(-z)+i\operatorname{Ai}(-z)$ is proportional to $e^{+i(\zeta+\pi/4)}$. Consequently a unit dominant forbidden coefficient becomes a unit outgoing wave, and its subdominant forbidden coefficient is $i/2$. The constants are the standard saddle normalizations; their sign follows from $e^{-iEt}$ and positive rightward current, not from comparison with a known resonance. Airy conventions were checked against [DLMF 9.7](https://dlmf.nist.gov/9.7).

Using canonical WKB waves in (I14) assumes that this Airy connection continues order by order with the same multiplier. This is the standard formal simple-turning-point connection, using turning-point finite parts for the transport integrals. [DLMF 2.8(iii)](https://dlmf.nist.gov/2.8#iii) supplies the established Airy uniform-expansion framework. We have not supplied a full proof of the applicable exponentially accurate remainder or a coefficient-recurrence derivation of that multiplier. This is the precise global asymptotic tool used here.

For the outgoing wave beyond the barrier, the current in the original coordinate is

$$
j_x=\sqrt g\,\operatorname{Im}(\overline\Psi\,\partial_q\Psi)
=\frac{|C_T|^2}{\sqrt g}[1+O(g^2)].
$$
The first correction to the origin-normalized well probability is independent and local,

$$
\mathcal N=\int e^{-x^2}[1+2gP_1+\cdots]dx
=\sqrt\pi\left[1+\frac98g+O(g^2)\right].
$$
Here the integral denotes its formal localized well expansion. The negative-quartic outgoing tail is proportional to $x^{-1}$, so the usual claim that a Gamow state necessarily has a divergent real-axis norm would be incorrect for this potential. Tail contributions are exponentially small and do not change the displayed algebraic correction to the well probability. The probability-balance identity on a finite region enclosing the well gives the resonance width to this exponential order. Even parity gives equal outward flux on the left and right, so

$$
\boxed{\Gamma_0^{(1)}(g)
=2\sqrt{\frac2{\pi g}}e^{-1/(3g)}
\left[1-\frac{95}{24}g+O(g^2)\right]},
\quad
\operatorname{Im}E_0^{(1)}=-\Gamma_0^{(1)}/2.
\tag{I17}
$$
The coefficient is $-17/6-9/8=-95/24$. The exponent $1/3$ is twice the derived barrier half-action $\int_0^{1/\sqrt2}p_0dq=1/6$. The coupling power comes from converting current between $q$ and $x$. The $2$ in $\Gamma$ counts two escape channels once. Replacing $\operatorname{Bi}+i\operatorname{Ai}$ by its conjugate reverses the current and produces $\operatorname{Im}E>0$.

This calculation uses $\psi$ itself. A Gaussian change $u_\beta=e^{\beta x^2/2}\psi$ changes the Taylor coefficients but cancels identically from its logarithmic derivative, current, and (I5). Rescaling the well solution multiplies its flux and probability by the same modulus squared. Rescaling the turning basis changes $C_T$ inversely and its unit flux directly. Equation (I16) is independent of the intermediate $q$ through the displayed order, because the full functions $V(s)$ cancel. These are the relevant normalization, gauge, and matching-location checks for the spatial construction; they do not establish a gauge-uniform recurrence approximation.

At leading order this flux quantization also follows by matching the small forbidden component to (I4). Near the harmonic overlap, its growing Gaussian coefficient is $i\sqrt{2/g}\,e^{-1/(3g)}/(2x)$; equating it to $-\sqrt\pi\delta E/(2x)$ gives $\delta E=-i\sqrt{2/(\pi g)}e^{-1/(3g)}$. This is an actual formal quantization relation, rather than an index ansatz with a free amplitude.

## Status, accounting, and reproducibility

| Construction | Inputs | Derived | Fitted | Not established |
|---|---|---|---|---|
| Inner hierarchy | Hamiltonian, origin normalization | Exact recursion, $P_m,e_m,R_m$, local normalization freedoms | Nothing | Action, outgoing amplitude |
| Continuous index | Same, parabolic-cylinder basis | Liouville equation, coordinate/energy recursion, retained growing solution | Nothing | Global continuation from the local coordinate alone |
| Spatial connection | Same plus canonical Airy simple-turning-point connection and finite-part WKB normalization | Action, power, leading normalization, outgoing sign, first correction | Nothing | Coefficient-mode connection, rigorous relative width bound |

The inner and first-order coordinate identities are exact algebra. Equations (I10)-(I17) are formal asymptotic calculations. Their expected remainder is relative $O(g^2)$ within the first exponential sector; further exponential sectors are separate. No uniform estimate of the form $|\Gamma-\Gamma^{(1)}_{\rm trunc}|\le Cg^2\Gamma^{(1)}_{\rm leading}$ has been proved here. Algebraic accuracy of the real energy would not establish such an estimate.

This spatial construction makes no novelty claim. It shows concretely how an extended BW inner hierarchy can receive connection data. It also makes the relaxation of the original ambition explicit: the normalized turning-point connection is established spatial asymptotics, not information extracted from the BW coefficient recurrence. A derivation of the corresponding normalized recurrence connection, with sufficiently small relative error, remains a separate lemma.

Run the dependency-free exact and quadrature checks with

```bash
julia --project=research/resonances research/resonances/widths/inner_checks.jl
```

The run used Julia 1.13.3 on Apple aarch64. It passed 142 inner hierarchy checks, 12 coordinate checks, 9 exact rational transport checks, and 6 action quadrature checks in about 1.5 seconds after compilation. The direct residual tests cover $m=0,1,2,3$ through spatial degree 30. The quadrature checks the moving-endpoint action independently of the Riccati algebra; it does not verify the Stokes multiplier.
