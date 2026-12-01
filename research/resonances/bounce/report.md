# Decay widths from the resummed Bender-Wu wavefunction

Third report on the `research/resonances` branch. It proposes one exact-arithmetic method for the decay width of a metastable level, valid for unstable potentials and for false vacua alike, and explains how it ties into resurgence. Nothing in `src/` was touched. All code is in this directory. Every number below comes from the scripts listed in section 11, except the timings, which are single interactive runs.

Statements are marked **[exact]** when the scripts verify them as identities in rational arithmetic, **[formal]** for all-orders derivations that are not theorems, and **[numerical]** for agreement with independent computations.

## 1. Result

For $H=-\tfrac12\partial_x^2+V(gx)/g^2$, the convention of the package, the width of level $\nu$ is

$$
\Gamma_\nu(g)=\sum_{\text{exits } e}K_{\nu,e}\;g^{-(2\nu+1)}\,e^{-S_e/g^2}\Big(1+\sum_{m\ge1}f_{m,e}(\nu)\,g^{2m}\Big)\,\big(1+O(e^{-S/g^2})\big).
\tag{1}
$$

The method computes $S_e$, $K_{\nu,e}$ and the coefficients $f_m$ from the polynomial alone.

- For every cubic and quartic potential the $f_m$ are rational numbers, computed in `Rational{BigInt}`. $S$ and $K$ are elementary closed forms in the coefficients. That covers the cubic, the inverted quartic, the asymmetric quartic and the false vacuum of the tilted double well.
- For higher degree the $f_m$ are polynomials with rational coefficients in a fixed, finite set of period integrals of the classical bounce. Beyond one loop there are at most $\deg V-3$ of them per exit. The coefficients are exact. The periods themselves need quadrature or a closed form. Even sextics still give rational $f_m$.
- Sixteen orders for the tilted double well take about one second.

Three examples, ground state, exact:

| potential $V(q)$ | $S$ | $K_0$ | $1+f_1g^2+f_2g^4+f_3g^6+\dots$ |
|---|---|---|---|
| $\tfrac12q^2-q^3$ | $\tfrac{2}{15}$ | $\tfrac{2}{\sqrt\pi}$ | $1-\tfrac{169}{16}g^2-\tfrac{44507}{512}g^4-\tfrac{86071851}{40960}g^6-\dots$ |
| $\tfrac12q^2-q^4$ (two exits) | $\tfrac13$ | $\sqrt{2/\pi}$ each | $1-\tfrac{95}{24}g^2-\tfrac{13259}{1152}g^4-\tfrac{8956043}{82944}g^6-\dots$ |
| $\tfrac12q^2(1-q)(1-\tfrac q3)$, false vacuum | $2-\tfrac{2}{\sqrt3}\log(2+\sqrt3)$ | $\tfrac{6}{\sqrt\pi}$ | $1-\tfrac{613}{144}g^2-\tfrac{257747}{41472}g^4-\tfrac{516790781}{9953280}g^6-\dots$ |

The first two rows reproduce the literature. The third potential is my own example, but the method also reproduces the one false-vacuum series I found in print, three orders for a tilted double well by Çavuşoğlu, Kozçaz and Tezgin (section 9).

The method never asks what lies behind the barrier. Your suspicion was right, and it is a feature. Perturbation theory around a false vacuum and around the minimum of a cubic are the same kind of object, and the width in (1) depends only on the potential between the minimum and the barrier exit. Section 4 says what that width means when the potential is bounded below, and backs it with three numerical tests.

## 2. Where I disagree with the two earlier reports

The [first report](../report.md) built a fixed-coupling solver in `Complex{BigFloat}`. It works, but it is a numerical eigenvalue search at one value of $g$. It gives no formula, no exact numbers and nothing about large orders. Its selection rule depends on a Gaussian phase that fails for some potentials without parity. It stays useful as a numerical reference, and I reuse its Borel-Padé code in section 5.3.

The [second report](../widths/report.md) looked for a connection formula in the space of Taylor coefficients and did not find one. I think that was the wrong place to look. The barrier exit is a simple turning point in $q=gx$. In coefficient space the same information sits in a saddle merger that moves with the gauge, as that report itself noticed. Its working prototype used the Dunne-Ünsal relation with the action $1/3$ and the normalization supplied by hand, so it is tied to the symmetric quartic.

That report did contain the right idea, in its equations (16) to (19). It matched the BW tail to a WKB solution by hand, continued it past the turning point and divided flux by norm. It got $-95/24$ and then filed the result as "conditional". The method here is that calculation, done to all orders by a recursion, for any polynomial, with the finite parts handled exactly. The Dunne-Ünsal output becomes a check instead of an input, and all eight orders agree.

## 3. The method

### 3.1 Bender-Wu in the scaling variable

Write $V(q)=\tfrac12q^2U(q)$ with $U(0)=\omega^2$, and put $q=gx$, $\hbar=g^2$. The Schrödinger equation is $-\tfrac12\hbar^2\psi''+V\psi=\hbar E\psi$. With $\psi=\exp\!\big(-\hbar^{-1}\!\int\!\sigma\,dq\big)$ it becomes the Riccati equation

$$
\sigma^2-\hbar\,\sigma'=q^2U(q)-2\hbar E(\hbar),\qquad \sigma=\sum_{n\ge0}\hbar^n\sigma_n,\quad E=\sum_{m\ge0}\hbar^mE_m .
\tag{2}
$$

The energy counts as order $\hbar$, as in BW perturbation theory. With $R=\sqrt{U}$ the recursion is

$$
\sigma_0=qR,\qquad 2\sigma_0\,\sigma_n=\sigma_{n-1}'-\sum_{i=1}^{n-1}\sigma_i\sigma_{n-i}-2E_{n-1}.
\tag{3}
$$

Every $\sigma_n$ has the form $(A_n+R\,B_n)/U^{b_n}$ with Laurent polynomials $A_n,B_n\in\mathbb Q[q,q^{-1}]$. The three operations in (3) preserve this form because $R'=RU'/(2U)$ and $1/(qR)=R/(qU)$. So (3) runs in exact rational arithmetic with nothing but polynomial multiplication. This is the entire recursion. Along the bounce it replaces the two-index table $A_{k,l}$ by one index and a pair of polynomials.

### 3.2 The ordinary boundary condition is a residue condition

The BW wavefunction of level $\nu$ is $e^{-\omega x^2/2}$ times a polynomial with $\nu$ zeros at $x=O(1)$. In the variable $q$ these zeros sit at $q=O(g)$ and collapse onto $q=0$ order by order. Each zero contributes $-\hbar$ to $\oint\sigma\,dq/2\pi i$, so

$$
\operatorname*{Res}_{q=0}\sigma_n=-\nu\,\delta_{n1}.
\tag{4}
$$

The term $-E_{n-1}/(qR)$ in $\sigma_n$ has residue $-E_{n-1}/\omega$, so (4) fixes $E_{n-1}$ at every step. This is Dunham's quantization condition evaluated at the bottom of the well. It gives $E_0=\omega(\nu+\tfrac12)$ and then $E_m=\varepsilon_{2m}$.

**[exact]** For all seven benchmark potentials and $\nu=0,\dots,3$ the residue condition reproduces `ε_l(pot, ν, 2m)` through $m=6$.

So polynomial termination, normalizability and the residue condition (4) are the same statement. Nothing about infinity enters.

### 3.3 The $\sigma_n$ are the diagonals of the BW table

Expand $\log\!\big(e^{\omega x^2/2}\psi_{\rm BW}\big)=\sum_{l\ge1,k}c_{l,k}\,g^lx^k$ for $\nu=0$. A term $\hbar^{n-1}q^k$ equals $g^{2n-2+k}x^k$, hence for $l\ge1$

$$
c_{k+2n-2,\,k}=-[q^k]\,\Phi_n,\qquad \Phi_n(q)=\int_0^q\sigma_n\,dq' .
\tag{5}
$$

$\Phi_n$ is the generating function of the $n$-th diagonal of the logarithm of the BW wavefunction. The leading diagonal sums to $\int_0^q\!\sqrt{2V}$.

**[exact]** Checked against `eigenstate_coeffs` for every entry with $l\le10$, all seven potentials.

This is the link between the two boundary conditions. Each BW order is a polynomial times a Gaussian and decays everywhere, so no finite order can see a barrier. The diagonals are power series in $q$ with a finite radius of convergence, set by the nearest zero of $U$. Their derivatives $\sigma_n$ are algebraic functions with square-root branch points at the zeros of $U$. The first real zero $q_e$ is the point where the bounce turns around, and the Gamow-Siegert condition lives at that branch point.

### 3.4 The Gamow-Siegert condition is the continuation around the exit point

Split $\sigma=\sigma_{\rm odd}+\sigma_{\rm even}$ by parity in $R$. The odd part of (2) gives $\sigma_{\rm even}=\tfrac{\hbar}{2}\,\partial_q\log\sigma_{\rm odd}$, so

$$
\psi_{\rm BW}=\mathcal C\,\sigma_{\rm odd}^{-1/2}\exp\!\Big(-\frac1\hbar I(q)\Big),\qquad I'=\sigma_{\rm odd}.
\tag{6}
$$

Under the barrier this is the solution that decays away from the well. Seen from the exit point it is the dominant solution. The outgoing state is the dominant solution plus $\tfrac i2$ times the subdominant one, the Airy combination $\mathrm{Bi}+i\,\mathrm{Ai}$. Its amplitude beyond the barrier is the analytic continuation of (6) through the upper half $q$-plane, where $R\to-i|R|$. Passing below gives the incoming state and the conjugate energy. That choice is the only place where the outgoing condition enters.

Beyond $q_e$ the function $\sigma_{\rm odd}$ is purely imaginary, so the current $j=\operatorname{Im}(\bar\psi\,\partial_x\psi)$ is

$$
j=\frac1g\,|\mathcal C|^2\exp\!\Big(-\frac2\hbar\operatorname{Re}I\Big),\qquad \operatorname{Re}I=\operatorname*{f.p.}_{q\to q_e}I(q)=:\sum_n\hbar^nI_n .
\tag{7}
$$

The continuation turns every half-integer power of $(q_e-q)$ in $I$ into an imaginary number. What survives in the real part is the Hadamard finite part. The current does not depend on $q$, as it must.

The width is flux over norm,

$$
\Gamma_\nu=\frac{\sum_e j_e}{\int\psi_{\rm BW}^2\,dx},
\tag{8}
$$

up to relative corrections of order $e^{-S/\hbar}$. The norm is a Gaussian moment sum over the package's `eigenstate_coeffs` table and is an exact rational series times $\sqrt{\pi/\omega}$.

### 3.5 Normalization

Fix $I$ by requiring that its Laurent expansion at $q=0$ has no constant term at any order in $\hbar$. Its only logarithm is $-\hbar\,(\nu+\tfrac12)\log q$. Comparing (6) with the BW normalization, where the coefficient of $x^\nu$ in the polynomial is exactly one, gives

$$
|\mathcal C|^2=\omega\,g^{-2\nu}\,e^{2\kappa(g)+\lambda(\hbar)},
\qquad
\lambda=\operatorname*{CT}_{q=0}\log\frac{\sigma_{\rm odd}}{qR},\qquad
\kappa=\operatorname*{CT}_{x=\infty}\log\sum_l g^l\frac{P_l(x)}{x^\nu}.
\tag{9}
$$

CT means the constant term of the Laurent expansion, order by order. $P_l$ are the BW polynomials. Both are finite computations with rational output, and $\kappa=0$ for the ground state. They exist because (6) is normalized at the collapsed zeros while BW is normalized at one monomial.

### 3.6 Finite parts by Hermite reduction

What remains is $I_n=\operatorname{f.p.}\!\int_0^{q_e}B_n\,U^{1/2-b_n}\,dq$, with poles at $q=0$ and half-integer singularities at $q_e$. Since $U$ has simple zeros there are polynomials with $\alpha U+\beta U'=1$, and

$$
N\,U^{e}=\Big[N\alpha-\frac{(N\beta)'}{e+1}\Big]U^{e+1}+\frac{d}{dq}\,\frac{N\beta\,U^{e+1}}{e+1}
\tag{10}
$$

lowers the pole order at the turning points one step at a time. The exact forms $d\big(q^kU^{1/2}\big)$ then remove high powers and poles of $q$. What is left is

$$
I_n=r_n+c_{n,-1}M_{-1}+\sum_{j=0}^{\deg U-2}c_{n,j}M_j,\qquad M_j=\operatorname*{f.p.}\int_0^{q_e}\frac{q^j\,dq}{R(q)},
\tag{11}
$$

with rational $r_n$ and $c_{n,j}$. An exact piece $dG$ contributes only $-\operatorname{CT}_{q=0}G$, because its finite part at $q_e$ vanishes. No root of $U$ is ever needed in the rational part.

Three facts make the result simple. All are asserted in the code.

1. $c_{n,-1}=0$ for $n\ne1$, and $c_{1,-1}=-E_0$. The residue condition (4) forces this.
2. For $\deg U\le2$, so for every cubic and quartic potential, $c_{n,j}=0$ for all $n\ge2$. The curve $R^2=U(q)$ has genus zero, and $\sigma_{n,\rm odd}=O(q^{-2})$ at large $q$ for $n\ge1$, so $\sigma_{n,\rm odd}\,dq$ has no residue at infinity and is exact. Then $I_n=-\operatorname{CT}_{q=0}G_n$ is rational, and it is the same number for both exits.
3. For an even sextic $U$ is quadratic in $q^2$, and the same argument applies in the variable $q^2$. That is why the inverted sextic and the triple well stay rational.

Only the first two orders carry transcendental numbers, the action $S=2I_0$ and the one-loop factor through $M_{-1}$. For cubic and quartic potentials, with $U=\omega^2+u_1q+u_2q^2$,

$$
e^{\omega M_{-1}}=\frac{4\omega^2q_e}{2\omega^2+u_1q_e},
\qquad
M_0=\frac{1}{2\sqrt{u_2}}\log\frac{|u_1|+2\omega\sqrt{u_2}}{|u_1|-2\omega\sqrt{u_2}}\quad(u_2>0),
\tag{12}
$$

and $S=2r_0+2c_{0,0}M_0$ with rational $r_0,c_{0,0}$. For the cubic there is no $M_0$, and $S=2/15$ comes out as a rational number. For $u_2<0$ the logarithm in $M_0$ becomes an arcsine.

### 3.7 The formula

Collecting (7) to (11),

$$
\Gamma_\nu=\sum_eK_{\nu,e}\,g^{-2\nu-1}e^{-S_e/g^2}F_e(g^2),\qquad
K_{\nu,e}=\frac{\omega^{3/2}(2\omega)^\nu}{\sqrt\pi\,\nu!}\,e^{(2\nu+1)\omega M_{-1,e}},
\tag{13}
$$

$$
F_e(\hbar)=\frac{e^{2\kappa+\lambda}}{n(\hbar)}\exp\!\Big(-2\sum_{n\ge2}\hbar^{\,n-1}I_{n,e}\Big),\qquad n(\hbar)=\frac{\int\psi_{\rm BW}^2dx}{\int\psi_{\rm BW}^2dx\,\big|_{g=0}}.
\tag{14}
$$

The inputs are the Hamiltonian, the BW normalization and the exact connection formula at a simple turning point. The action, the power of $g$, the prefactor, the sign of $\operatorname{Im}E$ and every $f_m$ are outputs. Nothing is fitted and no instanton calculation is supplied.

A left exit is treated by reflecting the potential. For the symmetric quartic the two exits give the familiar factor of two.

### 3.8 Cost

| potential | $M=4$ | $M=8$ | $M=12$ | $M=16$ |
|---|---|---|---|---|
| cubic | 0.10 s | 0.14 s | 0.28 s | 0.64 s |
| tilted double well | 0.12 s | 0.20 s | 0.48 s | 1.1 s |
| quintic, with periods | 0.21 s | 0.27 s | 0.79 s | 2.1 s |

Single runs after compilation, Apple M1 Pro, one thread. The BW table needed for the norm is a small part of this. The denominators of $f_{16}$ have 93 bits for the cubic and 164 bits for the tilted double well.

## 4. Unstable potentials and false vacua

### 4.1 The recursion cannot tell them apart

Equations (2) to (14) use $U$ on the segment from $0$ to $q_e$ and nowhere else. The cubic $\tfrac12q^2-q^3$ and the tilted double well $\tfrac12q^2(1-q)(1-\tfrac q3)$ go through the same code path. The second potential rises again behind the barrier, has a deeper minimum at $q\approx2.37$, and has a purely real spectrum. The recursion does not notice. The same is true of the BW energy coefficients, whose large-order growth is fixed by the same $S$, $K$ and $f_m$ in both cases (section 5).

So the question "false vacuum or escape to infinity" is not answered by the series, and it does not have to be. It only decides what (1) is the width of.

### 4.2 The Gamow-Siegert state of a false vacuum

For a polynomial of degree $d$ the plane splits into $d+2$ Stokes sectors of opening $2\pi/(d+2)$. A spectral problem is a choice of one sector on each side in which $\psi$ must decay. The rule that gives the outgoing state is the same in all cases. On the right, take the sector reached by passing every real turning point beyond the well through the upper half-plane. That is the exit point for an escape, and the exit point and the far wall of the true well for a false vacuum.

| behaviour on that side | real axis is | outgoing sector is centred at |
|---|---|---|
| $V\to-\infty$, escape | a sector boundary | $\arg x=\pi/(d+2)$ |
| $V\to+\infty$ behind a deeper well, false vacuum | a sector centre | $\arg x=2\pi/(d+2)$, the neighbour of the real one |

On the left the sector is the image under $x\to-x$, which lies in the lower half-plane. For a false vacuum the outgoing wave in the true well hits the far wall and continues as the growing exponential, which is the decaying solution of the neighbouring sector. Requiring decay there means no reflected wave. This is the Gamow-Siegert condition for a false vacuum, and its eigenvalue is complex although the Hamiltonian on the real line is self-adjoint.

**[numerical]** `SectorShooting.jl` solves these sector problems by integrating the Schrödinger equation along rays in `Complex{BigFloat}`. It shares no code with the recursion and its eigenvalue search starts from the real BW partial sum. Section 7 compares its widths with (13) for seven potentials.

### 4.3 What the real spectrum does with the width

For the tilted double well on the real line the wave behind the barrier is a standing wave fixed by the far wall. Let $\varphi(E)$ be the WKB phase across the true well. The standard connection formula turns the outgoing admixture $\tfrac i2$ of section 3.4 into $\tfrac12\tan\varphi$, hence

$$
E_{\rm real}=\operatorname{Re}E_{\rm GS}-\frac{\Gamma}{2}\tan\varphi(E),\qquad E_{\rm GS}=E_R-\frac i2\Gamma .
\tag{15}
$$

The real level moves around $E_R$ on the scale $\Gamma$ and runs through an avoided crossing each time a true-well level passes, $\varphi=(n+\tfrac12)\pi$. Relation (15) is first order in $\Gamma$ and fails close to those crossings. The Gamow-Siegert state replaces $\tan\varphi$ by $i$, which is what any absorption, dephasing or continuum in the true vacuum does.

**[numerical]** `checks/real_spectrum.jl`, tilted double well, $\varphi$ from second-order WKB:

| $1/\hbar$ | $\Gamma$ | $(E_{\rm real}-\operatorname{Re}E_{\rm GS})/(\Gamma/2)$ | $-\tan\varphi$ |
|---|---|---|---|
| 20 | $7.84\times10^{-4}$ | $-0.14540$ | $-0.14555$ |
| 30 | $8.95\times10^{-6}$ | $0.63242$ | $0.63303$ |
| 40 | $8.97\times10^{-8}$ | $3.28686$ | $3.28846$ |
| 45 | $8.79\times10^{-9}$ | $-16.5258$ | $-16.5024$ |
| 50 | $8.53\times10^{-10}$ | $-2.26221$ | $-2.26186$ |

So the same $\Gamma$ appears in three places: as the imaginary part of the sector eigenvalue, as the oscillation amplitude of the real spectrum, and as the Stokes discontinuity of the perturbative series.

## 5. Connection to resurgence

### 5.1 Large orders from the width

If $E(\hbar)$ has the discontinuity $-i\Gamma(\hbar)$ across the positive axis, Cauchy's theorem gives $E_m=-\frac{1}{2\pi}\int_0^\infty\Gamma(\hbar)\,\hbar^{-m-1}d\hbar$. Inserting (13) term by term,

$$
\varepsilon_{2m}=E_m\simeq-\frac1{2\pi}\sum_eK_{\nu,e}\sum_{j\ge0}f_{j,e}\,\frac{\Gamma\!\big(m+\nu+\tfrac12-j\big)}{S_e^{\,m+\nu+\frac12-j}} .
\tag{16}
$$

In the Borel plane this says that the transform of the BW series has its nearest singularity at $t=S$, of type $(S-t)^{-\nu-1/2}$, and that the expansion around that singularity is the fluctuation series $f_j$. The $1/m$ corrections to the factorial growth are the fluctuations around the bounce. That is the first resurgence relation. The package supplies its left side and the recursion its right side.

For a false vacuum there is no decaying state on the real axis to supply a dispersion relation, so (16) is a statement about the formal series. It holds all the same.

**[numerical]** `checks/large_order.jl`, 130 BW coefficients per level. Magnitude of the relative deviation of $\varepsilon_{2m}$ from (16) truncated after $f_j$, at $m=120$:

| potential, level | $j=0$ | $j=2$ | $j=4$ | $j=8$ |
|---|---|---|---|---|
| cubic, $\nu=0$ | $1.2\times10^{-2}$ | $3.2\times10^{-6}$ | $6.2\times10^{-9}$ | $1.6\times10^{-13}$ |
| cubic, $\nu=1$ | $5.9\times10^{-2}$ | $1.6\times10^{-5}$ | $1.1\times10^{-7}$ | $1.3\times10^{-11}$ |
| inverted quartic, $\nu=0$ | $1.1\times10^{-2}$ | $2.5\times10^{-6}$ | $4.7\times10^{-9}$ | $1.1\times10^{-13}$ |
| asymmetric quartic, $\nu=0$ | $8.4\times10^{-3}$ | $2.4\times10^{-6}$ | $4.3\times10^{-9}$ | $9.8\times10^{-14}$ |
| tilted double well, $\nu=0$ | $1.7\times10^{-2}$ | $3.7\times10^{-6}$ | $8.2\times10^{-9}$ | $2.4\times10^{-13}$ |
| tilted double well, $\nu=1$ | $9.4\times10^{-2}$ | $3.5\times10^{-5}$ | $1.2\times10^{-7}$ | $2.2\times10^{-11}$ |
| quintic, $\nu=0$ | $1.7\times10^{-2}$ | $1.6\times10^{-6}$ | $1.2\times10^{-8}$ | $4.5\times10^{-13}$ |

### 5.2 The action from the coefficients alone

The reverse direction is what you described. With Richardson extrapolation of twelve steps at $m=100$ the coefficients of the false vacuum give

| quantity | from BW coefficients | exact, from (13) |
|---|---|---|
| $S$ | 0.47930800739805628 | 0.47930800739810730 |
| $K_0$ | 3.38513750128618 | 3.38513750128654 |
| $f_1$ | $-4.25694444445039$ | $-613/144=-4.25694444444444$ |

Both directions agree, but they are not equally good. Extraction from coefficients needs a hundred orders for thirteen digits of $S$, loses about a digit with every further $f_j$, and has to assume the form (16). The recursion gives exact numbers in a tenth of the time. The large-order route remains the right independent test, and it is the only one that uses nothing but the package.

### 5.3 Lateral Borel sums

The series is not Borel summable, because the singularity at $t=S$ lies on the integration path. The two lateral sums differ by $\mp i\Gamma$ to leading exponential order, and they are the two Gamow-Siegert eigenvalues. For the cubic this is a theorem of [Caliceti, Graffi and Maioli (1980)](../report.md#references), and the first report verified it numerically for the inverted quartic. For the false vacuum I tested it.

**[numerical]** `checks/borel_false_vacuum.jl` sums 200 BW coefficients of the false vacuum of the tilted double well with the conformal Borel-Padé code of the first report, above the cut, and compares with the sector eigenvalue of section 4.2.

| $1/\hbar$ | lateral Borel sum | $\lvert\Delta\operatorname{Re}E\rvert$ | relative difference of $\operatorname{Im}E$ |
|---|---|---|---|
| 20 | $0.470146167172603514511777-3.919810303948067401517\times10^{-4}\,i$ | $3\times10^{-37}$ | $3\times10^{-34}$ |
| 30 | $0.481823270053205180176157-4.473651095764814852519\times10^{-6}\,i$ | $2\times10^{-46}$ | $2\times10^{-41}$ |
| 40 | $0.486827434141138507873516-4.485714193581210241297\times10^{-8}\,i$ | $2\times10^{-55}$ | $5\times10^{-48}$ |

The differences are below the spread of the Padé variants. The perturbative series around a false vacuum, summed laterally, is the Gamow-Siegert state. It is not the real eigenvalue of the bounded Hamiltonian, which differs from it by the $\tan\varphi$ term of (15). This agrees with the exact-WKB picture of [Misumi and Pazarbaşı (2025)](https://arxiv.org/abs/2511.20778), where the imaginary part of the lateral quantization condition is the Borel ambiguity.

### 5.4 Complex exits

Nothing in section 3 requires $q_e$ to be real. A complex zero of $U$ gives $S_e=2\int_0^{q_e}qR\,dq$ and $K_e$ by the same formulas, and for cubic and quartic potentials the same $f_m$. I expect each such zero that the bounce can reach to give a Borel singularity at $S_e$, with the smallest $|S_e|$ dominating (16). I tested this in two cases only. **[formal]** For the stable quartic $\tfrac12q^2+q^4$ the exits are $q_e=\pm i/\sqrt2$ with $S=-\tfrac13$, and (16) becomes the alternating growth $(-1)^{m+1}\sqrt6\,\pi^{-3/2}\,3^m\,\Gamma(m+\tfrac12)$ of Bender and Wu, provided $S^{1/2}$ is continued along with each exit. This is the inverted quartic with $\hbar\to-\hbar$. The even sextic has two real and two imaginary exits of equal $|S|$. Its Hamiltonian depends on $g^4=\hbar^2$ only, so odd orders vanish, and in the exit picture the imaginary pair contributes $(-1)^m$ times the real pair. **[numerical]** With that factor of two, (16) matches the sextic coefficients to $3\times10^{-15}$ at $m=140$ (`results/large_order.txt`). The prototype evaluates real exits only. Complex ones need the same rational data and complex periods.

### 5.5 Relation to the Dunne-Ünsal reconstruction

The earlier prototype wrote $F=\partial_BE\cdot\exp(-\sum_ma_mg^{2m})$ with $a_m$ from derivatives of the BW energy polynomials. Formula (14) splits the same $F$ differently. For the quartic ground state $2I_2=\tfrac{11}{6}$ while $a_1=\tfrac{59}{24}$, and the norm and the constants $\kappa,\lambda$ make up the difference. The products agree exactly through eight orders for $\nu=0,\dots,3$. The Dunne-Ünsal form needs the energy as a polynomial in $\nu$ and a potential of genus one with a known relation. Formula (14) needs neither.

## 6. Exact results

Ground state, from `results/exact.txt`. $\hbar=g^2$.

| potential | exits | $S$ | $K_0$ | $f_1,\ f_2,\ f_3$ |
|---|---|---|---|---|
| $\tfrac12q^2-q^3$ | $q=\tfrac12$ | $\tfrac2{15}$ | $2/\sqrt\pi$ | $-\tfrac{169}{16},\ -\tfrac{44507}{512},\ -\tfrac{86071851}{40960}$ |
| $\tfrac12q^2-q^4$ | $q=\pm\tfrac1{\sqrt2}$ | $\tfrac13$ | $\sqrt{2/\pi}$ | $-\tfrac{95}{24},\ -\tfrac{13259}{1152},\ -\tfrac{8956043}{82944}$ |
| $\tfrac12q^2(1-q)(1+2q)$ | $q=1$ and $q=-\tfrac12$ | $\tfrac{19}{48}\pm\tfrac{9}{32\sqrt2}\big(\tfrac\pi2\pm\arcsin\tfrac13\big)$, so $0.7758082$ and $0.1510278$ | $\tfrac{4}{3\sqrt\pi}$ both | $-\tfrac{11339}{1728},\ -\tfrac{311331923}{5971968},\ -\tfrac{168440128694923}{154793410560}$, both exits |
| $\tfrac12q^2(1-q)(1-\tfrac q3)$ | $q=1$ | $2-\tfrac2{\sqrt3}\log(2+\sqrt3)$ | $6/\sqrt\pi$ | $-\tfrac{613}{144},\ -\tfrac{257747}{41472},\ -\tfrac{516790781}{9953280}$ |
| $\tfrac12q^2-q^6$ | $q=\pm2^{-1/4}$ | $\tfrac{\pi}{4\sqrt2}$ | $2^{1/4}/\sqrt\pi$ | $0,\ -\tfrac{165}{16},\ 0$, then $f_4=-\tfrac{174241}{512}$ |
| $\tfrac12q^2(1-q^2)(1-\tfrac{q^2}4)$ | $q=\pm1$ | $\tfrac54-\tfrac9{16}\log 3$ | $4/\sqrt{3\pi}$ | $-\tfrac{4195}{1728},\ -\tfrac{20232035}{5971968},\ -\tfrac{520069430935}{30958682112}$ |
| $\tfrac12q^2-\tfrac5{12}q^3-\tfrac1{12}q^4+\tfrac1{12}q^5$ | $q=1.3027756$ | $0.8128538$ | $4.5751565$ | $-2.5144945,\ -3.0657287,\ -4.5342596$ |

The quintic is the generic case with periods. Its right exit has

$$
I_2=\frac{30217}{44928}+\frac{761}{11232}M_0-\frac{3025}{44928}M_1,\qquad M_j=\int_0^{q_e}\frac{q^j\,dq}{\sqrt{U(q)}},
$$

with $M_0=3.0645121$ and $M_1=2.7790151$. Its left exit, an escape to $-\infty$ with $S=5.16$, has the same rational parts and flips the sign of the $M_0$ coefficient.

Level dependence comes out as polynomials in $\nu$, as it should:

$$
f_1^{\rm cubic}(\nu)=-\frac{282\nu^2+402\nu+169}{16},\qquad
f_1^{\rm quartic}(\nu)=-\frac{102\nu^2+174\nu+95}{24},\qquad
f_1^{\rm tilted}(\nu)=-\frac{1218\nu^2+1626\nu+613}{144}.
\tag{17}
$$

The quartic polynomial is the published one. I read the other two off the values at $\nu=0,\dots,4$.

A by-product for quartics is that the two barriers of an asymmetric quartic have the same one-loop prefactor and the same $f_m$ to all orders. Their partial widths differ only through $e^{-S_e/g^2}$.

## 7. Comparison with Gamow-Siegert eigenvalues

`checks/sectors.jl` computes the complex eigenvalue of each sector problem at four couplings, chosen so that $S/\hbar\approx10,20,40,80$, at 640 bits. The table shows the smallest coupling. "Error" is $\Gamma_{\rm series}/\Gamma_{\rm shooting}-1$ with the series (1) cut after $f_M$. The last two columns test the order of the remainder: after six orders it must be $f_7\hbar^7$.

| potential, level | $1/\hbar$ | $\Gamma$ (shooting) | $M=0$ | $M=2$ | $M=4$ | $M=6$ | remainder$/\hbar^7$ | exact $f_7$ |
|---|---|---|---|---|---|---|---|---|
| cubic, $\nu=0$ | 600 | $4.90\times10^{-34}$ | $1.8\times10^{-2}$ | $1.1\times10^{-5}$ | $4.4\times10^{-8}$ | $3.5\times10^{-10}$ | $-9.73\times10^{9}$ | $-8.69\times10^{9}$ |
| cubic, $\nu=1$ | 600 | $2.18\times10^{-30}$ | $9.7\times10^{-2}$ | $5.6\times10^{-5}$ | $8.3\times10^{-7}$ | $1.6\times10^{-8}$ | $-4.14\times10^{11}$ | $-3.50\times10^{11}$ |
| cubic, $\nu=2$ | 600 | $4.55\times10^{-27}$ | $2.6\times10^{-1}$ | $1.8\times10^{-4}$ | $3.9\times10^{-6}$ | $1.7\times10^{-7}$ | $-3.7\times10^{12}$ | $-2.89\times10^{12}$ |
| inverted quartic, $\nu=0$ | 240 | $4.39\times10^{-34}$ | $1.7\times10^{-2}$ | $8.4\times10^{-6}$ | $3.3\times10^{-8}$ | $2.6\times10^{-10}$ | $-1.18\times10^{7}$ | $-1.05\times10^{7}$ |
| asymmetric quartic, $\nu=0$ | 530 | $2.95\times10^{-34}$ | $1.3\times10^{-2}$ | $7.8\times10^{-6}$ | $3.0\times10^{-8}$ | $2.3\times10^{-10}$ | $-2.63\times10^{9}$ | $-2.35\times10^{9}$ |
| tilted double well, $\nu=0$ | 167 | $7.36\times10^{-34}$ | $2.6\times10^{-2}$ | $1.2\times10^{-5}$ | $5.8\times10^{-8}$ | $5.0\times10^{-10}$ | $-1.78\times10^{6}$ | $-1.58\times10^{6}$ |
| tilted double well, $\nu=1$ | 167 | $7.82\times10^{-30}$ | $1.6\times10^{-1}$ | $1.3\times10^{-4}$ | $9.8\times10^{-7}$ | $2.4\times10^{-8}$ | $-7.38\times10^{7}$ | $-6.13\times10^{7}$ |
| tilted double well, $\nu=2$ | 167 | $3.70\times10^{-26}$ | $4.7\times10^{-1}$ | $3.7\times10^{-3}$ | $6.8\times10^{-6}$ | $2.2\times10^{-7}$ | $-5.28\times10^{8}$ | $-3.99\times10^{8}$ |
| inverted sextic, $\nu=0$ | 145 | $1.72\times10^{-34}$ | $4.9\times10^{-4}$ | $7.7\times10^{-7}$ | $3.8\times10^{-9}$ | $3.4\times10^{-11}$ | $-4.60\times10^{4}$ | $0$, and $f_8\hbar=-4.54\times10^{4}$ |
| triple well, $\nu=0$ | 127 | $3.98\times10^{-34}$ | $2.0\times10^{-2}$ | $8.9\times10^{-6}$ | $3.7\times10^{-8}$ | $3.0\times10^{-10}$ | $-1.55\times10^{5}$ | $-1.38\times10^{5}$ |
| quintic, $\nu=0$ | 99 | $4.99\times10^{-34}$ | $2.6\times10^{-2}$ | $5.4\times10^{-6}$ | $8.2\times10^{-8}$ | $2.3\times10^{-10}$ | $-2.04\times10^{4}$ | $-1.69\times10^{4}$ |

The remainder column approaches $f_7$ as $\hbar\to0$. For the tilted ground state the four couplings give $-5.74,\ -3.08,\ -2.04,\ -1.78\times10^{6}$ against $f_7=-1.58\times10^{6}$, with the gap closing at the rate the next term $f_8\hbar$ predicts. So the series is right order by order, not only in its first digits. The quintic row tests the period terms of (11), and the triple-well and quintic rows are false vacua of degree six and five.

The solver itself is checked in `checks/shooting_reference.jl`. It reproduces the first report's quartic resonances at $\hbar=g^2=0.1$ and $0.05$, which are $g=0.1$ and $0.05$ in that report's convention, in all 40 digits printed there, and its cubic resonance at $g=0.1$ in all 20.

## 8. What is established and what is not

| claim | status |
|---|---|
| Residue condition (4) gives the BW energies | exact check, 7 potentials, 4 levels, 7 orders |
| $\sigma_n$ are the diagonals of the BW wavefunction (5) | exact check through $l=10$ |
| $f_m$ equal the published values | exact: cubic 7 orders, quartic 6 orders, one tilted double well 3 orders. Quartic 8 orders and 4 levels against the Dunne-Ünsal reconstruction |
| Formula (13) gives the Gamow-Siegert width | formal derivation, numerical agreement for 7 potentials |
| Formula (16) for large orders | formal, numerical agreement to $10^{-13}$ for 5 potentials, $10^{-15}$ for the sextic |
| Period terms of (11) | agreement with published $\Gamma(\tfrac13)$ coefficients of the quintic monomial to 30 digits, and with shooting for the mixed quintic |
| Real spectrum relation (15) | leading-order WKB argument, numerical agreement at the $10^{-3}$ level |
| Lateral Borel sum equals the sector eigenvalue for a false vacuum | numerical |

A second agent audited this report independently. It re-derived $f_1=-\tfrac{169}{16}$ for the cubic by hand, with the same intermediate values $I_2=\tfrac{61}{24}$, $\lambda_1=-2$ and norm correction $\tfrac{167}{48}$, checked every number against the saved outputs, and compared equations (2) to (16) with the code. Its corrections are incorporated.

The derivation is formal in two places. It uses the all-orders WKB series with the energy expanded in $\hbar$, and it takes the connection at the exit point to be exact in the finite-part normalization. Exact WKB supports both, but I have not written a proof, and the scripts are evidence, not a theorem.

Limits of the method as it stands:

- The minimum must be nondegenerate and every zero of $U$ simple, complex ones included. A symmetric double well has a double zero. The recursion detects it and stops. Level splittings need a two-well connection and are a separate, similar calculation.
- $\omega$ must be rational for exact arithmetic, as in the package.
- (1) is the one-bounce sector. It is an asymptotic series in $g^2$ and its own large orders grow factorially, so at fixed $g$ there is an optimal truncation. For the quartic at $\hbar=1/20$ the best cut is after $f_6$ and leaves an error of $1.3\times10^{-3}$.
- The potential must be a polynomial.
- The prototype finds the exit by a sign scan and bisection. A production version should isolate roots with Sturm sequences.

## 9. Prior work

A subagent audited the literature from arXiv sources. I list what it read in full text unless noted, and I checked every quoted coefficient against the code (`checks/exact.jl`).

The closest prior work is [Jentschura, Surzhykov and Zinn-Justin (2010)](https://arxiv.org/abs/1001.3910). They expand the Riccati equation with the energy of order $\hbar$, integrate its symmetric part from the minimum to the turning point, regularize the origin by matched asymptotics with a cutoff, and insert the resulting instanton function into a conjectured generalized quantization condition. They treat $\tfrac12q^2+\sqrt g\,q^M$ for $M=3,\dots,8$ and give the cubic ground-state width to eleven orders. My cubic coefficients agree with their equations (4.5) and (4.7) for $\nu=0$ through seven orders and $\nu=1$ through four, and the quartic ones with (4.13) through six orders and (4.15) through three. The recursion and the contour are the same idea as sections 3.1 and 3.6. What differs here:

- Flux over norm, taken from the BW wavefunction itself, replaces the conjectured quantization condition. No instanton function or gamma-function condition is assumed.
- Arbitrary polynomials, with several exits and several monomials, instead of single monomials.
- The finite part is computed by Hermite reduction. That gives the rational structure (11), the list of periods, and the statement that cubic and quartic potentials need none beyond one loop.
- False vacua, with the sector definition and the three numerical tests of sections 4 and 5.

The second line of prior work derives the fluctuations from the perturbative energy alone, for curves of genus one. [Álvarez and Casares (2000)](https://doi.org/10.1088/0305-4470/33/29/302) found such a relation for the cubic (abstract only). [Dunne and Ünsal (2013)](https://arxiv.org/abs/1306.4405) formulated it for the double well and sine-Gordon, [Gahramanov and Tezgin (2016)](https://arxiv.org/abs/1608.08119) for the cubic and quartic at all levels, and [Codesido and Mariño (2017)](https://arxiv.org/abs/1612.07687) through the holomorphic anomaly. [Gahramanov and Tezgin (2015)](https://arxiv.org/abs/1512.08466) show that the relation fails for the quintic and sextic. [Çavuşoğlu, Kozçaz and Tezgin (2024)](https://arxiv.org/abs/2311.17850) extend it to $V=\tfrac12x^2-\gamma x^3+\tfrac12x^4$ with derivatives in the deformation parameter. This includes the tilted double well, and they print the false-vacuum action and three fluctuation coefficients at $\gamma=1.05$, checked against large orders from the BenderWu Mathematica package. `checks/exact.jl` reproduces their $S_R$, prefactor, $b_1$, $b_2$ and $b_3$ exactly. So exact false-vacuum fluctuations of a quartic are in print. They come from a relation that needs the energy as a function of $\nu$ and of the potential parameters and exists only for genus one.

On the meaning of the width in a bounded potential, [Andreassen, Farhi, Frost and Schwartz (2016)](https://arxiv.org/abs/1604.06090) define it through the flux out of the false-vacuum region and as twice the imaginary part of the Gamow-Siegert pole. [Misumi and Pazarbaşı (2025)](https://arxiv.org/abs/2511.20778) write the lateral exact-WKB quantization conditions of a tilted double well and identify the imaginary part with the Borel ambiguity at leading order. Sections 4.2, 4.3 and 5.3 agree with both and add tests to all computed orders.

The paper behind the package, [Sulejmanpasic and Ünsal (2016)](https://arxiv.org/abs/1608.08256), has nothing on widths or on resumming the wavefunction.

Two more comparisons with Jentschura, Surzhykov and Zinn-Justin test the cases beyond genus zero. The equation numbers and the transcription are the subagent's, from the arXiv TeX source.

- Quintic monomial $\tfrac12q^2-q^5$. Here the periods are real transcendentals, and the reduction gives $I_0=\tfrac37M_1$, $I_2=-\tfrac38M_0$, $I_3=\tfrac{275}{108}M_1$, $I_4=\tfrac{98051}{5760}$. The action $3\sqrt3\,\Gamma(\tfrac23)^3/(7\pi\,2^{1/3})$ and the first correction agree with their instanton function (4.20). The second and third corrections agree with their printed width (4.22) to 30 digits, including the term $\sqrt3\,\Gamma(\tfrac13)^9/(4096\pi^3)-\tfrac{111353}{1152}-\tfrac{275\pi}{216\sqrt3}$. The exponent and the first correction of (4.22) as transcribed differ from (4.20) by $\Gamma(\tfrac13)$ against $\Gamma(\tfrac23)$ and by $2^{1/3}$ against $2^{2/3}$. My numbers side with (4.20), so I read those as misprints.
- Inverted sextic. Their width (4.28) reads $1+\tfrac{165}{16}g-\tfrac{174241}{512}g^2+\tfrac{328657111}{24576}g^3$ with $g=-\hbar^2$. The first two terms agree with section 6. For the third I get $\tfrac{287688525}{8192}=\tfrac{863065575}{24576}$. The shooting solver and the large-order test both discriminate between the two values and both support mine (`results/sectors.txt`, `results/large_order.txt`). The subagent recomputed their number from their own printed data and finds that it is what their instanton function gives when its unknown $g^3$ term is set to zero. I conclude that the printed third coefficient is incomplete. Someone should confirm this against the journal version, which we could not access.

What I did not find in print: an algorithm that returns the width series of a general polynomial potential, false vacua included, from one recursion with exact finite parts; the reduction (11) with its period basis; the direct numerical confirmation that sector eigenvalue, lateral Borel sum and (13) coincide for a false vacuum; and the series for the degree-five and degree-six false vacua of section 6. The audit covered a finite list of papers. Delabaere, Dillinger and Pham (1997) and Álvarez (2004) could not be read in full, and both are close to this topic. I would treat novelty as plausible for the algorithm and unproven for any single formula.

## 10. Proposed package extension

I recommend adding the exact series, not a numerical resonance solver. It fits what the package already does. A polynomial goes in, exact rationals come out, and there are no dependencies.

```julia
ws = width_series(pot, ν, M)     # pot::Potential{<:Rational}
ws.exits[i].action               # S, as r + c·M₀ data and as a number
ws.exits[i].prefactor            # K
ws.exits[i].coeffs               # f_0 … f_M, Vector{Rational{BigInt}} for cubic and quartic
width(ws, g; order = M)          # evaluates (1)
large_order(ws, l)               # prediction (16) for ε_l
```

About 520 lines with comments, all of it in `BounceBW.jl`: a Laurent-polynomial type, the Riccati recursion, the Hermite reduction and the two normalization series. `Potential`, `eigenstate_coeffs` and `ε_l` are reused unchanged.

Open design questions for you:

1. Scope. Cubic and quartic potentials are exact end to end, with closed forms for $S$ and $K$. Higher degree needs quadrature for the periods. I would ship cubic and quartic first and return the reduction data $(r_n,c_{n,j})$ for the rest.
2. Whether `width_series` should expose the reduction data or only numbers.
3. Whether a helper that recentres a polynomial on a chosen minimum belongs in the package. Expanding around a false vacuum needs the minimum at $x=0$ with $V(0)=0$, and that shift is exact only when the minimum is rational.
4. The shooting solver should stay a test-only reference.

## 11. Reproduction

Julia 1.13.3, from the repository root, with the existing research environment:

```sh
julia --project=research/resonances research/resonances/bounce/checks/exact.jl
julia --project=research/resonances research/resonances/bounce/checks/shooting_reference.jl
julia --project=research/resonances research/resonances/bounce/checks/sectors.jl
julia --project=research/resonances research/resonances/bounce/checks/large_order.jl
julia --project=research/resonances research/resonances/bounce/checks/real_spectrum.jl
julia --project=research/resonances research/resonances/bounce/checks/borel_false_vacuum.jl
```

Run times on an Apple M1 Pro, including compilation: `exact.jl` 15 s, `shooting_reference.jl` 15 s, `sectors.jl` 9 min, `large_order.jl` 45 s, `real_spectrum.jl` 80 s, `borel_false_vacuum.jl` 3 min. No dependencies were added.

| file | content |
|---|---|
| `BounceBW.jl` | the method: recursion (3), residue condition (4), reduction (10) and (11), assembly (13) and (14), prediction (16) |
| `SectorShooting.jl` | independent reference: sector eigenvalues by Taylor-series integration along rays |
| `checks/cases.jl` | the seven benchmark potentials and their sectors |
| `checks/*.jl` | the checks of sections 3 to 7 and 9. `borel_false_vacuum.jl` reuses `../borel_pade.jl`, `exact.jl` reuses `../widths/WidthReconstruction.jl` |
| `results/*.txt` | their saved output |
