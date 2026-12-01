# Resonances from Bender–Wu-type recursions

Research report on the `research/resonances` branch of `BenderWu.jl`.
All numbers below come from scripts in this directory; section 11 lists them.
Statements are labelled **[proved]**, **[proof sketch]**, **[numerical]** or **[conjecture]**.

## Summary

The question was whether the polynomial termination of the Bender–Wu (BW) recursion can be replaced by an outgoing-wave condition, so that one algebraic recursion gives both $E_R$ and the exponentially small width.

The answer splits in two.

The coupling-order recursion cannot do it. Order by order in $g$ the BW eigenfunction decays in the whole double sector $|\arg x|<\pi/4$, which contains both the real axis and the complex-scaled ray $\arg x=\pi/6$. Perturbation theory therefore cannot tell a bound state of $+g x^4$ from a resonance of $-g x^4$, and $e^{-1/(3g)}$ is invisible at every finite order **[proved, §5]**. I checked this directly. Expanding the resonance quantization condition below in powers of $g$ returns the ordinary real BW coefficients, whatever boundary condition it implements **[numerical, §5.3]**.

At fixed coupling it works, and the result keeps the BW structure. Write $\psi=e^{-\beta\omega x^2/2}\sum_k a_k x^k$ and keep the exact Taylor recursion for $a_k(E)$. The BW termination condition becomes the asymptotic termination
$$
a_N(E;\beta)=0,\qquad N\to\infty,
$$
which is a truncated Hill determinant. Its roots converge to the eigenvalues of the boundary-value problem selected by the Stokes direction in which $u=e^{\beta\omega x^2/2}\psi$ grows fastest. The phase of $\beta$ therefore *is* the boundary condition. For $V=x^2/2-gx^4$ the outgoing condition corresponds to $\arg\beta\in(-2\pi/3,0)$, exactly the complex-scaling window $\beta=e^{-2i\theta}$, $0<\theta<\pi/3$. The standard choice $\beta=1$ sits on a sector boundary. Its roots are real and never converge, and they scatter around $E_R$ on the scale $\Gamma/2$ **[proof sketch §3.2, numerical §3.3]**.

The method is cheap and accurate. The ground-state resonance at $g=0.05$ agrees with the published Riccati–Padé value of Fernández & García (2017) to 121 digits in $\operatorname{Re}E$ and 118 in $\operatorname{Im}E$. At $g=10^{-3}$ it gives $\operatorname{Im}E_0=-4.31901985523\ldots\times10^{-144}$ to 184 significant digits in under 0.1 s. It agrees with an independent complex-scaling solver to 56–114 digits for $\nu=0,1,2$ of the quartic and $\nu=0,1$ of the cubic. Without any semiclassical input, the computed widths reproduce the one-instanton coefficients $c_1=-95/24$ (fit $-3.958330$) and $c_2=-13259/1152$ (fit $-11.516$) **[numerical, §7]**.

The ingredients are not new. Hill determinants date from 1971. Killingbeck (2007) already used a complex parameter in the exponential factor of the series to compute resonances; according to Fernández (2008) it had to be tuned for convergence. The Riccati–Padé method has computed inverted-quartic resonances from Taylor data since 1995, without any parameter and without a proof. What I could not find in the literature is the selection rule that explains which problem a truncated recursion solves, with its consequences: the phase diagram, the failure of real $\beta$, the predicted convergence rate, and the conditions for asymmetric potentials. Section 10 assesses originality and publication value.

The only global information the method needs is the Stokes geometry at infinity, which comes from the top coefficients of the polynomial (§4.4). For the even quartic, cubic and sextic it is just the sign and degree of the leading term.

## 1. The existing package

`src/BenderWu.jl` implements the Sulejmanpasic–Ünsal form of the BW recursion. A `Potential{T}` stores real coefficients $v_n$ of $V(x)=\sum_{n\ge2}v_nx^n$ and $\omega=\sqrt{2v_2}$. The package expands in the coupling of $H(g)=-\tfrac12\partial_x^2+V(gx)/g^2$,
$$
\psi_\nu=e^{-\omega x^2/2}\sum_l g^l\sum_{k\le K_l}A^{(\nu)}_{k,l}x^k,\qquad E_\nu=\sum_l\varepsilon_l g^l .
$$
`A_kl`/`ε_l` compute these recursively and `fill_Akl!` iteratively. The boundary condition is built into the support bound $K_l=$ `max_k(pot, ν, l)`. At each order the wavefunction correction is a polynomial times the Gaussian, and the recursion closes because $A_{k,l}=0$ for $k>K_l$. That polynomial termination is the formal remnant of normalizability on the real axis. The normalization is $A_{\nu,0}=1$ and $A_{\nu,l}=0$ for $l>0$.

Facts that matter here:

- `Potential` accepts only real coefficient types and requires $v_2>0$. Complex energies, complex coordinates and complex Gaussian parameters are not supported anywhere in the core.
- Arbitrary precision is supported through `BigFloat` and exact `Rational{BigInt}`.
- The value of the BW series at $g=1$ is the perturbative energy of $H=-\tfrac12\partial^2+V(x)$ itself. A resonance solver for a given `Potential` therefore computes the nonperturbative counterpart of `Σ ε_l(pot, ν, l)`.

The prototype reuses `Potential` as the container for $V$ and uses `fill_Akl!` for two purposes, starting guesses (the optimally truncated BW series) and the Borel–Padé cross-check. Nothing in the core needed to change.

## 2. Problem and boundary conditions

### 2.1 Hamiltonian and resonances

The benchmark is $H=-\tfrac12\partial_x^2+\tfrac12x^2-gx^4$, $g>0$. Resonances are $E=E_R-\tfrac i2\Gamma$ with $\operatorname{Im}E<0$. Two equivalent definitions are in use.

1. Analytic continuation. The eigenvalues $E(\lambda)$ of $\tfrac12p^2+\tfrac12x^2+\lambda x^4$ continue analytically from $\lambda>0$ into the plane cut along $\lambda<0$. The resonance is the boundary value at $\lambda=-g\mp i0$ (Loeffel, Martin, Simon, Wightman 1969; Simon 1970).
2. Complex scaling. For $x=e^{i\theta}t$ with $0<\theta<\pi/3$ the operator $H_\theta=e^{-2i\theta}(-\tfrac12\partial_t^2)+\tfrac12e^{2i\theta}t^2-ge^{4i\theta}t^4$ has discrete spectrum with $L^2$ eigenfunctions, and its $\theta$-independent eigenvalues are the resonances. At $\theta=\pi/6$, $H_\theta=e^{-i\pi/3}\big[-\tfrac12\partial_t^2+gt^4+\tfrac12e^{2\pi i/3}t^2\big]$, a confining quartic with complex harmonic term.

### 2.2 Stokes geometry

For $|x|\to\infty$ the WKB solutions are
$$
\psi_\pm\sim x^{-1}\exp\!\Big[\pm i\Big(\tfrac{\sqrt{2g}}{3}x^3-\tfrac{x}{2\sqrt{2g}}\Big)\Big]\big(1+O(x^{-1})\big),
$$
from $\int\sqrt{2(E-V)}\,dx=\sqrt{2g}\,x^3/3-x/(2\sqrt{2g})+O(x^{-1})$. The $E$-dependence enters only at order $x^{-1}$ in the exponent. There are six Stokes sectors
$$
S_j=\{|\arg x-\varphi_j|<\pi/6\},\qquad \varphi_j=\pi/6+j\pi/3 ,
$$
in each of which one solution is subdominant. The sector boundaries are $\arg x\in\{0,\pi/3,\dots\}$. The real axis is a boundary, where both solutions oscillate. The outgoing wave $\psi_+\propto e^{+i\sqrt{2g}x^3/3}$ on $x\to+\infty$ continues into $S_0$ and decays there, since $ie^{3i\pi/6}=-1$. The resonance condition for parity states is therefore
$$
\psi\ \text{subdominant in } S_0\ (\text{centre }\pi/6)\ \text{and}\ S_3\ (\text{centre }7\pi/6).
$$
Other pairs define other spectral problems with the same differential equation:

| subdominant in | spectrum |
|---|---|
| $S_0,S_3$ (centres $\pi/6,7\pi/6$) | resonances $E^*$ |
| $S_5,S_2$ (centres $-\pi/6,5\pi/6$) | anti-resonances $\overline{E^*}$ |
| $S_1,S_4$ (centres $\pm\pi/2$) | $-E_{\rm AHO}(g)$, with $E_{\rm AHO}$ the bound states of $\tfrac12x^2+gx^4$ (substitute $x=iy$) |

For a polynomial of degree $d$ there are $d+2$ sectors of opening $2\pi/(d+2)$. For the inverted sextic the escape sector is centred at $\pi/8$. For the cubic $\tfrac12x^2-gx^3$ the two relevant sectors are centred at $\pi/5$ (escape) and $\pi$ (bound side). The corresponding uniform complex-scaling windows are $0<\theta<\pi/3$, $\pi/4$ and $\pi/5$.

### 2.3 Fixed-coupling recursion with a complex Gaussian

Write $\psi=e^{-bx^2/2}u$, $b=\beta\omega$, $u=\sum_ka_kx^k$. Then $u''-2bxu'+(2E-b)u+(b^2x^2-2V)u=0$, so
$$
(k+2)(k+1)\,a_{k+2}=(2bk+b-2E)\,a_k-\sum_{n\ge2}w_n\,a_{k-n},\qquad w(x)=b^2x^2-2V(x)=\sum_nw_nx^n .
$$
For $\beta=1$ and the quartic this is the recursion of the task, $(k+2)(k+1)a_{k+2}=(2k+1-2E)a_k-2ga_{k-4}$. `series_coeffs` in `Resonances.jl` implements the general form, with $\partial a_k/\partial E$ propagated alongside for Newton's method. The coefficients are polynomials in $E$. $u$ is entire of order 3, so the series converges for every $x$.

## 3. Asymptotic termination

### 3.1 Termination is the Hill determinant

For even states, $b_m=a_{2m}$ obeys a lower-Hessenberg recursion with superdiagonal $(2m+2)(2m+1)$. The determinant of its $M\times M$ truncation equals $\pm\prod_m(2m+2)(2m+1)\cdot b_M(E)$, so $a_N(E)=0$ is exactly the classical Hill-determinant condition (Biswas et al. 1971, 1973) with Gaussian parameter $\beta$. BW termination says $A_{k,l}=0$ exactly for $k>K_l$ at each order in $g$. Asymptotic termination asks for $a_N\to0$ in the sense of zeros of $a_N(E)$ as $N\to\infty$ at fixed $g$.

### 3.2 Selection rule

**Proposition 1 [proof sketch].** Let $\psi_E$ be the solution fixed by initial data at $x=0$ and $u_E=e^{bx^2/2}\psi_E$. In each Stokes sector write $\psi_E=C_j(E)\,\psi^{\rm grow}_j+D_j\psi_j$, where $\psi_j$ is the subdominant solution of $S_j$. The coefficient $C_j(E)\propto W[\psi_E,\psi_j]$ is entire in $E$ and vanishes exactly when $\psi_E$ is subdominant in $S_j$. Then for $N\to\infty$
$$
a_N(E)=\sum_jC_j(E)\,\beta_j(N)\,\big(1+O(N^{-1/3})\big)
$$
uniformly for $E$ in compact sets. Here $\beta_j(N)$ is the saddle-point contribution of direction $\varphi_j$ to $a_N=\frac1{2\pi i}\oint u_E\,x^{-N-1}dx$ and does not depend on $E$ at leading order. If one direction $\varphi_*$, or for parity states one antipodal pair, has $|\beta_j/\beta_*|\to0$ for all $j\ne*$, then $a_N/\beta_*(N)\to C_*(E)$ uniformly. By Hurwitz's theorem the zeros of $a_N$ in any compact set converge, with multiplicity, to the zeros of $C_*$, which are the eigenvalues of the problem "subdominant in $S_*$".

To leading order $|\beta_j(N)|\propto\exp[\operatorname{Re}(be^{2i\varphi_j})\,r_N^2/2]$ times a $j$-independent factor, with saddle radius $r_N=(N/\sqrt{2g})^{1/3}$. The cubic part of the exponent has the same modulus in all six directions, so the Gaussian decides. With $b=e^{i\alpha}$ the weights are $\cos(\alpha+\pi/3)$, $\cos(\alpha-\pi/3)$ and $-\cos\alpha$ for the directions $\pi/6$, $-\pi/6$ and $\pi/2$. This gives three windows:

| $\alpha=\arg\beta$ | dominant directions | limit of the roots |
|---|---|---|
| $(-2\pi/3,0)$ | $\pi/6,\ 7\pi/6$ | resonance $E^*$ |
| $(0,2\pi/3)$ | $-\pi/6,\ 5\pi/6$ | $\overline{E^*}$ |
| $(2\pi/3,4\pi/3)$ | $\pm\pi/2$ | $-E_{\rm AHO}(g)$ |
| $0,\ \pm2\pi/3$ | tie | no convergence |

In the rotated coordinate $x=e^{i\theta}t$ one has $a_kx^k=(a_ke^{ik\theta})t^k$, and $\beta=e^{-2i\theta}$ makes the prefactor the ordinary $e^{-\omega t^2/2}$. The resonance window $\alpha\in(-2\pi/3,0)$ is therefore $\theta\in(0,\pi/3)$, the complex-scaling window. Stated in that frame, the ordinary Hill determinant of the complex-scaled Hamiltonian converges to the resonances whenever $\theta$ lies strictly inside the window. The best choice in the table is $\theta=\pi/6$, the sector centre, where $\alpha=-\pi/3$. The subleading terms of §3.4 shift the practical optimum to $\alpha\approx-\pi/4$.

What the sketch leaves out is the uniform error bound for the saddle-point evaluation, together with the estimate of the arcs near the anti-Stokes lines where $|u|$ is exponentially smaller. Both are standard for entire functions with sectorial asymptotics (Sibuya 1975), but I have not written them out. Section 3.4 shows the decomposition is quantitatively right.

That the zeros of $C_{\pi/6}$ are the resonances follows from §2.1. If $C_{\pi/6}(E)=0$ for an even or odd $\psi_E$, parity also gives subdominance in $S_3$. Then $\psi_E(e^{i\pi/6}t)\in L^2(\mathbb R)$ is an eigenfunction of $H_{\pi/6}$.

### 3.3 Phase diagram and the failure of the real Gaussian [numerical]

`experiments/phase_diagram.jl` uses $g=0.1$ with $N=400$ and $800$. The limits found are:

| $\alpha$ | $E(N=800)$ | $\lvert E_{800}-E_{400}\rvert$ | limit |
|---|---|---|---|
| $-180^\circ\ldots-135^\circ$ | $-0.559146327183520$ | $2\times10^{-13}\ldots2\times10^{-33}$ | $-E_{\rm AHO}$ |
| $-120^\circ$ | | $1\times10^{-5}$ | none (boundary) |
| $-90^\circ\ldots-15^\circ$ | $0.397440629820855-0.044706147533225\,i$ | $10^{-9}\ldots10^{-23}$ | $E^*$ |
| $0^\circ$ | $0.4778\ldots$ (real) | $8\times10^{-2}$ | none |
| $15^\circ\ldots90^\circ$ | $0.397440629820855+0.044706147533225\,i$ | $10^{-9}\ldots10^{-23}$ | $\overline{E^*}$ |

$E_{\rm AHO}(0.1)=0.559146327183520$ is the ground state of $\tfrac12x^2+0.1x^4$. I computed it with $\beta=1$, where the confining problem has an ordinary convergent Hill determinant.

**Proposition 2 [proof sketch].** For real $\beta$ and real $V$, $a_N(E)$ has real coefficients. For $\beta=1$ the directions $\pm\pi/6$ tie exactly, so $a_N(E)\approx2\operatorname{Re}[C_+(E)\beta_+(N)]$ on the real axis. The roots satisfy $C_+(E)/C_-(E)=-\beta_-(N)/\beta_+(N)$, a number of modulus one, so they lie on the curve $|C_+|=|C_-|$. Near $E^*$, $C_+(E)\approx C'(E-E^*)$ and $C_-(E)=\overline{C_+(\bar E)}$, and that curve is the perpendicular bisector of $E^*$ and $\overline{E^*}$, which is the real axis. Roots near $E_R$ are therefore real, at
$$
E_N-E_R=\tfrac{\Gamma}{2}\tan\phi_N
$$
with a phase $\phi_N$ that rotates with $N$. They track $E_R$ to $O(\Gamma)$ but never converge, and they never acquire a width. `experiments/boundary_conditions.jl` part (3) gives the offsets $(E_N-E_R)/(\Gamma/2)$ at $g=0.05$ for $N=200,300,\dots,1200$. They come out as $0.37, -0.11, 3.05, -4.16, -7.04, 1.84, 0.10, -2.55, 0.36, -7.43, -0.38$. These values look Cauchy distributed, as $\tan$ of a uniform phase should. This is the concrete answer to the warning that zeros of a truncated wavefunction need not converge to resonances.

### 3.4 Convergence rate [numerical]

Including the saddle shift and the linear term of the WKB exponent, the root error should behave like
$$
\log|E_N-E^*|\approx\text{const}+\max_{j\neq*}\big[\operatorname{Re}F_j(x_j)-\operatorname{Re}F_*(x_*)\big]+\tfrac12\log|F_*''/F_j''|,
$$
$$
F_j(x)=\tfrac b2x^2+\sigma_ji\big(\tfrac{\sqrt{2g}}3x^3-\tfrac{x}{2\sqrt{2g}}\big)-(N+2)\log x ,
$$
where $x_j$ is the saddle of $F_j$ near $r_Ne^{i\varphi_j}$, $\sigma=-1$ at $\pi/6$ and $\sigma=+1$ at $-\pi/6,\pi/2$. `experiments/rate_theory.jl` compares this with the observed error. The offset stays constant over 55 orders of magnitude.

| $g$, $\alpha$ | $N=100$ | 200 | 400 | 800 | 1600 |
|---|---|---|---|---|---|
| 0.1, $-\pi/3$: observed $\log_{10}$ error | $-7.18$ | $-12.68$ | $-21.93$ | $-37.24$ | $-62.36$ |
| 0.1, $-\pi/3$: observed − predicted | $-0.96$ | $-0.96$ | $-0.96$ | $-0.97$ | $-0.97$ |
| 0.05, $-\pi/4$: observed $\log_{10}$ error | $-10.57$ | $-18.17$ | $-28.92$ | $-46.10$ | $-73.71$ |
| 0.05, $-\pi/4$: observed − predicted | $-1.96$ | $-2.04$ | $-2.16$ | $-2.16$ | $-2.16$ |

Asymptotically the error is $\exp[-\Delta(\alpha)\,r_N^2+O(r_N/\sqrt{g})]$ with $\Delta(-\pi/3)=3/4$. This is subexponential in $N$, since $r_N^2\propto N^{2/3}$, but fast in practice. The $g$-dependent offset reflects the $N$-independent ratio $C_j(E^*)/C_*'(E^*)$.

### 3.5 Working precision [numerical]

The Newton root has an absolute rounding error of a few units of $2^{-p}$ at $p$ bits. Precision does not need to grow with $N$ for parity states. To resolve $\operatorname{Im}E$ to $q$ digits one needs about $\log_2(E_R/|\operatorname{Im}E|)+q\log_2 10$ bits. The complex-scaling solver follows the same rule, and the rule applies to every method that produces $E$ as a single complex eigenvalue. A flux formula $\Gamma=j/\lVert\psi\rVert^2$ at real energy avoids it, at the price of a separate computation of $E_R$.

Measured in `experiments/termination_convergence.jl`, with $\beta=e^{-i\pi/4}$ and the reference taken at $2N$ and twice the precision:

| $g$ | bits | $N$ | $\lvert E_N-E\rvert$ | rel. error of $\operatorname{Im}E$ | time |
|---|---|---|---|---|---|
| 0.1 | 256 | 640 | $2\times10^{-32}$ | $5\times10^{-31}$ | 0.03 s |
| 0.02 | 256 | 640 | $4\times10^{-55}$ | $4\times10^{-49}$ | 0.02 s |
| 0.01 | 320 | 1280 | $2\times10^{-97}$ | $6\times10^{-84}$ | 0.04 s |
| 0.002 | 800 | 1280 | $3\times10^{-163}$ | $3\times10^{-92}$ | 0.04 s |
| 0.001 | 1200 | 2560 | $6\times10^{-327}$ | $5\times10^{-184}$ | 0.09 s |

### 3.6 Order of limits and the crossover $N_c\approx1/g$ [numerical]

For $N\lesssim1/g$ the coefficients are still in the harmonic regime, where $u\approx e^{(\beta-1)x^2/2}$ plus a growing piece $e^{(\beta+1)x^2/2}$. There the roots converge geometrically to the perturbative energy, at rate $(|\beta-1|/|\beta+1|)^{N/2}=10^{-N/5.2}$ for $\beta=e^{-i\pi/4}$. That matches the observed slope. $\operatorname{Im}E$ appears once this error falls below $|\operatorname{Im}E|\sim e^{-1/(3g)}$, which gives $N\gtrsim0.75/g$. The first grid point at which $\operatorname{Im}E_N$ is correct to better than 10% is $N\approx40$ at $g=0.02$, $160$ at $0.01$, $240$ at $0.005$, $480$ at $0.002$ and $960$ at $0.001$.

At fixed $N$, $E_N(g)$ is a simple root of a polynomial in $(E,g)$ and hence analytic at $g=0$. So $\operatorname{Im}E_N(g)=O(g^k)$ and $\operatorname{Im}E_N/\operatorname{Im}E\to\infty$ as $g\to0$. The limits do not commute:
$$
\lim_{g\to0}\lim_{N\to\infty}\frac{\operatorname{Im}E_N(g)}{\operatorname{Im}E(g)}=1,\qquad\lim_{N\to\infty}\lim_{g\to0}\frac{\operatorname{Im}E_N(g)}{\operatorname{Im}E(g)}=\infty .
$$
This nonuniformity is unavoidable for any fixed-$N$ algebraic condition, by the argument of §5.

## 4. Finite-radius conditions and potentials without parity

### 4.1 Dirichlet on the complex ray

Impose $\psi(x_R)=0$ at $x_R=Re^{i\pi/6}$ with the Taylor series truncated at $N$. At fixed $R$, $\psi_E(x_R)$ is entire in $E$ and the truncated sums converge uniformly in $E$, so Hurwitz gives convergence to the Dirichlet eigenvalues $E_D(R)$ of the segment $[-x_R,x_R]$ **[proved]**. As $R\to\infty$, $E_D(R)\to E^*$ with error $\approx\exp[-2\operatorname{Re}S(x_R)]$, where $S(x)=[1-(1-2gx^2)^{3/2}]/(6g)$ is the WKB exponent of the subdominant solution **[numerical]**. Rounding is harmless because the shooting runs toward the dominant solution.

| $g$ | $R\sqrt{2g}$ | $N$ | Dirichlet $\lvert E-E^*\rvert$ | $e^{-2\operatorname{Re}S}$ | Robin $\lvert E-E^*\rvert$ |
|---|---|---|---|---|---|
| 0.1 | 2.0 | 341 | $4.3\times10^{-11}$ | $2.0\times10^{-11}$ | $4.2\times10^{-19}$ |
| 0.1 | 3.0 | 871 | $1.6\times10^{-37}$ | $6.6\times10^{-38}$ | $4.1\times10^{-50}$ |
| 0.02 | 1.5 | 735 | $2.4\times10^{-22}$ | $3.3\times10^{-23}$ | $2.2\times10^{-29}$ |
| 0.02 | 2.5 | 2560 | $5.4\times10^{-106}$ | $6.4\times10^{-107}$ | $8.7\times10^{-119}$ |

The order of limits matters here as well. At fixed $N$ and $R\to\infty$ the truncated sum is dominated by $a_Nx^N$, so the Dirichlet root tends to the termination root $a_N(E;\beta)=0$ of the series used. It therefore depends on $\beta$ and not on the ray. With $\beta=1$, $N=120$, $g=0.1$, the root is accurate to $1.8\times10^{-8}$ at $R\sqrt{2g}=2$ but drifts to the real number $0.39395$ as $R$ grows. With $\beta=e^{-i\pi/4}$ the same limit is the good termination root. So $\lim_R\lim_N$ gives the resonance for any $\beta$, while $\lim_N\lim_R$ gives the resonance only for admissible $\beta$.

### 4.2 Asymptotic Robin condition

The Riccati function $y=\psi'/\psi$ of the outgoing solution has an asymptotic expansion $y\sim\sum_mc_mx^{2-m}$, $c_0=+i\sqrt{2g}$, with an algebraic recursion
$$
c_n=\frac{1}{2c_0}\Big[q_{4-n}-\sum_{i=1}^{n-1}c_ic_{n-i}-(5-n)\,c_{n-3}\Big],\qquad 2(V-E)=\sum_nq_nx^n,
$$
which is a BW-type recursion at infinity (`riccati_out`). Imposing $\psi'(x_R)=y(x_R)\psi(x_R)$ is a Wronskian condition against an approximate Jost solution. At the same $R$ it gains 7 to 13 orders of magnitude over Dirichlet, as the last column above shows. The series is divergent, so the gain is a prefactor: optimal truncation leaves an error of the same exponential order.

### 4.3 Two-solution conditions: the cubic

Without parity one needs subdominance in two sectors, for instance $\pi/5$ and $\pi$ for $V=\tfrac12x^2-gx^3$. Proposition 1 applies to the Casoratian
$$
D_N(E)=a_N^{(0)}a_{N+1}^{(1)}-a_{N+1}^{(0)}a_N^{(1)}
$$
of the fundamental solutions. Its zeros converge to the eigenvalues of the problem "subdominant in the two directions of largest weight", provided the second weight strictly exceeds the third. For the cubic the weights $\cos(2\varphi_j+\alpha)$ at $\varphi_j=\pi/5+2\pi j/5$ select $\{\pi/5,\pi\}$ for $\alpha\in(-2\pi/5,0)$. That is again $\beta=e^{-2i\theta}$ with $\theta$ in the cubic's complex-scaling window $(0,\pi/5)$. The window scan in `experiments/generality.jl` confirms the edges: $-70^\circ$ converges slowly and $-80^\circ$ does not.

Two caveats came out of the experiments.

1. Precision loss. The $x^{3/2}$ term of the cubic WKB exponent breaks the tie between the two selected directions by $\exp(O(r_N^{3/2}))$. The determinant then has to resolve the weaker component beneath the stronger one. The loss grows like $N^{3/5}$. It was 33 digits at $N=800$ and 55 digits at $N=1600$ for $g=0.1$ (`generality.jl` part 4). With enough bits the result is limited only by convergence: 102/97 digits at $N=1600$, 768 bits.
2. Subleading terms of $V$. For $V=\tfrac12x^2+\lambda x^3-gx^4$, both ends escape, but the cubic term adds $\mp i\kappa x^2$ with $\kappa=\lambda/(2\sqrt{2g})$ to the exponents at the two escape directions. With $b=|\beta|e^{-i\pi/3}$ the gap becomes $\tfrac34|\beta|-\sqrt3\kappa$. Convergence needs $|\beta|>(4/\sqrt3)\kappa$. At $\lambda=0.2$, $g=0.02$ ($\kappa=0.5$) the Casoratian fails for $|\beta|=1$ and agrees with a two-point Dirichlet condition to $4\times10^{-100}$ for $|\beta|=2$ (`generality.jl` part 3).

### 4.4 Which global information is needed

The recursion uses only local data at $x=0$. The boundary condition enters through one choice: which Stokes sectors are "infinity" for the problem. The information that fixes this choice is

1. the sector directions, which follow from the degree and the phase of the leading coefficient, and
2. for the termination and Casoratian conditions, the polynomial part of the WKB exponent down to order $x^2$, which comes from the top coefficients $v_d,\dots,v_{d/2+1}$. The Gaussian must dominate every term of that order that distinguishes the selected sectors from the others.

For the even quartic, the cubic and the even sextic the leading term is enough. For general polynomials one may need a larger $|\beta|$ as in §4.3, a shift of the expansion point that removes $v_{d-1}$, or a prefactor $e^{P(x)}$ with $\deg P>2$. The finite-radius ray conditions of §4.1 need only item 1 and always work, at the price of choosing $R$ and $N(R)$.

For analytic but non-polynomial potentials the Taylor series at $x=0$ has a finite radius of convergence. One then needs analytic continuation along the ray, by re-expanding the same recursion at shifted centres, and the potential must be analytic in the escape sectors (dilation analyticity). That is an essential global requirement, not a technicality.

## 5. Why the coupling-order recursion cannot produce the width

### 5.1 Formal uniqueness

**Proposition 3 [proved].** Consider the formal ansatz $E=\sum_l\varepsilon_lg^l$, $\psi=e^{-x^2/2}\sum_lg^lP_l(x)$ with polynomials $P_l$ and $P_l(0)=\delta_{l0}$, for $V=\tfrac12x^2-gx^4$. The ansatz has exactly one solution, with real rational $\varepsilon_l$.

Proof. At order $l$, $L_0P_l=R_l$ with $L_0P=P''-2xP'+(2\varepsilon_0-1)P$ and $R_l=-2x^4P_{l-1}-2\sum_{m=1}^l\varepsilon_mP_{l-m}$. With $\varepsilon_0=\tfrac12$, $L_0x^k=k(k-1)x^{k-2}-2kx^k$ is triangular on polynomials with diagonal $-2k$. Degrees $k\ge1$ are solved uniquely. The constant term gives one linear equation in which $\varepsilon_l$ appears with coefficient $-2$, so it fixes $\varepsilon_l$. Everything stays rational. ∎

So there is no freedom left at any order in which a boundary condition could enter. Each $P_l(x)e^{-x^2/2}$ decays throughout $|\arg x|<\pi/4$. That double sector contains the real axis, which is the bound-state condition for $+gx^4$, and the ray $\pi/6$, which is the resonance condition for $-gx^4$. At every finite order the formal eigenfunction satisfies both. Substituting $x=e^{i\theta}t$ order by order shows that BW perturbation theory for the complex-scaled Hamiltonian $H_\theta$ has the same unique solution, so it returns the identical series.

### 5.2 Flatness and reality

**Proposition 4 [proved].** $f(g)=g^{-1/2}e^{-1/(3g)}$ is $o(g^n)$ as $g\to0^+$ for every $n$, so $E(g)$ and $E(g)+cf(g)$ have the same asymptotic series. Any finite partial sum, and any algebraic expression in finitely many $\varepsilon_l$ with real coefficients, is real for real $g$. No finite-order modification of the recursion can therefore produce $\operatorname{Im}E$. The series fixes $E$ only together with a summation rule. Borel summability in Watson's sense needs analyticity in a sector of opening $>\pi$. The resonance is the lateral boundary value, which uses all coefficients.

### 5.3 The resonance condition expanded in $g$ is the BW series [numerical]

`experiments/coupling_expansion.jl` solves $a_N(E(g);g,\beta)=0$ order by order in $g$ for $E(g)=\sum_ke_{N,k}g^k$. This is a BW-style expansion of the resonance quantization condition itself.

| $\beta$ | $N=80$: max rel. deviation | $N=320$: max rel. deviation | $N=320$: $\max\lvert\operatorname{Im}e_{N,k}\rvert$ |
|---|---|---|---|
| $e^{-i\pi/4}$ (resonance window), target $\varepsilon_k$ | $4.5\times10^{-4}$ | $2.1\times10^{-41}$ | $1.4\times10^{-36}$ |
| $e^{+i\pi/4}$ (anti-resonance window), target $\varepsilon_k$ | $4.5\times10^{-4}$ | $2.1\times10^{-41}$ | $1.4\times10^{-36}$ |
| $1$, target $\varepsilon_k$ | exact | exact | 0 |
| $-1$ ($-E_{\rm AHO}$ window), target $-(-1)^k\varepsilon_k$ | exact | exact | 0 |

Here $\varepsilon_k=\tfrac12,-\tfrac34,-\tfrac{21}8,-\tfrac{333}{16},\dots$ are the BW coefficients from `fill_Akl!`, for $k=0,\dots,6$. The resonance and anti-resonance conditions produce the same real series, and their difference is a pure $N\to\infty$ effect at fixed $g$.

### 5.4 Generalized ansätze

- A transseries ansatz $E=\sum_k\varepsilon_kg^k+\sigma g^{-1/2}e^{-1/(3g)}\sum_k\varepsilon^{(1)}_kg^k+\dots$ gives linear recursions for the instanton sectors, but their normalization $\sigma\varepsilon_0^{(1)}$ requires matching the perturbative wavefunction at $x\ll g^{-1/2}$ to the WKB solution beyond the barrier. That is semiclassical input. For genus-one potentials the Dunne–Ünsal relation determines the fluctuation series from $E(\nu,g)$, which `find_epoly` provides. It is resurgent reconstruction, category 4 below.
- Optimal truncation at $k\approx1/(3g)$ has an error of order $\Gamma$ itself, so it says nothing about $\Gamma$. Hyperasymptotics needs the Stokes data.
- Lateral Borel–Padé summation of the BW series gives the resonance with no nonperturbative input for this potential, because the lateral sum is the analytic continuation of §2.1. It needs very many coefficients and a summation prescription, and it is a resummation rather than a boundary condition (§6.3).

### 5.5 Classification

| approach | category |
|---|---|
| BW in powers of $g$ with any finite-order modification | 1. cannot produce $\operatorname{Im}E$ (§5.1–5.2) |
| termination $a_N(E;\beta)=0$, Casoratian | 2. exact fixed-coupling Taylor recursion with a boundary condition at infinity encoded in the coefficient asymptotics |
| Dirichlet/Robin on complex rays, Taylor shooting | 3. global spectral calculation from local series data |
| complex scaling in an oscillator basis | 3. global spectral calculation (reference) |
| Riccati–Padé Hankel determinants | 2/3. local Taylor data, empirical convergence (§6.2) |
| lateral Borel–Padé of the BW series | 4. resummation, no nonperturbative input needed here |
| transseries, Dunne–Ünsal, exact WKB | 4. resurgence or semiclassical input |

The termination method is not a modification of the perturbative recursion. It is the coefficient recursion in $x$, read at fixed $g$ with $E$ unknown. Its BW content is the replacement of polynomial termination by asymptotic termination in the complex-scaled frame.

## 6. Related methods

### 6.1 Complex scaling in an oscillator basis

`reference_complex_scaling.jl`, written as an independent check, builds $H_\theta$ in $M$ Hermite functions in BigFloat. It locates the eigenvalue with a Float64 diagonalization and refines it by inverse iteration and complex-symmetric Rayleigh-quotient iteration with a banded LU. It needs no Taylor recursion. $\theta$, $M$, $\Omega$ and the precision were each varied. Its window checks reproduce $0<\theta<\pi/3$ for the quartic and $0<\theta<\pi/5$ for the cubic. Termination and complex scaling are two discretizations of the same rotated problem, a Galerkin method in Hermite functions on one side and truncation of the monomial recursion on the other. The termination needs only $O(N)$ work per energy evaluation and no eigenvalue search.

### 6.2 Riccati–Padé method

`riccati_pade.jl` implements the method of Fernández, Ma and Tipping (1989) for parity states. A subagent wrote it, and I finished it after the agent was stopped. For parity $s\in\{0,1\}$ put $f=s/x-\psi'/\psi=\sum_jf_jx^{2j+1}$. The Riccati equation $f^2-2sf/x-f'=2(V-E)$ gives
$$
f_0=\frac{2E}{2s+1},\qquad f_j=\frac{\sum_{k=0}^{j-1}f_kf_{j-1-k}-c_j}{2j+2s+1},\qquad c_1=1,\ c_2=-2g .
$$
The quantization condition is $H_D^d(E)=\det[f_{i+j+d+1}]_{i,j=0}^{D-1}=0$. It is a real polynomial in $E$ of degree $D(D+d+1)$, so roots come in conjugate pairs. The code finds roots by Newton's method, with the derivative from Jacobi's formula, and counts them by the argument principle.

The results are in `results/riccati_pade.txt` (the script's own tables up to $D=20$, 281 s on 8 threads) and `results/riccati_pade_checks.txt` (comparison with the termination roots).

1. It converges to the resonances for every case tested, $\nu=0,1,2$ at $g=0.1,0.05,0.02$, and geometrically in $D$. The rate is $10^{-1.87D}$ at $g=0.1$, $10^{-1.82D}$ at $0.05$ and $10^{-1.68D}$ at $0.02$, which gives 32 to 35 digits at $D=20$. At $g=0.05$ a continuation to $D=60$ agrees with the termination root to 111 digits in $\operatorname{Re}E$ and 110 in $\operatorname{Im}E$. $d=0$ and $d=1$ give the same limit.
2. Several roots of $H_{10}$ in the lower half plane, three to five per resonance, flow to each resonance as $D$ grows. In addition, the coarse scan at $D=10$ finds zero to three roots per parity sector in the box $\operatorname{Re}E\in[0,3]$, $|\operatorname{Im}E|\le1.2$ that do not settle by $D=20$. The census at $D=10$ (section 3 of the script) finds 12 to 23 roots in the box. Of these, 4 to 6 lie within a small disk around each resonance, the same number lie around its conjugate, and 0 to 5 lie elsewhere. Near each resonance $H_D$ therefore has a tight cluster of roots. A continuation must step $D$ by one. Jumping from $D=20$ to $D=40$ lands Newton on the wrong member of the cluster or stalls it.
3. $H_D$ also has real roots near $E_R$. At $g=1/200$ ($|\operatorname{Im}E|\approx1.2\times10^{-28}$) a sequence started from a real seed at $D=10$ follows a root with $\operatorname{Im}E_D=0$ exactly. It reaches 28 digits in $\operatorname{Re}E$ and then Newton fails at $D=32$. Started at $D=36$ from an accurate complex seed, the sequence converges to the resonance: 126 digits in Re and 99 in Im at $D=70$. At small $g$ one therefore needs $D$ large enough to resolve $|\operatorname{Im}E|$ and a seed that already knows roughly where the complex root is. The termination condition with complex $\beta$ is not a real function of $E$ and has no such trap. Newton from the real BW seed goes straight to $E^*$, down to $g=10^{-3}$.
4. The script uses $64+10D$ bits, and $64+16D$ for $\nu=2$. Its precision study (section 4) shows why: at $D=20$ the root loses about 5 digits to rounding for $\nu=0,1$, but about 40 digits for $\nu=2$. Precision therefore grows linearly with $D$, and each evaluation costs $O(D^3)$ operations at $O(D)$ bits. The continuation to $D=60$ at $g=0.05$ took 61 s. The termination condition reaches the same accuracy with $N\approx3000$ in well under a second.

Riccati–Padé and termination both use only Taylor data at $x=0$. Riccati–Padé needs no Gaussian parameter and no rotation, and its roots come out complex without being told the boundary condition. Why it selects the outgoing condition is, as far as I can tell, not understood. Fernández and García (2017) call convergence the main assumption of the method and verify it numerically. Proposition 1 does not apply, because $H_D$ is not a single Taylor coefficient of a solution. I have no explanation to offer, and it is the most interesting open question this study leaves.

### 6.3 Lateral Borel–Padé of the BW series

`borel_pade.jl`, written as an independent check, uses only the package. It takes 300 BW coefficients per level from `fill_Akl!` in BigFloat at 1024 bits. That costs 15 s per quartic level and 47 s for the cubic, whose series is in $G=g^2$. The steps are:

1. a Borel–Leroy transform $B(t)=\sum_kc_kt^k/(k+\nu)!$, so that the leading singularity is $(1-t/a)^{-1/2}$ at every level;
2. the conformal map $t=4aw/(1+w)^2$ of the cut plane onto the unit disk, with $a=1/3$ for the quartic and $a=2/15$ for the cubic;
3. a diagonal Padé approximant $[150/150]$ in $w$;
4. the Laplace integral along a ray above the cut, which gives $\operatorname{Im}E<0$.

The ray angle is the delicate part. The Padé approximants carry strings of spurious poles in the upper half plane, up to $\arg t\approx0.9$ for $\nu=0$ and $1.25$ for $\nu=2$. A ray below them picks up spurious terms of order $e^{-\operatorname{Re}t/G}$, about $10^{-11}$ at $g=0.1$ on the ray $\arg t=\pi/6$. At $\arg t=1.4$ the result no longer depends on the angle, the Leroy shift or the Padé order.

All 11 cases agree with the termination roots in every one of the 25 printed digits. The estimated accuracy ranges from about 23 digits for $\nu=2$ at $g=0.05$ to 90 digits in $\operatorname{Im}E$ for the cubic at $g=0.05$. The full run takes 8.5 minutes.

The large-order fits give $c_k\approx C\,a^{-k}\Gamma(k+\nu+\tfrac12)(1+d_1/k)$. For the quartic they give $C=-\sqrt{6/\pi^3}\,12^\nu/\nu!$ and $d_1=-(95+174\nu+102\nu^2)/72$ for $\nu=0,1,2$. For the cubic they give $C=-\sqrt{15/2}/\pi^{3/2}$ and $d_1=-169/120$. The $\nu=0$ values are the known ones (Bender & Wu 1973; JSZ 2010). Through the dispersion relation, $d_1$ corresponds to the width correction $c_1=3d_1$ for the quartic. That is the same polynomial the width fits of §7.2 produce, reached by an independent route.

This is category 4 without nonperturbative input. The BW series alone determines the resonance once one accepts the theorem that the lateral sum is the analytic continuation of §2.1. In return it needs hundreds of coefficients, the position $a$ of the Borel singularity for the conformal map, and an empirical choice of the integration ray. It is minutes against milliseconds for the termination condition, with less accuracy, and the accuracy drops with $g$ and $\nu$. As a cross-check it is valuable because it shares no code path with the boundary-value methods.

### 6.4 Continued fractions and minimal solutions

For even states, $b_m=a_{2m}$ satisfies a recursion of order three with three asymptotic solution types. They correspond to the directions $\pi/6$, $-\pi/6$ and $\pi/2$ in $x$, modulo $\pi$. A continued fraction or Miller backward recursion (Pincherle; Gautschi 1967) characterizes the minimal solution, the one with the smallest growth. The resonance is a different object: the solution from the origin with no component along the dominant solution. That is a single condition on the top of the dominance hierarchy, which forward recursion detects directly through $a_N/\beta_*(N)\to C_*(E)$. With $\beta=1$ the incoming and outgoing types have equal modulus, so no dominance-based method, forward or backward, can separate them. A complex $\beta$ turns "outgoing" into a dominance property.

### 6.5 Exact WKB

Exact WKB and the TBA-type approaches of Ito–Mariño–Shu (2019) and Emery–Mariño–Ronzani (2020) encode the resonance in Voros symbols and Stokes multipliers of the same equation. The coefficient $C_*(E)$ of Proposition 1 is, up to normalization, the Stokes or connection coefficient between the regular solution at $x=0$ and the subdominant solution of the escape sector. In that language asymptotic termination is a way to evaluate one connection coefficient from Taylor data alone. I did not implement exact WKB.

## 7. Numerical results

### 7.1 Ground state of $\tfrac12x^2-gx^4$

From `termination_convergence.jl`, 40 digits shown. All shown digits are converged, judged by doubling $N$ and the precision.

| $g$ | $\operatorname{Re}E_0$ | $\operatorname{Im}E_0$ | $-\operatorname{Im}E_0/\big[\sqrt{2/(\pi g)}\,e^{-1/(3g)}\big]$ |
|---|---|---|---|
| 0.1 | 0.3974406298208545735876495640001723801103 | $-4.470614753322468681312300475722380967669\times10^{-2}$ | 0.496678611684 |
| 0.05 | 0.4503364520460075124023608446051438791523 | $-3.346640437900065134635937540659120561475\times10^{-3}$ | 0.736971241811 |
| 0.02 | 0.4837256176184857699668643730453292895235 | $-2.982653680256496458392633127521469412604\times10^{-7}$ | 0.914995864517 |
| 0.01 | 0.4922138348826277004213624189761203227934 | $-2.554697444197313637909341780995230107641\times10^{-14}$ | 0.959140306847 |
| 0.005 | 0.4961816103234565999000840669506374365039 | $-1.232179746910598911543513545402838589526\times10^{-28}$ | 0.979906113106 |
| 0.002 | 0.4984893295205100146981417961370593834885 | $-7.337346420454490986096175833477624216835\times10^{-72}$ | 0.992036407454 |
| 0.001 | 0.4992473539425646121769929769708955856359 | $-4.319019855233705587517917780524152145051\times10^{-144}$ | 0.996030047675 |

The ratio tends to 1. A polynomial fit $1+c_1g+c_2g^2+c_3g^3$ through the four smallest couplings gives $c_1=-3.958330$ and $c_2=-11.516$. Jentschura, Surzhykov and Zinn-Justin (2010, Eq. 4.13, converted to this sign convention) give $c_1=-95/24=-3.958333$ and $c_2=-13259/1152=-11.510$. The asymptotic formula was used for validation only.

### 7.2 Excited states and the cubic

From `compare_complex_scaling.jl`, which compares with the complex-scaling solver ($M=400$, 384 bits). The recursion roots are tracked in $g$ from small coupling (`track`), because the optimally truncated BW series is a poor starting guess for $\nu=2$ at $g=0.1$ and sends Newton to the $\nu=0$ root.

| system | $g$ | $\nu$ | $E$ (recursion, 20 digits) | digits Re/Im vs CS |
|---|---|---|---|---|
| quartic | 0.1 | 1 | $1.0964518672723568702-0.33866056408950870749\,i$ | 57/57 |
| quartic | 0.1 | 2 | $1.7525897876425288035-0.96935272750872860154\,i$ | 57/56 |
| quartic | 0.05 | 1 | $1.2241670828262017550-0.076597530206492946624\,i$ | 72/71 |
| quartic | 0.05 | 2 | $1.8376278827963126705-0.37202343712920125609\,i$ | 71/71 |
| quartic | 0.02 | 1 | $1.4135513081974169104-4.4514822536394805499\times10^{-5}\,i$ | 97/94 |
| quartic | 0.02 | 2 | $2.2522413782216529270-2.3352139881788706041\times10^{-3}\,i$ | 96/93 |
| quartic | 0.01 | 1 | $1.4601410806559212968-8.9984091680614650185\times10^{-12}\,i$ | 114/103 |
| quartic | 0.01 | 2 | $2.3931675239632628177-1.4213130391957431003\times10^{-9}\,i$ | 114/105 |
| cubic | 0.1 | 0 | $0.48431599700411754302-8.0602095000667819351\times10^{-6}\,i$ | 102/97 |
| cubic | 0.1 | 1 | $1.3781115340396027466-3.1474207979413227528\times10^{-3}\,i$ | 100/98 |
| cubic | 0.07 | 0 | $0.49287036058645156439-1.1604199065465857994\times10^{-11}\,i$ | 110/99 |
| cubic | 0.05 | 0 | $0.49646642548815804929-7.5544348983589084079\times10^{-23}\,i$ | 114/94 |
| cubic | 0.05 | 1 | $1.4765982736021879551-2.1538863851128125225\times10^{-19}\,i$ | 114/95 |

For the cubic, $-\operatorname{Im}E_0/[e^{-2/(15g^2)}/(\sqrt\pi g)]$ is 0.882093, 0.945856 and 0.973014 at $g=0.1,0.07,0.05$. $(R-1)/g^2$ approaches $-169/16$ (JSZ 2010, Eq. 4.5): the leading correction $-169/16$ plus $-44507/512\,g^2$ gives $-10.78$ at $g=0.05$, against the measured $-10.8$. For excited quartic states I derived the one-bounce formula $\operatorname{Im}E_n\approx-\sqrt{2/(\pi g)}\,(4/g)^n e^{-1/(3g)}/n!$, for validation only. At $g=0.02$ the ratios are only 0.68 and 0.36 for $n=1,2$, but `experiments/excited_asymptotics.jl` shows that they tend to 1. At $g=1/4000$ they are 0.99614 and 0.99115. The slopes $(R-1)/g$ approach $-15.459$ and $-35.40$, consistent with $-(102n^2+174n+95)/24=-15.458,\ -35.458$, which also gives $-95/24$ at $n=0$. The large-order fit of the BW coefficients in §6.3 gives the same polynomial independently, through the dispersion relation. I did not find it in the literature, so it remains **[numerical]** for $n=1,2$.

### 7.3 Inverted sextic

$V=\tfrac12x^2-gx^6$, termination with $\beta=e^{-i\pi/4}$, which is the sector centre $\pi/8$. There is no reference solver for this case. The independent check is a Dirichlet condition on the ray $\arg x=\pi/8$ at $2.5$ times the outer turning point. A one-bounce formula I derived for validation, $\operatorname{Im}E_0\approx-\sqrt{2/\pi}\,(2g)^{-1/4}e^{-\pi/(4\sqrt{2g})}$, completes the check.

| $g$ | $E_0$ | $\lvert E_{\rm Dir}-E\rvert$ | ratio to bounce formula |
|---|---|---|---|
| 1/100 | $0.476023132652665393-7.012868891225\times10^{-3}\,i$ | $1.5\times10^{-22}$ | 0.853321 |
| 1/300 | $0.492855915359468085-1.779761893133\times10^{-4}\,i$ | $3.6\times10^{-29}$ | 0.959249 |
| 1/1000 | $0.498064334697949361-8.808777108208\times10^{-8}\,i$ | $1.0\times10^{-38}$ | 0.989302 |
| 1/3000 | $0.499368741803913158-3.047425456572\times10^{-13}\,i$ | $5.0\times10^{-50}$ | 0.996523 |

The window scan finds convergence for $\alpha\in(-90^\circ,0)$ as predicted. At $\alpha=-120^\circ$ the roots converge to $-\overline{E^*}$, the problem rotated by $\pi/2$, under which the inverted sextic maps to itself with $E\to-E$.

### 7.4 Comparison with published values

From `compare_published.jl`:

- Fernández & García (2017) give $V=x^2+\lambda x^4$, $\lambda=-0.1$, computed by Riccati–Padé with Hankel determinants up to $D=429$. In our convention this is $g=0.05$, $E=E_{\rm FG}/2$. Agreement: 121 digits in $\operatorname{Re}E$, 118 in $\operatorname{Im}E$, against 121 published digits.
- Fernández (2008), Table 3, gives $V=x^2-2\gamma^2x^4$, $\gamma=0.14$, so $g=0.0196$. Agreement with all published digits: 20 in Re, 19 in Im.

## 8. Efficiency and generality

| method | best accuracy observed | cost | working precision | global input | status |
|---|---|---|---|---|---|
| termination $a_N=0$, complex $\beta$ | 121/118 digits at $g=0.05$ ($N=8000$, about 1 s); 184 digits of $\operatorname{Im}E$ at $g=10^{-3}$ (0.09 s) | $O(Nd)$ per evaluation, $N\gtrsim1/g$; 4 to 8 Newton steps | $\log_2(E_R/\lvert\operatorname{Im}E\rvert)+q\log_210$ bits, independent of $N$ | Stokes sectors, so the phase of $\beta$ | selection rule with proof sketch, rate verified |
| Casoratian (no parity) | about 100 digits for the cubic ($N=1600$, 768 bits) | twice the termination | plus a loss growing like $N^{3/5}$ (55 digits at $N=1600$, $g=0.1$) | Stokes sectors and the $x^2$ part of the WKB exponent | as above, with the $\lvert\beta\rvert$ threshold |
| Dirichlet or Robin on rays | $10^{-153}$ at $g=0.02$ | $O(N)$ per evaluation with $N\propto R^2+\sqrt gR^3$ | as termination | sector directions only | proved for fixed $R$; WKB rate in $R$ |
| complex scaling, Hermite basis | 56 to 114 digits ($M=400$) | 0.05 to 2 s per eigenvalue: Float64 diagonalization plus banded BigFloat iteration | same rule | the $\theta$ window | established (Simon 1970) |
| Riccati–Padé | 111/110 digits at $D=60$, $g=0.05$ (61 s); 121 digits at $D\le429$ published | $O(D^3)$ per evaluation at $64+10D$ bits | grows linearly with $D$ | none | empirical; real-root trap at small $g$ |
| lateral Borel–Padé of the BW series | 23 to 90 digits | minutes: 300 coefficients (15 to 47 s per level) plus Padé and quadrature | 1024 bits (the conformal re-expansion cancels about 200 digits) | the Borel singularity $a$ and an empirical ray angle | relies on lateral summability theorems |

The termination condition is the fastest and most accurate method here, by orders of magnitude, for every case where its selection rule applies. Its weak points are potentials without parity whose subleading coefficients compete with the Gaussian (§4.3), and non-polynomial potentials, where the Taylor series at the origin has a finite radius. For both, the finite-radius ray conditions are the robust fallback.

## 9. Recommended package extension

The termination and Casoratian conditions fit the package in about 150 lines with no dependencies. I propose one function:

```julia
"""
    resonance(pot::Potential, ν::Int; N = 1000, β = default_beta(pot), E0 = nothing)

Complex energy E = E_R - iΓ/2 of the ν-th state of H = -½∂² + V(x) for a
potential that escapes to infinity. Solves the asymptotic termination condition
a_N(E) = 0 (even potentials, parity of ν) or the two-solution Casoratian
(otherwise) for ψ = exp(-β ω x²/2) Σ a_k x^k by Newton's method in
Complex{BigFloat} at the current precision. Starts from the optimally truncated
BW series unless E0 is given. Returns (E, err) with err = |E_N - E_{N÷2}|.
"""
```

- `default_beta(pot)` covers the cases analysed here. It returns $e^{-2i\pi/(d+2)}$ for even potentials whose leading coefficient is negative, $e^{-i\pi/(d+2)}$ for odd degree $d$, and $1$ for confining potentials. For a quartic with a cubic term it scales $|\beta|$ above the threshold of §4.3. For other potentials without parity it throws and asks for an explicit `β`, since §4.4 shows a Gaussian may not suffice there.
- The result type is `Complex{BigFloat}` regardless of `eltype(pot.vcoeffs)`. Exact `Rational` coefficients are recommended, because a `Float64` coupling such as `0.1` already moves $E_R$ in the 17th digit.
- The precision must be chosen by the user, following §3.5. The docstring should state the rule $\log_2(E_R/|\operatorname{Im}E|)+q\log_2 10$ bits.
- Root tracking in the coupling (`track`) is the reliable way to label excited states and is worth exposing as a documented recipe, not as API.

What should stay out of the core: the complex-scaling solver, Riccati–Padé and Borel–Padé (reference tools), the Dirichlet and Robin conditions (diagnostics), and all experiments. Two open design points remain: whether `resonance` should live in BenderWu.jl at all, given the package's identity as a perturbation-theory tool, and whether a `Float64` path is worth offering. My recommendation is to add it, with BigFloat only.

## 10. Feasibility, originality and publication value

Feasibility is settled for polynomial potentials. A short, dependency-free fixed-coupling recursion with an asymptotic termination condition computes resonance energies and widths to essentially arbitrary accuracy, for exponentially small widths, at negligible cost. It reuses the BW structure and the package's `Potential` type.

Originality needs care.

- Hill determinants are from 1971. Their failures and the dependence on the Gaussian parameter have a long literature (Hautot 1986; Tater 1987; Znojil 1991–1992; Killingbeck et al. 2019). That literature contains no convergence theory in terms of Stokes sectors that I could find.
- Killingbeck, J. Phys. A 40, 9017 (2007), "A Hill-series method for resonances", introduced a complex parameter in the exponential factor of the series to compute resonances. Fernández (2008) reports that this parameter had to be tuned for convergence, and that the treated example was the triple well $x^2-2g^2x^4+g^4x^6$. I could not read Killingbeck's full text, which is behind bot protection. Any novelty claim must be checked against it.
- Fernández & García (2013) identified $x=e^{i\pi/6}t$ as the optimal rotation for $-x^4$, using an oscillator basis.
- The Riccati–Padé method gives inverted-quartic resonances from Taylor coefficients to over 100 digits (Fernández 1995; Fernández & García 2017), with no free parameter but also with no proof.

As far as I can tell, the following are new:

1. the selection rule (Proposition 1), which explains which boundary-value problem a truncated recursion solves and turns the choice of the Gaussian phase from tuning into a derivation;
2. its consequences for the inverted quartic: the three-window phase diagram, including $-E_{\rm AHO}$, and the mechanism by which real $\beta$ fails, with Cauchy-distributed real roots on the scale $\Gamma/2$;
3. the quantitative convergence-rate prediction;
4. the conditions for potentials without parity, namely the $|\beta|$ threshold and the precision loss of the Casoratian;
5. the explicit link with BW: the coupling expansion of the resonance condition is the BW series for every admissible $\beta$.

Publication value is modest but real. A short paper in J. Phys. A or SciPost Physics Core is plausible if Proposition 1 is turned into a proof with uniform error bounds and the comparison with Killingbeck (2007) is done properly. Without a proof it is a solid computational note, and the most useful outcome is a practical resonance solver for the package.

## 11. Reproducing

Julia 1.11 or later (the environment uses `[sources]`). From the repository root:

```bash
julia --project=research/resonances -e 'using Pkg; Pkg.instantiate()'
julia --project=research/resonances research/resonances/test/runtests.jl
julia --project=research/resonances research/resonances/experiments/<script>.jl
```

| file | content |
|---|---|
| `Resonances.jl` | recursion, termination, Casoratian, Dirichlet, Robin, Newton, BW seed, tracking |
| `reference_complex_scaling.jl` | independent complex-scaling solver |
| `riccati_pade.jl` | Riccati–Padé prototype |
| `experiments/riccati_pade_checks.jl` | §6.2 |
| `borel_pade.jl` | lateral Borel–Padé of the BW series |
| `experiments/phase_diagram.jl` | §3.3 |
| `experiments/termination_convergence.jl` | §3.5, §3.6, §7.1 |
| `experiments/rate_theory.jl` | §3.4 |
| `experiments/boundary_conditions.jl` | §3.3, §4.1, §4.2 |
| `experiments/compare_complex_scaling.jl` | §7.2 |
| `experiments/generality.jl` | §4.3, §7.3 |
| `experiments/coupling_expansion.jl` | §5.3 |
| `experiments/compare_published.jl` | §7.4 |
| `experiments/excited_asymptotics.jl` | §7.2 |
| `results/*.txt` | saved outputs of the scripts above |
| `test/runtests.jl` | 12 focused tests, about 3 s |

## References

Bibliographic data were checked against Crossref, arXiv or publisher metadata during the literature search, except where noted.

- C. M. Bender, T. T. Wu, Phys. Rev. 184, 1231 (1969); Phys. Rev. D 7, 1620 (1973).
- T. Sulejmanpasic, M. Ünsal, arXiv:1608.08256 (2016).
- R. N. Biswas, K. Datta, R. P. Saxena, P. K. Srivastava, V. S. Varma, Phys. Rev. D 4, 3617 (1971); J. Math. Phys. 14, 1190 (1973).
- A. Hautot, Phys. Rev. D 33, 437 (1986).
- M. Tater, J. Phys. A 20, 2483 (1987); M. Tater, A. Turbiner, J. Phys. A 26, 697 (1993).
- M. Znojil, Phys. Lett. A 155, 83 (1991); J. Math. Phys. 33, 213 (1992).
- J. P. Killingbeck, J. Phys. A 40, 9017 (2007), doi:10.1088/1751-8113/40/30/023 (abstract only; full text not read).
- J. P. Killingbeck, G. Jolicard, A. Grosjean, J. Math. Chem. 57, 107 (2019).
- F. M. Fernández, Q. Ma, R. H. Tipping, Phys. Rev. A 39, 1605 (1989).
- F. M. Fernández, J. Phys. A 28, 4043 (1995).
- F. M. Fernández, J. Phys. A 41, 065202 (2008), arXiv:0711.2289.
- F. M. Fernández, J. Garcia, J. Phys. A 46, 195301 (2013), arXiv:1301.1676.
- F. M. Fernández, J. Garcia, Acta Polytechnica 57, 391 (2017), arXiv:1511.08799.
- R. Yaris, J. Bendler, R. A. Lovett, C. M. Bender, P. A. Fedders, Phys. Rev. A 18, 1816 (1978).
- G. Alvarez, Phys. Rev. A 37, 4079 (1988).
- U. D. Jentschura, A. Surzhykov, J. Zinn-Justin, Ann. Phys. 325, 1135 (2010).
- J. J. Loeffel, A. Martin, B. Simon, A. S. Wightman, Phys. Lett. B 30, 656 (1969).
- B. Simon, Ann. Phys. 58, 76 (1970).
- S. Graffi, V. Grecchi, B. Simon, Phys. Lett. B 32, 631 (1970).
- E. Caliceti, S. Graffi, M. Maioli, Commun. Math. Phys. 75, 51 (1980).
- Y. Sibuya, *Global Theory of a Second Order Linear Ordinary Differential Equation with a Polynomial Coefficient*, North-Holland (1975) (not checked against a catalogue).
- W. Gautschi, SIAM Rev. 9, 24 (1967).
- G. D. Birkhoff, W. J. Trjitzinsky, Acta Math. 60, 1 (1933).
- G. V. Dunne, M. Ünsal, Phys. Rev. D 89, 105009 (2014).
- K. Ito, M. Mariño, H. Shu, JHEP 01 (2019) 228.
- J. Emery, M. Mariño, M. Ronzani, JHEP 04 (2020) 150.
