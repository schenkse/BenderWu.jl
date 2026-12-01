# Primary literature and normalization audit

Checked on 2026-11-09. This note separates equations read in primary sources from our deductions. Couplings are denoted by $\lambda$ for $+\lambda x^4$ and $g>0$ for $-gx^4$.

## Closest sources

### Quartic reconstruction

[Gahramanov and Tezgin, arXiv:1512.08466](https://arxiv.org/pdf/1512.08466), section 4, uses $+\lambda x^4$. Equations 29 and 37 give

$$
\frac{1}{\Gamma(1/2-B)}=
\frac{1}{\sqrt{2\pi}}\left(\frac4\lambda\right)^B e^{-A},
\qquad E_B=3\lambda B+3\lambda^2 A_\lambda.
$$
Equation 31 fixes $A=-1/(3\lambda)+O(\lambda)$. Equations 34 and 36 express $E,A$ in $B,\lambda$; this change of variable matters when differentiating. The paper imports the quantization condition from Jentschura, Surzhykov and Zinn-Justin, *Annals of Physics* 325, 1135, 2010, its reference 15. It verifies the differential relation for cubic and quartic oscillators and reports failure of its unchanged form for higher degrees in section 5. Consequently, this identity is supplied global information in our reconstruction, rather than a consequence of the local BW recursion established here.

### Explicit fluctuations

[Gahramanov and Tezgin, arXiv:1608.08119v2](https://arxiv.org/pdf/1608.08119), section 3.2, uses the same signed coupling. Equation 3.19 supplies a useful independent polynomial check,

$$
F(B,\lambda)=1+
\left(\frac{17B^2}{4}+3B+\frac{67}{48}\right)\lambda+\cdots.
$$
Equation 3.20 gives the ground-state imaginary part with coefficients $95/24,-13259/1152,8956043/82944$ in successive powers of $\lambda$. In our positive $g$ convention all three coefficients are negative. Equations 3.21 and 3.22 provide excited-state comparisons. These are one-exponential-sector fluctuation expansions, not full resonance energies. The authors reproduce earlier quantization results using the perturbative/nonperturbative relation; a Julia implementation of that calculation is not a new reconstruction principle.

### Uniform oscillator index

[Dunne and Unsal, arXiv:1401.5202v2](https://arxiv.org/pdf/1401.5202), equations 10, 17 and 18, introduces
$\psi=D_\alpha(u/g)/\sqrt{u'}$, derives its nonlinear coordinate equation and solves it perturbatively. Its coupling convention differs from ours. Equation 39 retains the second exponential in the parabolic-cylinder asymptotics with coefficient proportional to $\sqrt{2\pi}/\Gamma(-\alpha)$. Section III imposes global boundary conditions, with the double-well quantization conditions in equations 42 and 46. Thus continuous index and coordinate recursion alone do not supply quantization. Their construction concerns degenerate minima; applying its framework to escape from the unstable quartic still requires the appropriate outgoing connection. Replacing a polynomial by a parabolic-cylinder function without deriving that connection does not bypass this step.

### Coefficient dominance and Hill truncation

[Znojil, arXiv:math-ph/0410009v1](https://arxiv.org/pdf/math-ph/0410009), sections 4.1-4.3, is close prior work. Equations 12-16 derive

$$
h_n^{(p)}\sim\frac{\lambda_p^n}{3^{n/3}\Gamma(1+n/3)}
\exp\!\left[\gamma_p n^{2/3}+O(n^{1/3})\right],
\quad
\lambda_p=e^{i(2p-1)\pi/6},\quad
\gamma_p=s\lambda_p^4-\beta\lambda_p/4.
$$
Here $s$ is its Gaussian parameter and $\beta$ a potential parameter. The threshold $s>|\beta|/(4\sqrt3)$ selects two dominant modes. Equations 21-24 associate their amplitudes $G_2,G_5$ with growing spatial solutions and relate them locally to $h_N,h_{N+1}$. Equation 11 imposes two-coefficient termination. This already covers Gaussian-dependent dominance and its connection to boundary conditions. Its hypotheses and PT-symmetric problem differ from our resonance problem. Neither its fixed-coupling large-index argument nor our earlier proof sketch establishes uniform small-$g$ control of an exponentially small width. Claims that the general selection mechanism is original should therefore be withdrawn.

### Original BW large-order analysis

[Bender and Wu, *Physical Review D* 7, 1620, 1973](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.7.1620), explicitly develops WKB and difference-equation analyses. The publisher abstract was accessible; its PDF returned 401. A [public OCR transcript of the original paper](https://www.scribd.com/document/635428052/PhysRevD-7-1620) allowed a structural comparison. Section VI, pages 1629 onward, starts with the nonlinear perturbative coefficient recursion, equation 6.3, linearizes it in section VI.A, and studies generating functions and their singular integral equation in VI.B-D. It derives large-order ground and first-excited asymptotics independently of the WKB derivation. Mathematical OCR is damaged, so no exact transcription of equation 6.3 is asserted here. Section V and the appendix discuss the loss of a subdominant contribution and factors of two on Stokes boundaries. A recurrence derivation of quartic large-order behavior has substantial precedent. The joint $gk$ analysis would need a precise equation-level comparison before any novelty claim.

### Geometric interpretation and access limits

[Basar, Dunne and Unsal, arXiv:1701.06572](https://arxiv.org/pdf/1701.06572), equation 1.6 and sections 3-5, formulates quantum-period relations using cycle normalizations and quantum Wronskians. This supports interpreting perturbative/nonperturbative relations as relations between global periods, rather than arbitrary identities for all polynomial potentials. No new period calculation is used here.

Killingbeck's [*A Hill-series method for resonances*](https://doi.org/10.1088/1751-8113/40/30/023), 2007, could not be read in full through the publisher or its PDF endpoint. Do not claim an equation-level comparison with it. The 2024 parametric genus-one extension was not needed because this investigation does not extend to asymmetric quartics.

## Independent sign and factor audit

Substitution $\lambda=-g$ gives $A_\lambda=-A_g$, hence

$$
E_B=-3gB-3g^2A_g.
$$
Writing $A=1/(3g)+C(B)+\sum_{m\ge1}a_m(B)g^m$ shows that the differential relation cannot determine $C(B)$. Choosing $C=0$ is a connection normalization; changing it multiplies the leading exponential amplitude by $e^{-C(B)}$. The coefficient $-3$ in the supplied relation itself fixes the leading action when its constant term is matched to $E_B=1+O(g)$.

Take the outgoing lower lip $\lambda=-g-i0$, so
$\log(4/\lambda)=\log(4/g)+i\pi$. Write
$B=\nu+1/2+\delta B$. The elementary pole expansion gives

$$
\frac1{\Gamma(-\nu-\delta B)}
=(-1)^{\nu+1}\nu!\,\delta B+O(\delta B^2).
$$
The phase of the right-hand side is $i(-1)^\nu$, and therefore

$$
\delta B=-\frac{i}{\nu!\sqrt{2\pi}}
\left(\frac4g\right)^{\nu+1/2}e^{-A}
+O(e^{-2/(3g)}\text{ times powers/logarithms}).
$$
At this order $\delta E=E_B\delta B$. For time dependence $e^{-iEt}$, the resulting total width is

$$
\Gamma_\nu^{(1)}=
2\sqrt{\frac2{\pi g}}\frac{(4/g)^\nu}{\nu!}
e^{-1/(3g)}
\left[E_B\exp\!\left(-\sum_{m\ge1}a_mg^m\right)\right]_{B=\nu+1/2}.
$$
The upper lip conjugates the answer. This normalized quantization condition already describes the symmetric oscillator with both escape directions; adding a second two-channel factor would be an error. Independently, the continuity equation gives $\Gamma N=j(R)-j(-R)=2j(R)$ for an even outgoing state. Thus $-\operatorname{Im}E=j(R)/N$, while $\Gamma=2j(R)/N$.

Substituting $B=\nu+1/2$, $\lambda=-g$ in the checked fluctuation polynomial gives
$f_1=-(102\nu^2+174\nu+95)/24$. All signs and the total-width factor of two in the handoff agree with these checks. This audit establishes consistency of the supplied reconstruction normalization. It does not derive that normalization from coefficient-mode conversion.
