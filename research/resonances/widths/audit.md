# Independent audit of the spatial first correction

The spatial calculation derives the ground-state prefactor and first correction formally, provided it uses the canonical simple-turning-point Airy normalization. Its algebra does not insert the known $-95/24$ coefficient. It does use a standard spatial WKB connection formula, so it does not complete the recurrence-only connection problem. No rigorous error estimate uniform to relative $o(g)$ in the width has been established.

## Algebra checked independently

Put $q=\sqrt g\,x$, $p_0=q\sqrt{1-2q^2}=qs$, $s=\sqrt{1-2q^2}$, and $\epsilon=gE$. For fixed $0<q<1/\sqrt2$, let

$$
K(q,\epsilon)=\int_q^{b(\epsilon)}
\sqrt{t^2-2t^4-2\epsilon}\,dt.
$$
Moving the turning point before expanding gives

$$
K=\frac{s^3}{6}-\epsilon\operatorname{atanh}s
-\frac{\epsilon^2}{2}I_3(s)+O(\epsilon^3),
\quad
I_3=-\frac2s+\frac{s}{1-s^2}+3\operatorname{atanh}s.
$$
Indeed,
$I_3'=2/[s^2(1-s^2)^2]$, which is the transformed integrand of the finite-part $\int_q^{1/\sqrt2}p_0^{-3}dt$. The primitive has no constant term in its Laurent expansion at $s=0$. The endpoint prescription is essential; naively Taylor expanding under the real integral without moving the endpoint would be invalid.

For the logarithmic WKB derivative, the transport integral uses

$$
T_1=-\frac{p_0''}{4p_0^2}+\frac{3p_0'^2}{8p_0^3},
\quad
H=\frac5{12s^3}-\frac38
\left[\frac{s}{1-s^2}+\operatorname{atanh}s\right].
$$
Direct differentiation gives
$H'=-5/(4s^4)-3/[4(1-s^2)^2]=T_1\,dq/ds$.
Again its finite endpoint constant is zero. Using $E=1/2-3g/4+O(g^2)$, the $g$ coefficient of
$-\tfrac12\log p+K/g-g\int_q^bT_1dt$ is

$$
\frac1{2s^2(1-s^2)}+\frac34\operatorname{atanh}s
-\frac18 I_3+H
=V(s)=\frac5{12s^3}+\frac1{2s^2}+\frac1{4s}
+\frac1{2(s+1)}.
$$
All inverse-hyperbolic terms cancel. In particular $V(1)=17/12$.

The independent origin-normalized Riccati expansion is
$\Psi'/\Psi=-p_0/g+S_0+gS_1+\cdots$, with

$$
S_0=\frac{1-p_0'}{2p_0},\qquad
S_1=\frac{S_0'+S_0^2-3/2}{2p_0}.
$$
It yields $\int_0^qS_0dt=\tfrac12\log[2/(s(1+s))]$ and
$\int_0^qS_1dt=V(s)-V(1)$. The second identity follows by substituting
$S_0=q(1+2s)/[s^2(1+s)]$ and $q^2=(1-s^2)/2$.
The logarithmic difference between the canonical turning-point solution and this origin-normalized solution is consequently

$$
\frac1{6g}-\frac14\log2+\frac{17}{12}g+O(g^2).
$$
Thus the outgoing amplitude in the scaled momentum convention is

$$
C=2^{1/4}e^{-1/(6g)}
\left[1-\frac{17}{12}g+O(g^2)\right].
$$
The inner polynomial $P_1=3x^2/4+x^4/4$ independently gives
$N_x=\int|\psi|^2dx=\sqrt\pi[1+9g/8+O(g^2)]$, using Gaussian moments. No width data enters these algebraic checks.

## Airy multiplier, sign and two escape directions

On the right of the outer turning point the outgoing wave has positive phase gradient. The local combination $\operatorname{Bi}+i\operatorname{Ai}$ has this sign. On the forbidden side its growing coefficient is one and its decaying coefficient is $i/2$, in the common WKB normalization. The coefficient of the outgoing oscillation equals the growing coefficient. The opposite sign conjugates the energy.

Here $C$ multiplies $p(q)^{-1/2}e^{i\int p(q)dq/g}$. Since $\partial_x=\sqrt g\,\partial_q$, the physical current is
$j_x=|C|^2/\sqrt g$. For the even state the two boundaries carry opposite outward currents, so continuity gives

$$
-\operatorname{Im}E=\frac{j_x}{N_x},\qquad
\Gamma=\frac{2j_x}{N_x}.
$$
Therefore the first relative correction to $-\operatorname{Im}E$ is
$-17/6-9/8=-95/24$. There is no additional escape-channel multiplier. Converting between the scaled and physical momentum conventions is required to recover $g^{-1/2}$.

## What the finite-part convention assumes

At a simple turning point, the formal transport primitives have half-integer local powers. Their singular terms match the Airy asymptotic expansion; retaining no free local constant defines the canonical Airy-normalized pair. This explains the zero finite parts above. It is target-independent connection information derived from the local Airy model, not a fitted quartic normalization. A full derivation must still show that this canonical pair matches the actual outgoing solution with the asserted higher-order accuracy. Citing the standard formal turning-point connection is sufficient for a labelled formal WKB result, but not for a theorem about the exponentially small width.

The precise missing control is a bound for the normalized outgoing/incoming connection coefficient and the origin solution after matching, uniform as $g\to0^+$. To justify the displayed correction analytically, its relative error must be $o(g)$, or $O(g^2)$ for the stronger stated remainder. A bound only on the real part of the energy does not suffice. Nor does this spatial derivation identify the incoming coefficient-space mode or derive its discrete Stokes multiplier through $gk=16/27$. Those remain separate unresolved steps.
