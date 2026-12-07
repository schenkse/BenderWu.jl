# Certified multimodular energies

This note explains how `energy_coeffs` and `find_epoly` compute exact energies for rational potentials.
The implementation is in [`src/exact.jl`](../src/exact.jl).

## 1. Problem

The exact path runs the Bender-Wu recurrence in `Rational{BigInt}`.
Every operation allocates and normalizes by a gcd, although the numbers stay small: the largest $\varepsilon_l$ at $N = 150$ has about 1000 bits.
For $V = x^2/2 + x^3 + x^4$, `fill_Akl!` to $N = 150$ takes 1.7 s, and `find_epoly` at order 80 takes 10 s, because it runs the recurrence at 42 levels.

## 2. Method

Run the unchanged recurrence modulo many primes $p < 2^{57}$ in `UInt64`.
Sums of products accumulate in `UInt128`.
At order $l$ an accumulator sums at most $l + 1$ products below $2^{114}$, so orders up to $2^{14} - 2$ never wrap around; higher orders fall back to the rational path.
Each cell costs two reductions and one modular multiplication by the precomputed inverse of $2\omega(k-\nu)$.
The primes have the form $p = 2^{57} - c$ with $c < 2^{20}$, so a reduction folds the high bits back with $2^{57} \equiv c$ instead of dividing.
Primes are independent and run in parallel on all Julia threads.
For `find_epoly`, each prime samples $\varepsilon_l(\nu)$ at $\nu = 0, \dots, l/2+1$, then computes divided differences and the monomial coefficients modulo $p$.

Reduction modulo $p$ commutes with the recurrence whenever every divisor is a unit modulo $p$.
The solver skips any prime that divides the numerator or denominator of $\omega$ or the denominator of any coefficient.
All remaining divisors, namely $2$, $k - \nu$ and the interpolation nodes, are far below $2^{56}$.
For the primes it keeps, every intermediate value lies in $\mathbb{Z}_{(p)}$, so the residues are exact.

The question is how many primes are enough.

## 3. Why the stopping rule must be certified

A natural stopping rule reconstructs a rational from the residues and accepts it once a few further primes agree.
With a fixed sequence of primes, an input can be built against it.
With $Q$ the product of the first primes, `Potential([1//2, 0//1, (4Q+2)//3])` has $\varepsilon_2 = Q + 1/2$, which is $1/2$ modulo every prime in $Q$.
A prototype with that rule returned $1/2$.
Random primes make such failures unlikely, but only under assumptions on the input size.
The bound below removes the question.

## 4. Certificate from the Riccati equation

### 4.1 Setup

Write $u_m$ for `vcoeffs[m+1]`, the coefficient that enters at order $g^m$, and $t = 2\omega$.
The package Hamiltonian is

$$
H(g) = -\tfrac12 \partial_x^2 + \tfrac12 \omega^2 x^2 + U, \qquad U = \sum_{m \ge 1} g^m u_m x^{m+2}. \tag{1}
$$

With $\psi = e^{-\omega x^2/2} P$ and $E = \omega(\nu + \tfrac12) + \sum_{l \ge 1} \varepsilon_l g^l$, the Schrödinger equation becomes

$$
-\tfrac12 P'' + \omega x P' + U P = \Big(\omega\nu + \sum_{l \ge 1} \varepsilon_l g^l\Big) P. \tag{2}
$$

The Bender-Wu recurrence is the coefficient of $x^k$ in Eq. (2), with $P = \sum_l g^l P_l$, $P_l = \sum_k A_{k,l} x^k$, $P_0$ monic of degree $\nu$, and $A_{\nu,l} = 0$ for $l > 0$.
Set $r = P'/P = \sum_l g^l r_l$.
Dividing Eq. (2) by $-P/2$ gives the Riccati equation

$$
r' + r^2 - t x r = 2U - t\nu - 2 \sum_{l \ge 1} \varepsilon_l g^l. \tag{3}
$$

### 4.2 Laurent structure and residues

Each $r_l$ is a rational function of $x$, since $r = P_0'/P_0 + \partial_x \log(1 + S)$ with $S = \sum_{l \ge 1} g^l P_l / P_0$.
At a fixed order in $g$, $\log(1+S)$ is a finite sum of products of the $P_l/P_0$.
Each of these has a Laurent expansion at $x = \infty$ with finitely many positive powers.
Expand

$$
r_l = \sum_{j \ge 0} c_{l,j}\, x^{l+1-2j}, \qquad c_{l,-1} = 0. \tag{4}
$$

The form of Eq. (4) follows from two facts.

- **Parity.** $H$ is invariant under $(g, x) \to (-g, -x)$, so $(-1)^\nu P(-g, -x)$ satisfies Eq. (2) with energy $E(-g)$. It has the same normalization, because $P_0$ has the parity of $x^\nu$. The normalized solution and its energy are unique order by order, so $E(-g) = E(g)$ and $P(-g, -x) = (-1)^\nu P(g, x)$. Hence $r(-g, -x) = -r(g, x)$, and $r_l$ has the parity of $x^{l+1}$.
- **Leading power.** $r_0 = P_0'/P_0 = \nu/x + O(x^{-3})$. Suppose $r_a$ has leading power at most $x^{a+1}$ for all $a < l$, and $r_l$ has leading power $x^d$ with $d > l + 1$. The order-$g^l$ part of Eq. (3) contains $-t x r_l \sim x^{d+1}$. The other terms are $r_l'$ and $2 r_0 r_l$, both $O(x^{d-1})$; products $r_a r_b$ with $a, b \ge 1$, at most $x^{l+2}$; and $2 u_l x^{l+2}$. Nothing cancels $x^{d+1}$, a contradiction.

The residues are fixed exactly.
$P_0$ is monic of degree $\nu$, so $[x^{-1}]\, r_0 = \nu$.
For $l \ge 1$, $r_l$ is the coefficient of $g^l$ in $\partial_x \log(1+S)$, the derivative of a Laurent series, which has no $x^{-1}$ term.
The normalization of $P$ drops out of $r$. Hence

$$
c_{0,0} = 0, \qquad c_{0,1} = \nu, \qquad c_{l,(l+2)/2} = 0 \quad (l \ge 2 \text{ even}). \tag{5}
$$

For odd $l$, no power $x^{l+1-2j}$ equals $x^{-1}$, so there is no residue cell.

### 4.3 Recurrence

The coefficient of $x^{l+2-2j}$ in the order-$g^l$ part of Eq. (3), for $l \ge 1$ and $j \ge 0$, and for $l = 0$ and $j \ge 2$, gives

$$
t\, c_{l,j} = (l+3-2j)\, c_{l,j-1} + \sum_{a+b=l} \sum_{i+i'=j} c_{a,i} c_{b,i'} - 2u_l\, \delta_{j,0} + 2\varepsilon_l\, \delta_{j,(l+2)/2}. \tag{6}
$$

Because $c_{0,0} = 0$, the convolution never contains $c_{l,j}$ itself, so the right-hand side involves only cells with smaller $j$ at order $l$, or lower orders.
At the residue cell $j = (l+2)/2$ the left-hand side vanishes by Eq. (5), which determines the energy:

$$
2\varepsilon_l = -c_{l,l/2} - \sum_{a+b=l} \sum_{i+i'=(l+2)/2} c_{a,i} c_{b,i'}. \tag{7}
$$

This is logarithmic perturbation theory, see e.g. [JETP 52, 861 (1980)](https://jetp.ras.ru/cgi-bin/dn/e_052_05_0861.pdf).

### 4.4 Integrality

Let $D$ be the lcm of the denominators of all anharmonic coefficients, and $t = a/b$ in lowest terms.
Choose a positive integer $C$ such that

$$
w_l := 2 u_l\, C^l\, t^{l-2} \in \mathbb{Z} \quad \text{for all } l \ge 1. \tag{8}
$$

$C = D a b$ always works, because $C^l t^{l-2} = D^l a^{2l-2} b^2$ is an integer for $l \ge 1$.
For $t = 2$, $C = D$ suffices, because then $w_l = u_l D^l 2^{l-1}$.
The code uses these two choices and checks Eq. (8).
Rescale by the grade $m = l - 1 + j$:

$$
\tilde c_{l,j} = C^l\, t^{\,l-1+j}\, c_{l,j}. \tag{9}
$$

Multiplying Eq. (6) by $C^l t^{l-2+j}$ matches every power of $t$ and $C$, because grades of the two factors in the convolution add up to $m - 1$:

$$
\tilde c_{l,j} = (l+3-2j)\, \tilde c_{l,j-1} + \sum_{a+b=l} \sum_{i+i'=j} \tilde c_{a,i}\, \tilde c_{b,i'} - w_l\, \delta_{j,0}. \tag{10}
$$

Eq. (10) holds for every cell except two kinds.

- The seeds $\tilde c_{0,0} = 0$ and $\tilde c_{0,1} = \nu$.
- The residue cells $j = (l+2)/2$ for even $l \ge 2$, where $\tilde c_{l,j} = 0$. There, multiplying Eq. (7) by $C^l t^{(3l-2)/2}$ shows that $d_l \varepsilon_l$ equals minus the right-hand side of Eq. (10).

By induction every $\tilde c_{l,j}$ is an integer polynomial in $\nu$ of degree at most $j$. Therefore, for even $l \ge 2$,

$$
d_l\, \varepsilon_l \in \mathbb{Z}[\nu], \qquad d_l = 2\, C^l\, t^{(3l-2)/2}, \qquad \deg_\nu \le \tfrac{l}{2} + 1. \tag{11}
$$

The degree bound justifies the $l/2 + 2$ sample levels in `find_epoly`.
$d_l$ can be rational, but its denominator is a power of $b$, which is a unit modulo every prime the solver keeps.
Order $0$ is computed directly as $\omega(\nu + \tfrac12)$.
Odd orders, and orders that the order step of the potential excludes, are exact zeros: their residues vanish for every prime.

### 4.5 Size bound

Let $\|\cdot\|$ be $|\cdot|$ at a fixed level $\nu \ge 0$, or the $\ell_1$ norm of the monomial coefficients in $\nu$, with $\|\nu\|_1 = 1$.
Both are submultiplicative.
Restrict to the cells with $l \le N$ and $0 \le j \le J = \lfloor N/2 \rfloor + 1$.
This set contains every cell that Eq. (7) needs for $l \le N$, and it is closed under the dependencies of Eq. (10).
On it, for $j \ge 1$, $|l + 3 - 2j| \le \max(N + 1, 2J - 3) = N + 1 =: \Delta$.
For $j = 0$ the derivative term vanishes, because $c_{l,-1} = 0$.

Let $S_m$ be the sum of $\|\tilde c_{l,j}\|$ over the cells of grade $m$ in this set.
Sum the absolute values of the three terms of Eq. (10) over all target cells of grade $m$.

- The derivative terms come from distinct cells of grade $m - 1$ and contribute at most $\Delta S_{m-1}$.
- Each ordered pair of source cells, with grades $g + g' = m - 1$, enters the convolution of exactly one target cell. The convolution terms therefore contribute at most $\sum_{g+g'=m-1} S_g S_{g'}$.
- The only cell of grade $m$ with $j = 0$ is $l = m + 1$, which contributes $|w_{m+1}|$, set to $0$ for $m + 1 > N$.

The residue cells contribute zero to $S_m$, and the right-hand sides there obey the same estimate. Hence $S_m \le B_m$, and the right-hand side at every residue cell of grade $m$ is at most $B_m$, where

$$
B_0 = \|\nu\| + |w_1|, \qquad B_m = \Delta\, B_{m-1} + \sum_{g + g' = m-1} B_g B_{g'} + |w_{m+1}|. \tag{12}
$$

The residue cell of order $l$ has grade $3l/2$, so

$$
\| d_l\, \varepsilon_l \| \le B_{3l/2}. \tag{13}
$$

Once the product of the retained primes exceeds $2 B_{3N/2}$, the symmetric residue of $d_l \varepsilon_l$ equals the true integer, for every $l \le N$ because $B$ is nondecreasing.
For `find_epoly`, Eq. (13) bounds the $\ell_1$ norm, and hence every monomial coefficient, of the integer polynomial $d_l \varepsilon_l(\nu)$.
The solver scales the modular monomial coefficients by $d_l$ and applies the threshold to each coefficient.
Correctness rests on Eqs. (11) and (13) together.
No rational reconstruction is needed.

### 4.6 Checks

- **Random potentials.** 300 random rational potentials of degree 3–7 were tested, with odd terms, negative coefficients, $\omega \in \{1, 3/2, 2, 5/3, 4, 7\}$, $\nu \le 8$ and $N \le 24$. All 1995 checks of Eqs. (11) and (13) passed. The tightest case had 1.2 bits of slack. An independent review reproduced these checks and passed 689 polynomial checks for `find_epoly`.
- **Implementation.** On 150 further random potentials, `energy_coeffs` and `find_epoly` equal the `Rational{BigInt}` path exactly. The test suite covers every order step, $\omega \ne 1$, the input from Section 3, and primes that divide a denominator or $\omega$.

## 5. Performance

Apple M1 Pro, Julia 1.13.4, best of 5 runs after warm-up (the rational path at $N = 300$ and order 80: one run), $V = x^2/2 + x^3 + x^4$ unless stated otherwise.
Every result is identical to the `Rational{BigInt}` path.

| Quantity | `Rational{BigInt}` | 1 thread | 8 threads |
|---|---:|---:|---:|
| $\varepsilon_l$, quartic, $\nu = 0$, $N = 150$ | 350 ms | 9.3 ms | 3.3 ms |
| $\varepsilon_l$, $\nu = 0$, $N = 50$ | 27 ms | 0.68 ms | 0.45 ms |
| $\varepsilon_l$, $\nu = 0$, $N = 150$ | 1.65 s | 22 ms | 5.2 ms |
| $\varepsilon_l$, $\nu = 5$, $N = 150$ | 1.95 s | 25 ms | 5.4 ms |
| $\varepsilon_l$, $\nu = 0$, $N = 300$ | 23.5 s | 305 ms | 59 ms |
| `find_epoly`, order 40 | 490 ms | 5.1 ms | 1.1 ms |
| `find_epoly`, order 80 | 10.0 s | 99 ms | 15 ms |

At small orders the two paths take tens of microseconds each, so there is no fallback for small $N$.

## 6. Scope

The certificate covers $\varepsilon_l$ and the energy polynomial only.
`fill_Akl!`, `A_kl` and `ε_l` keep the rational path.
The full $A_{k,l}$ table has denominators with odd primes up to about $K$; for example $A_{0,3} = -35819/48$ at $\nu = 3$ for $V = x^2/2 + x^3$.
Denominator and magnitude bounds could be propagated through the recurrence, but whether they would be competitive is open.
