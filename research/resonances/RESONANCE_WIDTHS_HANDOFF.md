# Investigation handoff: analytic decay widths from extended Bender-Wu recursions

## Objective and scope

Act as an independent research collaborator in asymptotic analysis, spectral theory, and numerical quantum mechanics. Investigate how to extend Bender-Wu recursions so that they determine exponentially small resonance widths analytically from the differential equation and outgoing boundary conditions.

The primary benchmark is

$$
H=-\frac12\partial_x^2+\frac12x^2-gx^4,\qquad g>0,
\qquad E_\nu=E_{\nu,R}-\frac i2\Gamma_\nu.
$$
The central research target is a derivation of the ground-state exponential, its power of coupling, its normalization, and its outgoing sign from a recurrence connection problem. Then derive fluctuation corrections. Producing more numerical resonance roots is useful validation, but does not answer this question.

The original request preferred avoiding separately supplied instanton, resurgence, Borel, or semiclassical input. Preserve that ambition in the primary investigation. Also investigate an established perturbative/nonperturbative reconstruction as a separately identified route. It provides a useful package extension and a comparison, even if it requires relaxing the original exclusion.

This document supplies fresh context and a research plan. Execute the investigation, including derivations, prototypes, checks, and a report. A negative result is acceptable if it identifies the precise obstruction after serious attempts. Do not stop at the observation that an ordinary power series cannot contain an exponential.

## Working rules

- Read the applicable `AGENTS.md` instructions before changes. Inspect Git status and the current branch. Keep this work on the existing research branch or a dedicated successor containing its research artifacts. Preserve unrelated changes.
- Treat this as a continuation of the existing research, with a new report and experiments. Keep the original report and recorded results available for comparison.
- Do not commit, amend, rebase, merge, push, or open a PR unless Sebastian separately requests it. The older task's request for progress commits does not apply to this handoff.
- Keep exploratory code outside `src/`. Package integration is a recommendation at the end, not part of this investigation.
- Prefer Julia and the existing package. If Python scratch environments help, create and manage them with `uv`. Do not use `python -m venv`, global `pip`, or global dependency installation.
- Check available tools and dependencies first. Ask before global installation, system changes, or background services.
- Work autonomously on routine research decisions. Keep concise progress notes with derivations, unresolved questions, and the next discriminating calculation.

For Python scratch work, a suitable pattern is:

```bash
uv venv /tmp/bw-widths-venv
uv pip install --python /tmp/bw-widths-venv/bin/python sympy mpmath
/tmp/bw-widths-venv/bin/python path/to/check.py
```

Use an available temporary location if that path is occupied. Preserve any scratch scripts needed to reproduce reported results under the research directory, with dependency and invocation instructions. Keep environments and downloads out of versioned artifacts.

## First read and existing assets

Read these in order:

1. `AGENTS.md` and `src/BenderWu.jl`, focusing on coefficient conventions, normalization, and precision context.
2. `research/resonances/RESONANCES.md`, the original task. Treat it as historical scientific context; the working rules above govern this continuation.
3. `research/resonances/report.md`, with the review qualifications below.
4. `research/resonances/Resonances.jl` and `research/resonances/test/runtests.jl`.
5. Relevant experiments and the independent `reference_complex_scaling.jl` solver. Consult `borel_pade.jl` and `riccati_pade.jl` when those comparisons become useful.

All core code is in `src/BenderWu.jl`. Existing APIs include `Potential`, `A_kl`, `ε_l`, `initialize_Akl_eps`, `fill_Akl!`, `find_epoly`, and `epoly_taylor_derivatives`. Inspect their actual definitions before use.

The package expands the scaled Hamiltonian

$$
H(\lambda)=-\tfrac12\partial_x^2+V(\lambda x)/\lambda^2.
$$
For `Potential([1//2, 0//1, -1//1])`, the physical negative-quartic coupling in this document is $g=\lambda^2$. Thus the coefficient of $g^m$ is at BW order $l=2m$. Keep the spatial index $k$, BW order $l$, physical order $m$, and level $\nu$ distinct throughout.

An existing baseline command is:

```bash
julia --project=research/resonances research/resonances/test/runtests.jl
```

Inspect the project environment if dependency setup is needed. Record the runtime and environment actually used.

## What the previous investigation established, and what needs qualification

The fixed-coupling Taylor/Hill prototype computes convincing quartic and cubic resonance energies. A review reran its 12 focused tests and published-value comparison. An additional independent check at $g=10^{-3}$, using 1200 bits, compared termination at $N=3000$ with complex scaling at basis size $M=800$. The imaginary parts agreed to about 129 relative digits. At $M=400$, that complex-scaling reference was inadequate for the same tiny width. Recheck configurations before adopting any reference.

The successful solver is an exact spatial recursion at fixed coupling. It is not an ordinary coupling-order BW recursion that develops a width at finite order.

The following review findings are important context, not a request for an unrelated cleanup project:

- `resonance(pot, ν)` uses the level only for parity and a seed. At quartic $g=0.1$, both $\nu=0$ and $\nu=2$ can return the ground resonance with Newton success. Use continuation or explicit state checks for excited states.
- The wrapper accepts parity termination for asymmetric potentials. Use the appropriate two-solution condition for the cubic.
- Newton success establishes a root of a truncated equation. At $g=10^{-3}$, default $N=400$ can return a positive imaginary part around $2.387\times10^{-47}$ even at 800 bits, while the physical answer is negative and around $10^{-144}$. Check truncation and precision separately.
- Gaussian selection depends on subleading potential terms. For $V=x^2/2+0.2x^4-0.01x^6$, $\beta=e^{-i\pi/4}$ converges to a different spectral problem. Increasing its magnitude, for example to $6$, recovers the physical root and agrees with finite-ray Dirichlet checks. A degree-only default is insufficient in general.
- The existing report's convergence proposition is a proof sketch. Its compact-energy uniform asymptotic bound has not been supplied. Fixed-coupling numerical convergence is not a proof of uniform small-coupling width asymptotics.
- The report missed close prior work by Znojil on coefficient dominance, Gaussian-dependent thresholds, and two-coefficient truncation. Reassess originality against it and the original BW difference-equation literature.
- Performance comparisons were not controlled at equivalent accuracy. Benchmark only when it helps assess the new method, with hardware, warm-up, sampling, and error targets recorded.
- The threaded Riccati-Pade experiments change `BigFloat` precision concurrently. On older supported Julia versions, including 1.11, this is unsafe. Check runtime semantics or serialize those jobs.

The correct elementary obstruction is that outgoing and incoming resonances of the same unstable Hamiltonian have the same real formal perturbative series. The coefficients do distinguish opposite signs of the quartic coupling.

## Scientific standard and input accounting

Maintain an explicit table for each route listing its inputs, derived quantities, fitted quantities, and validation quantities. In particular, account for the action, the power of $g$, the leading normalization, the branch/sign, and any Stokes or connection constants.

For the primary route, the permitted starting data are the Hamiltonian, origin regularity and normalization, and the physical outgoing condition. Derive asymptotic information from these. Established asymptotic tools are allowed; identify any point where an established connection formula supplies information instead of deriving it from the recurrence.

Keep these outcomes distinct:

1. A finite ordinary perturbative expansion.
2. An extended recursion with an undetermined exponentially small amplitude.
3. A recurrence connection calculation that determines that amplitude.
4. A reconstruction using an established resurgent or semiclassical relation.
5. A fixed-coupling numerical spectral calculation.

Classify claims as proved, formal derivation, numerical evidence, or conjecture. A fitted exponential or agreement with a known answer is evidence, not an analytic derivation. Make novelty claims only after comparing equations and hypotheses with the primary literature.

## Suggested delegation

Use subagents when they improve independent coverage. A useful initial split is:

- One mathematical agent derives the extended inner hierarchy and its normalization freedoms, and examines the continuous-index/uniform representation.
- One asymptotics agent studies the coefficient recurrence in the joint small-coupling and large-index limit, including mode conversion and discrete turning points.
- One literature agent checks the closest prior connection analyses and separates established reconstruction identities from possible new results.
- The lead agent builds the minimal symbolic and numerical checks, challenges the derivations, and integrates the result.

Adapt this split to available slots. Give each agent a specific question, equations, completion criterion, and disjoint output files. Require concise conclusions with derivations or source locations and explicit gaps. Do not merge incompatible normalizations silently. Have an independent agent audit the final prefactor and factor-of-two conventions.

## Investigation sequence

### 1. Establish conventions and a minimal baseline

Derive the exact Schrödinger and coefficient equations yourself. Fix time dependence as $e^{-iEt}$, so decay requires $\operatorname{Im}E<0$ and $\Gamma=-2\operatorname{Im}E$.

For the even ground state, normalize $\psi(0)=1$, $\psi'(0)=0$. With

$$
\psi=e^{-x^2/2}u,\qquad u=\sum_{k\ge0}a_kx^k,
$$
the exact equations are

$$
u''-2xu'+(2E-1+2gx^4)u=0,
$$
$$
(k+2)(k+1)a_{k+2}=(2k+1-2E)a_k-2g a_{k-4}.
$$
Negative-index coefficients vanish. For a general Gaussian $e^{-\beta x^2/2}$, the recurrence becomes

$$
(k+2)(k+1)a_{k+2}
=(2\beta k+\beta-2E)a_k-(\beta^2-1)a_{k-2}-2g a_{k-4}.
$$
On the positive real axis, outgoing behavior continues as a subdominant solution into $0<\arg x<\pi/3$. Verify the negative-side condition and parity relation. Keep gauge choice $\beta$ separate from the physical specification of the sectors.

Completion criterion: a conventions note and an independently checked low-order recurrence, plus a reproduced trustworthy ground-state reference at one moderate and one small coupling.

### 2. Derive the extended inner hierarchy and identify its freedom

Start with an independent bookkeeping parameter $\eta$, without fixing its dependence on $g$:

$$
E=E_{\mathrm{pert}}+\eta\,\mathcal E(g)+O(\eta^2),
\qquad
\psi=e^{-x^2/2}\left[P(x,g)+\eta Q(x,g)+O(\eta^2)\right].
$$
Write $E_{\mathrm{pert}}=\sum_{m\ge0}e_mg^m$, with $e_0=1/2$, $P=\sum_{m\ge0}g^mP_m$, $Q=\sum_{m\ge0}g^mQ_m$, and $\mathcal E=\sum_{m\ge0}\mathcal E_mg^m$. For the ground state use $P_0=1$, $P_m(0)=0$ for $m>0$, and $Q_m(0)=Q_m'(0)=0$.

With $L=\partial_x^2-2x\partial_x$, a starting hierarchy is

$$
LQ_m=-2x^4Q_{m-1}
-2\sum_{j=1}^{m}e_jQ_{m-j}
-2\sum_{j=0}^{m}\mathcal E_jP_{m-j},
\qquad Q_{-1}=0.
$$
Check this independently before using it. At leading order,

$$
Q_0''-2xQ_0'=-2\mathcal E_0,
\qquad
Q_0'=-2\mathcal E_0e^{x^2}\int_0^x e^{-t^2}\,dt,
$$
and on the positive real axis

$$
Q_0\sim-\frac{\sqrt\pi\,\mathcal E_0}{2x}e^{x^2}.
$$
Its Taylor coefficients obey

$$
(k+2)(k+1)q_{k+2}-2kq_k=-2\mathcal E_0\delta_{k0}.
$$
Investigate which basis makes higher $Q_m$ manageable. Possibilities include integral representations, Gaussian/error-function terms, or a continuous oscillator-index representation. Retain logarithmic and subleading pieces when matching requires them.

The linear hierarchy alone is energy sensitivity of the origin-normalized regular solution. An arbitrary factor $\eta(g)$ cancels out of the local equations because the Schrödinger equation contains no coupling derivative. Show this explicitly. It cannot determine the action or amplitude without a connection condition.

Document the freedom to redistribute factors between $\eta$, $\mathcal E$, $Q$, and the normalization of the outgoing basis. Initially, $E_{\mathrm{pert}}$ is formal. If a later calculation evaluates a function at it, define an actual reference energy or a summation prescription and track the resulting exponentially small convention dependence.

Completion criterion: an explicit reusable recursion, several checked orders, a clear description of its free constants, and the precise boundary quantity that must fix them. Explain why polynomial support eliminates the desired correction. Do not extrapolate the fixed-$x$ expansion directly to the barrier scale.

### 3. Analyze the recurrence uniformly through the transition

This is the primary analytical workstream. Derive a connection relation between the harmonic coefficient regime and the large-index modes that distinguish outgoing from incoming behavior.

The heuristic saddle radius $r_k\sim(k/\sqrt{2g})^{1/3}$ reaches the barrier scale $g^{-1/2}$ around $k\sim1/g$. This motivates the scaling; it is not a uniform derivation. Revisit the recurrence with all terms that survive in that limit.

A candidate starting calculation is to set

$$
\kappa=gk,\qquad c_k=g^{-k/2}a_k.
$$
The general-Gaussian recurrence then reads

$$
g^2(k+2)(k+1)c_{k+2}
=g(2\beta k+\beta-2E)c_k
-(\beta^2-1)c_{k-2}-2c_{k-4}.
$$
For a formal exponential mode $c_k\sim\exp[\Phi(\kappa)/g]$, setting $z=\exp[2\Phi'(\kappa)]$ suggests the leading characteristic equation

$$
\kappa^2z^3-2\beta\kappa z^2+(\beta^2-1)z+2=0.
$$
For $\beta=1$, the candidate nonzero-$\kappa$ coalescence is $\kappa=16/27$, $z=9/4$. These are starting calculations to verify and interpret, not established physical matching data. Parity reduces the sequence to one with step two; carry that convention consistently through actions and transport equations.

Tasks:

1. Verify the scaling and characteristic equation. Identify all relevant branches and their behavior as $\kappa\to0$, through coalescences, and toward the quartic-dominated regime.
2. Derive transport equations, including energy dependence. It may enter below leading exponential order and control the quantization condition.
3. Determine the local uniform model near mode coalescence and how it connects normalized solutions. Derive how the spatial outgoing sectors select analytic continuation and branch choices in the $\kappa$-plane. Choosing an Airy branch by agreement with the desired sign would silently insert the missing connection information. Derive the applicable connection constant, or state exactly which external theorem supplies it.
4. Match to the regular origin solution and identify the coefficient mode corresponding to the physical incoming wave. Formulate its vanishing as a quantization condition.
5. Extract an energy displacement and separate its action, coupling power, normalization, and sign. Track the two escape channels so a factor of two is neither omitted nor counted twice.
6. Check invariance under allowed Gaussian changes, basis rescaling, and matching location. A physical width must not depend on those conventions.
7. State error estimates in a form that can justify an exponentially small width. A remainder small compared with $E_R$ is insufficient. If rigorous uniform control is unavailable, distinguish the formal derivation and numerical support from a theorem.

Explore at least one independent connection construction if the first stalls. Suitable alternatives include recurrence transfer matrices with normalized modes, contour-integral representations of the coefficients, or a continuous-index formulation with parabolic-cylinder functions. Compare the resulting connection data, not only the final energies.

Completion criterion: a derived connection formula with its domain and error status, or a documented failure identifying the unresolved step after concrete attempts. A fixed-$g$, large-$N$ convergence argument alone does not meet this criterion.

### 4. Investigate a continuous-index or uniform representation

Ordinary BW uses integer-index oscillator states. Investigate a representation that retains both solutions while allowing a small complex index displacement

$$
B=\nu+\tfrac12+\delta B,
\qquad
\delta E=\partial_BE\,\delta B+O(\delta B^2).
$$
Parabolic-cylinder functions are a natural candidate. Derive the transformed equation and its recursive coordinate/amplitude corrections rather than assuming that simply replacing a Hermite polynomial suffices. Determine which data ordinary BW already fixes, and which data outgoing matching must add.

Use the scaled coordinate $q=\sqrt g\,x$ as an independent check:

$$
-\frac{g^2}{2}\Psi''(q)
+\left(\frac{q^2}{2}-q^4\right)\Psi(q)=gE\Psi(q).
$$
This exposes the inner scale $q\sim\sqrt g$, barrier scale $q\sim1$, and turning-point connection. If the derivation becomes uniform WKB in another notation, identify that honestly. Such a derivation can still clarify and automate an extended BW scheme, but it has not removed the global connection problem.

Completion criterion: an explicit equivalence or distinction between this construction and the coefficient-space analysis, including the normalization and outgoing prescription. A description of special functions without a quantization relation is insufficient.

### 5. Build the known reconstruction as a separate algebraic comparison

For the unstable quartic, let

$$
E(B,g)=B+\sum_{m\ge1}e_m(B)g^m.
$$
The conventional perturbative/nonperturbative relation is

$$
\partial_BE=-3gB-3g^2\partial_g\mathcal A,
\qquad
\mathcal A=\frac1{3g}+\sum_{m\ge1}a_m(B)g^m,
$$
which gives

$$
a_m(B)=-\frac{e_{m+1}'(B)}{3m}.
$$
Verify signs against a source using $+\lambda x^4$, with $\lambda=-g$. The differential relation leaves a $B$-dependent integration constant. The stated convention fixes it through the standard connection normalization; it is not fixed by the coefficient differentiation alone.

The leading exponential sector of the width is

$$
\Gamma_\nu^{(1)}(g)
=2\sqrt{\frac2{\pi g}}\frac{(4/g)^\nu}{\nu!}
e^{-1/(3g)}F_\nu(g),
$$
$$
F_\nu(g)=\left.
\partial_BE(B,g)\exp\left[-\sum_{m\ge1}a_m(B)g^m\right]
\right|_{B=\nu+1/2}.
$$
For $h=\exp[-\sum_{m\ge1}a_mg^m]=\sum_{m\ge0}h_mg^m$, use

$$
h_0=1,\qquad
h_m=-\frac1m\sum_{j=1}^m j a_jh_{m-j},
\qquad
f_m=\sum_{j=0}^m e_j'(B)h_{m-j},\quad e_0(B)=B.
$$
Use exact arithmetic for these identities. At the ground-state index, useful checks are

$$
e_1'=-\tfrac32,\quad e_2'=-\tfrac{59}{8},\quad
e_3'=-\tfrac{1041}{16},\quad
a_1=\tfrac{59}{24},\quad a_2=\tfrac{347}{32}.
$$
Assess the truncation and asymptotic status of $F$. Label this as the leading exponential sector, with further exponential sectors treated separately. Computing its fluctuation coefficients does not by itself compute the full resonance energy.

Also examine whether large-order energy coefficients can determine action and normalization without inserting their known values. Under the relevant dispersion assumptions, a single leading contribution

$$
-\operatorname{Im}E\sim Cg^{-b}e^{-A/g}
\left(1+\sum_{j\ge1}d_jg^j\right)
$$
corresponds to

$$
e_m\sim-\frac C\pi A^{-m-b}\Gamma(m+b)
\left[1+\sum_{j\ge1}d_jA^j
\frac{\Gamma(m+b-j)}{\Gamma(m+b)}\right].
$$
Derive this with the correct sign and cut convention before use. Distinguish analytic asymptotics of the BW recurrence from fits to a finite coefficient list. State how competing saddles, other singularities, and normalization ambiguities affect extraction.

Completion criterion: a small exact-arithmetic prototype generating several checked fluctuation orders, a comparison to independent resonance data, and a precise account of which connection information was supplied. This route is a useful result even if the primary connection derivation remains incomplete, but is not a substitute for attempting it.

### 6. Validate the analytical claims with discriminating experiments

Keep experiments tied to specific equations or assumptions. Use $g=0.1,0.05,0.02$ for moderate-coupling checks and a sequence such as $0.01,0.005,0.002,0.001$ for asymptotics when feasible.

Required checks:

- Verify symbolic identities with exact rational arithmetic and direct substitution into the defining equations. Independently check any new recurrence before long numerical runs.
- Plot or tabulate normalized coefficient modes against the proposed uniform asymptotic formula across $\kappa=gk$, including the transition. Test predicted transport factors and mode conversion, not just logarithmic slopes.
- Change coupling, matching location, Gaussian gauge, truncation, and precision independently where relevant. Rebuild precision-bound inputs in the target context.
- Resolve the imaginary part componentwise and record $\Gamma=-2\operatorname{Im}E$. Certify state identity for excited-state checks.
- Use existing termination, finite-ray conditions, and independent complex scaling as appropriate. Increase the reference basis until the width itself stabilizes. A known answer used as a Newton seed does not invalidate an independent spectral check, but is not an independent root-discovery test.
- Compare residuals after subtracting derived asymptotic terms. Show the predicted power or exponential order of the remainder, rather than only improving apparent digits.
- Use the opposite outgoing prescription as a sign/conjugation check.

Keep computational work proportional to the uncertainty being resolved. Hundreds of extra digits are unnecessary if the unresolved issue is an analytical normalization constant.

## Validation targets and provenance boundary

The following are known comparison targets, not unexplained inputs to the primary derivation:

$$
-\operatorname{Im}E_0(g)\sim
\sqrt{\frac2{\pi g}}e^{-1/(3g)}
\left[1-\frac{95}{24}g-\frac{13259}{1152}g^2+\cdots\right].
$$
At excited level $\nu$, the first fluctuation correction is

$$
f_1(\nu)=-\frac{102\nu^2+174\nu+95}{24}.
$$
Existing numerical references include

| $g$ | $\operatorname{Re}E_0$ | $\operatorname{Im}E_0$ |
|---|---|---|
| 0.1 | 0.39744062982085457359 | -0.044706147533224686813 |
| 0.05 | 0.45033645204600751240 | -0.0033466404379000651346 |
| 0.02 | 0.48372561761848576997 | $-2.9826536802564964584\times10^{-7}$ |
| 0.001 | 0.49924735394256461218 | $-4.3190198552337055875\times10^{-144}$ |

For example, setting an action to $1/3$ in a conformal map, factoring out the known prefactor before fitting, or invoking the normalized quartic connection formula must appear as supplied information in the input table. Deriving the same numbers from a normalized recurrence connection is a different result.

## Literature to check

Read the closest primary sources and compare their actual equations. Verify versions, conventions, and access limitations. Follow their references when they point to a more direct predecessor.

- Bender and Wu, *Anharmonic Oscillator. II. A Study of Perturbation Theory in Large Order*, Phys. Rev. D 7, 1620. Difference-equation methods are directly relevant: <https://doi.org/10.1103/PhysRevD.7.1620>.
- Znojil, *The method of Hill determinants in PT-symmetric quantum mechanics*. In particular, coefficient modes, dominance thresholds, and two-coefficient truncation in sections 4.1-4.3: <https://arxiv.org/abs/math-ph/0410009>.
- Killingbeck, *A Hill-series method for resonances*, J. Phys. A 40, 9017. The preceding agents did not obtain its full text: <https://doi.org/10.1088/1751-8113/40/30/023>.
- Dunne and Ünsal, *Uniform WKB, Multi-instantons, and Resurgent Trans-Series*: <https://arxiv.org/abs/1401.5202>.
- Gahramanov and Tezgin, *Remark on the Dunne-Unsal relation in exact semi-classics*. Quartic formulas and higher-degree limitations: <https://arxiv.org/abs/1512.08466>.
- Gahramanov and Tezgin, *A resurgence analysis for cubic and quartic anharmonic potentials*. Explicit width fluctuations: <https://arxiv.org/abs/1608.08119>.
- Basar, Dunne, and Ünsal, *Quantum geometry of resurgent perturbative/nonperturbative relations*: <https://doi.org/10.1007/JHEP05(2017)087>.
- *Unified genus-1 potential and a parametric perturbative/nonperturbative relation*. Consult if exploring asymmetric quartics or parameter deformations: <https://doi.org/10.1103/PhysRevD.110.125001>.

For each central claimed result, record the closest prior equation, what is being reproduced, and what remains different. Do not infer novelty from different notation or implementation language.

## Deliverables and completion

Place new artifacts under `research/resonances/widths/`, or another clearly documented research subdirectory if a better organization emerges. Produce:

1. A self-contained report with the question, conventions, derivations, input accounting, connections to the literature, numerical evidence, failed routes, and a qualified verdict. Identify the exact unresolved lemma if the connection argument is incomplete.
2. Minimal Julia prototypes and focused symbolic or numerical checks. Include any necessary Python scratch checks with `uv` setup instructions. Save commands, parameters, runtime versions, and concise outputs needed to reproduce the reported claims.
3. A comparison of the direct connection route, the established reconstruction route, and the previous fixed-coupling solver. Discuss what each actually determines and which global data it needs.
4. A minimal package-extension recommendation based on the final evidence. Keep production API work separate. Explain whether the useful object is a width fluctuation series, a connection coefficient, an extended wavefunction representation, or a numerical resonance solver.

The strongest outcome is a recurrence-based derivation of the ground-quartic action, coupling power, prefactor, outgoing sign, and at least the first correction, with controlled or explicitly qualified errors. Establish that before extending to excited states, cubic escape, asymmetric quartics, or higher-degree potentials.

A defensible partial or negative outcome must still include the verified inner hierarchy, the known algebraic reconstruction, concrete attempts at the uniform connection problem, and an exact explanation of what prevented the primary derivation. Separate an obstruction of the proposed ansatz from an impossibility theorem about all extensions.

The final assessment should answer whether extended BW relations determine decay widths analytically, what additional global information remains necessary, whether it was derived or supplied, and which part is genuinely new. An agent handoff or an additional list of possible methods alone is not completion of the investigation.
