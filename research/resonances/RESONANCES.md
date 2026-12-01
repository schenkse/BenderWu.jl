# Research task: Direct computation of metastable resonances using Bender–Wu recursion

You are working in my Julia package `BenderWu.jl`. Act as an independent research collaborator with expertise in theoretical physics, spectral theory, asymptotic analysis, and numerical scientific computing.

## Research objective

Investigate whether Bender–Wu recursion relations can be generalized to compute the **complex resonance energies of metastable quantum-mechanical potentials directly from outgoing-wave boundary conditions**, without requiring additional nonperturbative input from instantons, resurgence, Borel summation, or semiclassical tunneling calculations.

The fundamental question is:

**Can we replace or generalize the usual polynomial termination conditions in Bender–Wu recursion by appropriate resonance boundary conditions, obtaining both the real energy and exponentially small decay width from an algebraic recursion?**

The result should ideally retain the simplicity, efficiency, and systematic character of standard Bender–Wu calculations.

Do not assume that such a generalization is possible. Investigate the mathematical obstacles and distinguish genuine generalizations from established numerical methods.

## Workflow, Git branch, and subagents

**Git branch:** Perform all work on a dedicated branch named `research/resonances`.

- Inspect the current Git status before making changes.
- Create and switch to `research/resonances` if it does not already exist. If it exists, use it without overwriting existing work.
- Keep all research code, experiments, reports, and tests on this branch. Do not modify or merge into the main branch.
- Preserve unrelated local changes. Do not use destructive Git operations.
- Make logically organized commits documenting significant progress.

**Subagents and parallel research:** You are explicitly encouraged to use subagents or delegate tasks when doing so would improve efficiency or the quality of the investigation.

Potential independent workstreams include:

- Mathematical derivation of resonance boundary conditions and algebraic quantization conditions.
- Investigation of existing literature and related numerical methods.
- Implementation of fixed-coupling recursion and complex-scaled boundary conditions.
- Independent implementation of Riccati–Padé or another reference method for numerical validation.
- Numerical convergence analysis and assessment of mathematical limitations.

Delegate independent investigations in parallel when beneficial, but avoid unnecessary duplication. Ensure that subagents working concurrently do not make conflicting changes to the same files or Git worktree. Use separate worktrees if appropriate, while keeping all intended changes associated with the `research/resonances` branch.

Integrate and critically evaluate the findings of all subagents. Do not accept their derivations, numerical results, or novelty claims without verification.

**Autonomy:** Proceed independently through research, implementation, testing, and documentation. Use available computational resources and research tools as appropriate. Prioritize scientific correctness and reproducibility over speed. Do not stop merely because the first approach fails; investigate alternatives and document negative results.

## 1. Understand the existing package

First inspect the source code, documentation, examples, and tests of `BenderWu.jl`.

Determine:

- How the recursion relations are implemented and how energy and wavefunction coefficients are calculated.
- Which boundary conditions, normalization conventions, and polynomial termination rules are built into the implementation.
- Whether the current architecture supports complex energies, complex coordinates, and arbitrary-precision arithmetic.
- Which existing functions can be reused without significant modifications.

Do not invent package APIs. Work with the actual code.

Keep experimental implementations separate from the core package initially. Preserve existing functionality and tests.

## 2. Mathematical investigation

Use as the primary benchmark the metastable quartic oscillator

$$
H=-\frac12\frac{d^2}{dx^2}+\frac12x^2-gx^4,\qquad g>0.
$$
Its resonance energies satisfy

$$
E_n(g)=E_{n,R}(g)-\frac{i}{2}\Gamma_n(g).
$$
The ground-state width has the known leading asymptotic behavior

$$
\operatorname{Im}E_0(g)\sim
-\sqrt{\frac{2}{\pi g}}e^{-1/(3g)}.
$$
Use this expression **only for independent validation**, not as input to the proposed method.

Start from the exact Schrödinger equation and investigate the following approaches.

### A. Bender–Wu recursion with outgoing boundary conditions

Consider the wavefunction ansatz

$$
\psi(x)=e^{-x^2/2}\sum_{k=0}^{\infty}a_k(E,g)x^k.
$$
For the quartic potential, the exact coefficient recursion is

$$
a_{k+2}=
\frac{(2k+1-2E)a_k-2g\,a_{k-4}}
{(k+2)(k+1)},
$$
where negative-index coefficients vanish.

For even states, choose $a_0=1,\ a_1=0$.

Unlike conventional perturbative Bender–Wu recursion, leave $E$ as an unknown complex variable and do not impose polynomial termination.

Investigate whether the coefficients can be used to construct an explicit and numerically stable quantization condition implementing purely outgoing behavior at infinity.

In particular:

- Examine complex coordinate rotation $x=e^{i\theta}t$, with $\theta=\pi/6$ as a candidate for the negative quartic potential.
- Derive the Stokes sectors and the correct outgoing boundary conditions.
- Investigate finite-radius Dirichlet and asymptotic Robin conditions.
- Investigate Wronskian or Jost-function conditions that eliminate the incoming solution.
- Determine whether a quantization condition can be expressed directly through the recurrence coefficients, potentially as a determinant, continued fraction, or convergent sequence of algebraic equations.
- Establish whether and under what conditions these constructions converge to the physical resonance energies.

Pay special attention to the order of the limits: series truncation, large coordinate, and small coupling.

Do not assume that zeros of a truncated wavefunction automatically converge to resonances. Check for spurious roots and numerical instabilities.

### B. Direct generalization of the perturbative Bender–Wu method

Investigate whether the *original coupling-order Bender–Wu recursion* can accommodate a modified boundary condition producing an exponentially small imaginary energy.

Explain rigorously why ordinary power-series perturbation theory cannot determine contributions of order $e^{-1/(3g)}$ at any finite order.

Then investigate whether a generalized recurrence, alternative ansatz, different choice of boundary condition, or nonuniform limiting procedure can overcome this obstruction without supplying an independently calculated nonperturbative contribution.

Distinguish carefully between:

1. A genuine modification of the original perturbative recursion.
2. An exact fixed-coupling Taylor recursion.
3. A global spectral calculation using local series data.
4. A method requiring resurgence or transseries input.

This distinction is essential for judging the research significance.

### C. Related algebraic quantization methods

Investigate existing approaches, especially:

- Riccati–Padé and Hankel determinant methods for anharmonic resonances.
- Complex scaling and analytic continuation of eigenvalue problems.
- Taylor-series shooting and analytic continuation.
- Continued fractions and minimal-solution conditions.
- Exact WKB and spectral determinant constructions, where relevant.

Derive the relevant equations rather than merely describing the methods.

Determine whether their central ideas can be incorporated naturally into `BenderWu.jl`, and whether a genuinely useful extension of the package can be constructed.

Consult the original literature when possible. Be careful about novelty claims.

## 3. Implement numerical prototypes in Julia

Implement the most promising approaches using the existing package wherever practical.

Prefer simple, mathematically transparent implementations over elaborate frameworks.

Requirements:

- Support arbitrary precision using `BigFloat` and complex arithmetic.
- Use numerically stable evaluation or analytic continuation of the coefficient series.
- Avoid unnecessary dependencies.
- Include automated convergence tests.
- Track resonance roots as coupling, truncation order, precision, and boundary location change.

Start with the even ground-state resonance of the negative quartic oscillator.

Test representative couplings such as

$$
g=0.1,\quad 0.05,\quad 0.02,
$$
and attempt smaller couplings if numerically feasible.

Calculate

$$
\operatorname{Re}E_0(g),\qquad
\operatorname{Im}E_0(g),\qquad
\Gamma_0(g)=-2\operatorname{Im}E_0(g).
$$
Compare against independently computed reference results, using established numerical methods or verified published data.

For sufficiently small coupling, check whether

$$
\frac{-\operatorname{Im}E_0(g)}
{\sqrt{2/(\pi g)}e^{-1/(3g)}}
\longrightarrow 1.
$$
This asymptotic expression must not be used to determine the resonance energy.

If promising, extend the calculations to excited states and an asymmetric metastable potential.

## 4. Investigate efficiency and generality

Compare the approaches in terms of:

- Accuracy and convergence.
- Numerical stability at exponentially small widths.
- Required precision and computational cost.
- Dependence on global properties of the potential.
- Suitability for arbitrary polynomial or analytic potentials.
- Compatibility with the existing `BenderWu.jl` architecture.

Investigate whether local wavefunction coefficients alone, combined with a general algebraic quantization condition, could provide a broadly applicable resonance solver.

If the answer is negative, identify exactly what additional global information is mathematically necessary.

## 5. Deliverables

Produce the following within the repository:

**A. Research report (`research/resonances/report.md`)**

Include:

- Mathematical derivations.
- Boundary condition analysis.
- Investigated approaches and their limitations.
- Numerical results and convergence evidence.
- Comparison with established methods.
- Relevant literature references.
- An explicit assessment of feasibility, originality, and possible publication value.

Distinguish proven statements, numerical evidence, and conjectures.

**B. Working Julia prototypes (`research/resonances/`)**

Provide self-contained, reproducible examples with clearly documented parameters and tests. Reuse existing package functionality whenever possible.

**C. Recommended package extension**

If a useful method emerges, propose a minimal, coherent API that fits the package. Explain which parts should be integrated into `BenderWu.jl` and which should remain separate.

Do not modify the core package unnecessarily.

## Research standards

- Be mathematically precise. Derive important equations and check signs, factors, and boundary-condition conventions.
- Do not invent references, numerical results, or derivations.
- Actually run the Julia code and validate the results.
- Do not confuse perturbative energy coefficients with exact resonance energies.
- Do not claim that a method is novel merely because it is implemented using Bender–Wu-like recursions.
- Prioritize direct boundary-condition approaches over resurgent reconstruction.
- Investigate multiple plausible approaches, but devote most computational effort to the best candidates.
- If an approach fails, explain why and preserve useful negative results.
- Make a genuine attempt to obtain numerically converged complex energies rather than stopping at a theoretical proposal.

Work autonomously through the investigation and implementation. Make reasonable technical decisions without requesting approval for routine details.

**Ultimate goal:** Determine whether `BenderWu.jl` can be extended into a general tool for computing metastable resonance energies and decay widths directly from recursion relations and physical boundary conditions, and provide a working proof of concept if feasible.