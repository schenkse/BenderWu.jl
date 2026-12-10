# AGENTS.md

## Project Overview

Julia implementation of the **Bender-Wu method** for perturbative energy levels and wave functions of one-dimensional quantum systems with polynomial potentials (reference: arXiv:1608.08256). The package has no dependencies.

- `src/BenderWu.jl` — all package code.
- `test/runtests.jl` — the test suite, including Aqua checks.
- `benchmark/` — manual comparison against the Mathematica package; see `benchmark/README.md`.
- `README.md` — user-facing conventions and examples. `CONTRIBUTING.md` — workflow, CI and releases.

## Key Abstractions

- **`Potential{T}`** — immutable polynomial potential; `vcoeffs[n]` is the coefficient of $x^{n+1}$, e.g. `Potential([0.5, 0.0, 1.0])` for $V = \frac{1}{2}x^2 + x^4$. The element type (`Float64`, `BigFloat` or exact `Rational{BigInt}`) sets the output type. Its docstring is the reference for validation, type normalization and `BigFloat` context binding.
- **`ν`** — quantum number (0-based level). **`l`** — Bender-Wu order, the power of $g$; odd energy orders vanish, odd wave-function orders need not.
- `fill_Akl!` is the iterative solver. `A_kl`, `ε_l`, `eigenstate_coeffs` and `energy_coeffs` allocate their own buffers and run the same solver; `find_epoly` returns the coefficients of ε_l as a polynomial in ν.

## Running and Testing

```bash
julia --project=. --threads=2 -e 'using Pkg; Pkg.test()'
```

## Conventions

### GitHub issues

* Check open and closed issues for duplicates before filing; link related issues.
* Keep each issue focused on one independently actionable outcome. Track broader design proposals separately from fixes.
* Use concise, conventional titles such as `fix: make solver buffers safe to reuse` or `perf: skip coefficients that vanish by symmetry`.
* Describe the concrete problem and its impact, then include a minimal runnable reproduction with actual and expected results. Record the affected commit, Julia version, and relevant numeric types and inputs.
* For performance findings, include measured timings, equivalent workloads, hardware, warm-up, and sampling method. Identify prototype results and indicative measurements as such, and include enough code to reproduce them.
* Define a clear, verifiable expected outcome. Separate confirmed behavior from proposed solutions and unresolved design choices.
* Link to relevant source using commit permalinks so the evidence remains readable after the code changes.

### Pull requests and releases

* Follow `CONTRIBUTING.md` for branches, pull requests, CI and releases.
* Open pull requests as drafts.
* Rebase onto the latest `main` only when explicitly authorized.

### Git commits

Use conventional commits: `<type>[optional scope]: <description>`

Examples:

* `feat: add CSV export`
* `fix(api): handle empty responses`
* `docs: update setup guide`
* `refactor(parser): simplify token handling`
* `test: cover invalid input`
* `chore: update dependencies`

Allowed types: `feat`, `fix`, `docs`, `refactor`, `test`, `perf`, `build`, `ci`, `style`, `chore`, `revert`.

Rules:

* Use imperative, lowercase descriptions.
* Do not end the subject with a period.
* Keep the subject concise, preferably under 72 characters.
* Make each commit one logical change.
* Use `!` for breaking changes: `feat(api)!: replace pagination`.
* Add a body when the reason or impact is not obvious.
* Do not commit, amend, rebase, squash, or force-push unless explicitly requested.
* Do not commit in plans. Plans stop at written-and-verified.
* Do not add `Co-authored-by` or other AI-attribution trailers unless explicitly required by the repository or requested by the user.
