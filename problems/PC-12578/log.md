# PC-12578 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T02:28:09+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012578/) with an all-state GitHub issue search. No earlier accepted solution appeared in the catalogue snapshot for this problem.
- 2027-01-02T02:39:11+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the strong-coupling interpretation with droplet structure-factor diagnostics. I removed the apparent inverse-momentum loss by two integrations by parts, computed the trace on the mass-constrained space, then used Gaussian smoothing to justify an entropy estimate. I checked which angular and radial peak regimes the resulting bounds actually exclude.

The perturbative and functional flows address strong coupling by truncation, while droplet simulations identify morphology. I bound steady-state signatures directly using an inverse-Laplacian Lyapunov estimate that retains the active current, a Fisher information bound, and a mode identity. This excludes isotropic Ornstein–Zernike and Ising-power ring peaks at nonzero limiting radius.

## Verification

- 2027-01-02T02:37:13+08:00 · Study file modification time.
- 2027-01-02T02:42:08+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- In a 20-real-mode truncation, the script verifies the real drift trace by centered polynomial differentiation and the active-current identity by Fourier contraction. It checks saturation of the reciprocal identity in a stable Gaussian limit. These are algebra checks, not simulations of transition order.

**Scope.** The bounds apply at fixed physical ultraviolet cutoff. They do not exclude criticality with integrable spectra, vanishing peak radius, angular narrowing or a different order parameter, and do not establish a first-order transition.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012578/) · [Perturbative analysis](https://arxiv.org/abs/1809.10433) · [Functional flow](https://arxiv.org/abs/2508.12065) · [Stochastic droplets](https://doi.org/10.1103/8xvw-yyf8)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
