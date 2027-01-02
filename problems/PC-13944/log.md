# PC-13944 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:48+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013944/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:04+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the circular kernel and the earlier submission, including the reason for its rejection. I profiled the static weights over odd harmonics before taking a large curvature limit. I rescaled the acoustic frequency and subtracted the full frequency profile as a rank-one kernel. I checked the log correction with a polar integral and quadrature, and applied the same subtraction to the surface spinor after retaining both overlap phases.

[Yixiong Chen, #7781](https://github.com/OpenRSI-Foundation/physics-commons/issues/7781) discusses the geometric spinor and computes finite-grid temperatures. I use the spinor, with none of the density rankings disputed in the [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/7781#issuecomment-8137456130). I extend the circular analysis of Chou et al. by taking the odd harmonic and frequency limits jointly, and analyzing the nonlinear dependence of the form factor on layer count and radius.

## Verification

- 2027-01-02T08:39:55+08:00 · Study file modification time.
- 2027-01-02T08:50:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy tests angular projections and moving peaks, integrates the dynamical log correction and checks finite Ritz lower tests for the rescaled operator. The numerical calculation does not use a fitted chemical potential or predict an experimental temperature.

**Scope.** The acoustic model assumes a circular pocket and omits normal-state renormalization. The true accessible set of stable quarter metals, layer-dependent coupling, band hybridization and realistic optimized trend remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013944/) · [Chou et al.](https://arxiv.org/pdf/2512.23790) · [Chen, manuscript](https://github.com/Schuture/physics-commons-solutions/blob/8c32a340bec59fbf05424557739c7d3a8f0190b5/swarm/PC-013944/solution.md) · [Surface quantum geometry](https://arxiv.org/pdf/2504.03617) · [Hua et al.](https://arxiv.org/abs/2607.06520)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
