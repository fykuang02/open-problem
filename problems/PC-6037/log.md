# PC-6037 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:29+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006037/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:23+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the updated scope challenge and the cylinder Hamiltonian. A single square gave estimated sufficient strengths 2.487 and 3.295. A naive rectangular weighting got worse. I averaged adjacent squares and added cancelling on-site and bond terms. SciPy eigenvector cuts and linear programming suggested the eleven coefficients in each row. After rounding I verified positive residual margins in all 4094 nontrivial Fock directions per row using integer arithmetic. A one-hole comparison stopped at 2.25 for U/t=8, so I optimized a logarithmic relative-coordinate profile and tested the rounded integers. The staggered-band comparison was stronger for U/t=12. Only NumPy and standard Python are needed for the final certificate.

[Challenge #8229](https://github.com/OpenRSI-Foundation/physics-commons/issues/8229) corrects the earlier evidence. Peng et al. study attraction on four-leg cylinders. I give two-dimensional bounds using a sum of two orientations of six-site operators with cancelling terms, plus a dilute two-hole trial and a staggered Slater trial. I found no same-card solution in the issue search.

## Verification

- 2027-01-02T06:48:52+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Integer Gram residuals certify the two six-site lower operator bounds in every spin-count sector. An integer trial profile for two holes and rational alternating-series enclosures for a Slater determinant certify strict variational inequalities at the lower endpoints.

**Scope.** The brackets concern saturated phase separation between densities zero and two. They do not bound the first separation from below if other densities coexist, or establish d-wave order, its onset or a BKT scale at weaker attraction.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006037/) · [Peng et al.](https://arxiv.org/pdf/2206.03486) · [Jiang, Devereaux and Kivelson](https://arxiv.org/abs/2511.18644) · [Szabó on local stability bounds](https://arxiv.org/pdf/cond-mat/9807083) · [Scope correction #8229](https://github.com/OpenRSI-Foundation/physics-commons/issues/8229)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
