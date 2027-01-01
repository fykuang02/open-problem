# PC-6529 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:18+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006529/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the cylinder and mixed-estimator discussion with cluster energy methods. Requiring the auxiliary block to have exact half filling causes a problem at a density jump. The solution uses two different minimizing charges, a column window of width 2L and a local swap, followed by a separate particle correction. I checked the resulting commutator and seam count.

Cluster bounds normally address unconstrained minimization or chemical-potential sectors. I use a moving charge filter on two copies and a fermionic swap to restore exact filling even across a possible density jump. This supplies an explicit error budget for comparing constrained estimates on periodic samples, separate from the cylinder calculations.

## Verification

- 2027-01-02T03:40:32+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks the filtered energy against the double commutator on two coherent spinful four-cycles and counts every triangular cut for L = 3 through 20. This tests parts of the proof and does not simulate constrained paths.

**Scope.** No convergence of the projected-trial CPMC process is assumed or proved. The intervals can be wide, and auxiliary charge-sector energies can be expensive. Neither the limiting bias nor its exponent is determined.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006529/) · [Triangular CPMC benchmark](https://arxiv.org/pdf/2603.14808#page=9) · [Carlson et al.](https://arxiv.org/pdf/cond-mat/9901029) · [Cluster bounds](https://arxiv.org/pdf/hep-lat/0405016#page=5) · [Anderson bounds](https://arxiv.org/pdf/2301.06142)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
