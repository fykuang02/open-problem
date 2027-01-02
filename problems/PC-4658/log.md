# PC-4658 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:44+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004658/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:03+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Parsed the geometric initial projection, separated the independent Poisson volume scale by ordered contact insertion and compared Gaussian support functions with Brownian motion. Checked the nested projection covariance in four dimensions of the test family and added an infinite-volume termination argument.

Folena et al. study greedy jamming and finite-dimensional extrapolations. Kent-Dobias treats statistics of constrained spheres. Using Poisson Gamma-domain scaling as in Cowan, Quine and Zuyev, I bound the explored-to-final volume ratio along the initial VA path by a Gaussian maximum comparison. I found no earlier same-card solution in the checked issues.

## Verification

- 2027-01-02T08:49:44+08:00 · Study file modification time.
- 2027-01-02T08:50:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks the covariance order on deterministic seeded examples and integrates planar radial extents. The finite point clouds test geometry only.

**Scope.** The bound uses the geometric nested projection convention in the paper. It gives a liminf, leaving the true limiting mean, the dimension dependence of the shape factor, and the correction due to the later walk open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004658/) · [Folena et al.](https://arxiv.org/pdf/2410.05784) · [Cowan, Quine and Zuyev, decomposition of Gamma domains](https://doi.org/10.1239/aap/1046366099) · [Kent-Dobias](https://arxiv.org/abs/2510.12926)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
