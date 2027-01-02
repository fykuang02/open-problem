# PC-15732 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:19+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015732/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:47+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the one-dimensional sweep with the vortex issue in triangular arrays. First cut the links that support cycles. Current balance then gives independent maps on the tree and a closed form for correlations. I bounded the cost of restoring the links by path stretch, checked the two winding directions and simulated both periodic geometries.

No matching same-card submission was found. Brakensiek et al. investigate an elongated chain using the extended Gross–Pitaevskii equation. Alaña et al. discuss triangular Josephson networks and vortices. Here I derive a solvable staged pulse and a two-dimensional winding and stiffness bound for both lattices with dissipative current balance.

## Verification

- 2027-01-02T09:40:31+08:00 · Study file modification time.
- 2027-01-02T09:48:53+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy propagates the exact pulse maps for 4096 initial phase configurations per size and geometry. It checks global order and switch-on energy against analytic expectations and counts trajectories sufficient for successful relaxation.

**Scope.** The controls are specified as link rates. A microscopic calibration from barrier height, damping and persistent coupling in a real dipolar gas, as well as verification in the continuum dynamics, remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015732/) · [Brakensiek et al.](https://arxiv.org/abs/2603.29203) · [Alaña et al.](https://arxiv.org/abs/2606.07266) · [Meier and Zwerger](https://arxiv.org/abs/cond-mat/9904147)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
