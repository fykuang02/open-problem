# PC-10459 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:35:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010459/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:22+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared friction-dependent ensemble counts and basin-volume work with information-based complexity. I split loss into hidden force and geometric terms, tested uniqueness by comparing two labels through the next geometry, and constructed equal one-step laws with persistent hidden forces to probe the need for a path bound.

Martiniani et al. count attraction basins, Yuan et al. probe friction-dependent Edwards ensembles, and Ai et al. test Adam–Gibbs. Drawing on Kurchan and Markov aggregation, I separate the hidden-force obstruction from geometric coarsening and bound disagreement between non-nested basin assignments at a common lag.

## Verification

- 2027-01-02T10:45:51+08:00 · Study file modification time.
- 2027-01-02T10:46:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy tests static force and torque balance and enumerates two stationary eight-state laws with equal positional one-step tables. It checks the stability and path bounds and the distinct step-25 return probabilities.

**Scope.** Finite-resolution operational proposal for stationary tapping. No experimental validation or proof of a timescale window, universal thermal equivalence or exact unseen support size. The predictive overlap bound needs a complete Markov state.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010459/) · [Martiniani et al.](https://arxiv.org/abs/1509.03964) · [Yuan et al.](https://arxiv.org/abs/2103.07869) · [Ai et al.](https://arxiv.org/abs/2409.04983) · [Kurchan](https://arxiv.org/abs/2406.15820) · [Geiger et al.](https://arxiv.org/abs/1304.6603)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
