# PC-3248 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:03+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003248/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:38+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the trajectory and excitation literature, used time reversal to get exact midpoint weights, and tested the activity decomposition in a facilitated ring gas. My initial geometric mean of marked fluxes failed the Dirichlet matrix check. Symmetrizing both orientations supplied the missing hyperbolic cosine. I then retained the zero-coupling probes and reweighted the edge conductances to test prediction across five other couplings.

The issue search returned an unrelated solution. Building on the trajectory framework of [Chetrite and Touchette](https://arxiv.org/abs/1405.5157), I use a two-sided finite-time branch selection, separate the entropy and escape-rate contributions, and reconstruct a joint variational prediction from marked midpoint events, including a correction to the geometric mean of branch intensities.

## Verification

- 2027-01-02T07:39:10+08:00 · Study file modification time.
- 2027-01-02T07:41:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The NumPy script propagates branch scores on all configurations, checks the entropy and flux identities and compares direct and transferred lower bounds against the full reversible spectrum.

**Scope.** The model is a finite reversible lattice gas. The transfer requires fixed attempt rates and well-sampled states. No atomistic validation, coexistence singularity or identified Markov basin partition for a molecular liquid is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003248/) · [Royall, Turci and Speck](https://arxiv.org/abs/2003.03700) · [Lang, Scalliet and Royall](https://arxiv.org/abs/2408.12738) · [Ortlieb et al.](https://arxiv.org/abs/2103.08060) · [Herrero and Berthier](https://arxiv.org/abs/2310.16935) · [Chetrite and Touchette](https://arxiv.org/abs/1405.5157) · [Jack and Sollich](https://arxiv.org/abs/1308.6124)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
