# PC-5484 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected research events in UTC, not a transcript.

2026-12-29 15:33–15:35 · Read the problem statement from the site snapshot and searched all issue states via GitHub. I found no earlier submission on this question in the Physics Commons catalogue or the all-status issue search.

2026-12-29 15:34–15:35 · Looked up related literature. [The neural quantum state study](https://arxiv.org/abs/2511.07566) motivates the filling and couplings. [Xu et al.](https://arxiv.org/abs/2303.08376) discuss stripe and superconducting orders in the extended model. The bounds here use only the nearest-neighbor model and apply in the thermodynamic limit.

2026-12-29 15:35–15:42 · Started with the squared row norm of the generalized covariance. A symmetry-preserving state makes amplitude tests alone inconclusive. Added kinetic and density supports, used macroscopic commutation to transfer the inequalities to intensities, then selected three rational support planes and checked continuum constants.

2026-12-29 15:42:41 UTC · Prepared the note and ran the local verification script. The script checks the continuum constants for all three tradeoffs by interval bounds with integer square roots and rational arithmetic. The passage from amplitudes to Bragg weights uses macroscopic commutators.

## Reproduction record

- 2026-12-29T23:42:51+08:00 · Checked open and closed Physics Commons issues for PC-5484. No earlier submission on this problem was identified.
- 2026-12-29T15:46:02.783153+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `8b911fb813b4839800a582c99e82ab5560a6d1fad241ff00bc2a5bc8edc7c7d9`
- Saved output SHA-256 `c288ff6f1f8b37708c87f49e01f2329c6c5c334db0865743a5679658193f3b02`
