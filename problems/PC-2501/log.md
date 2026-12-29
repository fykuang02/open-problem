# PC-2501 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with source comparison, derivation and testing. These are research milestones, not a complete transcript.

2026-12-29T23:33:01+08:00 · Read the Physics Commons problem and checked public issues, including closed submissions. Compared the relevant conclusions and assumptions.

2026-12-29 15:36–15:37 UTC · A single unknown rate distribution constrains all time windows jointly. Test feasibility by polynomial duality rather than independent pointwise uncertainty intervals.

2026-12-29 15:42:51 UTC · Wrote the proof and executable test. The test constructs exterior and in-band polynomial filters, evaluates their exact-data costs by quadrature and checks them against the analytic scaling bounds. These are candidate filters, not a numerical minimization.

2026-12-29 15:43:21 UTC · The dual threshold is a closure threshold. Checked that strict ambiguity is realized by finite polynomials using finite-dimensional convexity. Compared the shared nuisance model with the pointwise budgets of #3066. Confirmed that the lower bound uses the negative endpoint of the cosine variable when the rate equals the top of the band. Repeated the check with Python 3. Both runs agreed with the recorded output.

## Reproduction record

- 2026-12-29T23:42:51+08:00 · Checked open and closed Physics Commons issues for PC-2501. Same-problem records include [#3066](https://github.com/OpenRSI-Foundation/physics-commons/issues/3066).
- 2026-12-29T15:46:00.401218+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `418a1c5dfc5d9c02f4a71c9546ee578d23f66ec59320542f083f5140b330d9e9`
- Saved output SHA-256 `c47bfbdeeabae85656bf2a3f67d6b85b73486ea1d02634dc3d4ee0e0aede777c`
