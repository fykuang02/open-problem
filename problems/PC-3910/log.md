# PC-3910 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected milestones in UTC, not a transcript.

2026-12-29 16:22–16:24 UTC · Screened the official question. Queried open and closed issue matches and checked the available earlier manuscripts using the batch search and source readers.

2026-12-29 16:25 UTC · Checked the literature for the physical setting and related methods.

2026-12-29 16:32–16:33 UTC · Looked for a comparison at fixed orientation map. A one-sided obstruction could still propagate backward on a periodic row. Using two matched swaps blocks both exits, with the second channel included in the adverse-kick bound. Checked the seed and modeling tolerances.

2026-12-29 16:34:07 UTC · Prepared the derivation and local test. The test simulates sequential relaxation with the full signed kernel in two dimensions, verifies the predicted footprints after the threshold swaps and checks the uniform slack bounds.

2026-12-29T16:35:43.405055+00:00 · Matched the perturbed strength swaps and indexed the perturbations of the signed transfer matrix by source location, fixing it across the two tests independently of firing order.

2026-12-29T16:35:48.110744+00:00 · Ran python -B -X utf8 check.py. The output matched check_output.txt. Final line: L 264 spanning y 132 two-site arrest y 0 released 266

## Reproduction record

- 2026-12-30T00:36:52+08:00 · Checked open and closed Physics Commons issues for PC-3910. No earlier submission on this problem was identified.
- 2026-12-29T16:39:54.009925+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `449b857eb9ce4965a38ef47d7ab88ca544ba22118d9eec2d4981f92889cb1ec5`
- Saved output SHA-256 `b5c4f20ac90101059520ac95dc42ab0417abc3135888c10e7208f28e1a4bf9d8`

2026-12-30T17:57:58+08:00 · Reviewed the fixed-gap cancellation in #13995. Replaced the single sinusoid by a bilinear random field and computed every gap from a material strength fixed prior to generating the field. The displacement covariance range is a cutoff in the sup norm.

2026-12-30T17:58:25+08:00 · Ran check.py at L=264 on three fixed strength maps under four realizations. All twelve footprints matched the signed-kick certificate. The strength-swap control used identical displacement and orientation fields.
