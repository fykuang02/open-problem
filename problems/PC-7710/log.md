# PC-7710 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected research events in UTC, not a transcript.

2026-12-29 15:33–15:35 · Read the problem statement from the site snapshot and searched all issue states via GitHub. I found no earlier submission on this question in the Physics Commons catalogue or the all-status issue search.

2026-12-29 15:34–15:35 · Looked up related literature. For motivation see [the near-neighbor attraction study](https://arxiv.org/abs/2206.03486) and [competition in the projected model](https://arxiv.org/abs/2409.15270). Here double occupation is essential and is retained.

2026-12-29 15:35–15:37 · Subtracted the candidate coexistence line. The two-site test only reached 1+sqrt(3). Scanning the five-site generalized eigenvalues indicated a cutoff near 2.35580617. Switched to exact integer elimination at the slightly larger rational cutoff. Used a defect-number decomposition to handle pairs extending over the entire sample.

2026-12-29 15:38:03 UTC · Prepared the note and ran the local verification script. The script proves strict positivity of every nontrivial star block at the quoted threshold using integer arithmetic. The full pair-space estimate is analytic.

## Reproduction record

- 2026-12-29T23:42:51+08:00 · Checked open and closed Physics Commons issues for PC-7710. No earlier submission on this problem was identified.
- 2026-12-29T15:46:01.125581+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `a9307a94db1961f9e5ee15945ca4a5bfcef68c5c19e0b3fbdfa0e7eeaa454106`
- Saved output SHA-256 `f11f5e0103cb897bf2f02b2819897f854cc8f5e0dfa9aaef8187c0828b02dcf0`
