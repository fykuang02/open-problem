# PC-3912 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected milestones in UTC, not a transcript.

2026-12-29 16:22–16:24 UTC · Screened the official question. Queried open and closed issue matches and checked the available earlier manuscripts using the batch search and source readers.

2026-12-29 16:25 UTC · Checked the literature for the physical setting and related methods.

2026-12-29 16:27–16:28 UTC · Standardized the finite-response score, then retained the random barrier as a separate extreme-value mark. A plain Gaussian ranking would miss the preparation-blind failure. Compared spatially separated and neighboring exceedances.

2026-12-29 16:28:24 UTC · Prepared the derivation and local test. The check integrates the limiting concurrence and compares independent quadratures. It also checks the short-pulse coefficient in the Gaussian covariance.

2026-12-29T16:35:43.560565+00:00 · Ran python -B -X utf8 check.py. The output matched check_output.txt. Final line: short-window coefficient within 1e-5 of 1/3

## Reproduction record

- 2026-12-30T00:36:52+08:00 · Checked open and closed Physics Commons issues for PC-3912. Same-problem records include [#9269](https://github.com/OpenRSI-Foundation/physics-commons/issues/9269).
- 2026-12-29T16:39:50.620372+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `f8372937f2c6d1820e0a66fa8da51dc05966229bbe5ff5b5c70b724a2bb09545`
- Saved output SHA-256 `8804daea280a2d24ccecd92bdc092703e642cc4da19304a4bac450d971b21bf4`
