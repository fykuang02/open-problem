# PC-8996 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected milestones in UTC, not a transcript.

2026-12-29 16:22–16:24 UTC · Screened the official question. Queried open and closed issue matches and checked the available earlier manuscripts using the batch search and source readers.

2026-12-29 16:25 UTC · Checked the literature for the physical setting and related methods.

2026-12-29 16:29 UTC · Imposed impermeability independently on both phases. A curl inversion leaves two sets of periods, so I projected solvent momentum onto tangent harmonic fields, retained the full momentum residual and tested the remaining ambiguity on an annulus.

2026-12-29 16:29:48 UTC · Prepared the derivation and local test. The annulus check compares the curvature correction with direct radial stress and tests the disappearance of a circulation difference through the solvent balance.

2026-12-29T16:35:07.415392+00:00 · Checked the earlier review and Eq. (120) of arXiv:1801.10150. The local stress formula is known. Proved a sharp count for the independent pressure traces by the nonunit monodromy of their boundary equation and harmonic continuation.

2026-12-29T16:35:43.682241+00:00 · Ran python -B -X utf8 check.py. The output matched check_output.txt. Final line: radius 0.2 circulation / (2 pi) 1.2 odd load 54.0

## Reproduction record

- 2026-12-30T00:36:52+08:00 · Checked open and closed Physics Commons issues for PC-8996. Same-problem records include [#9709](https://github.com/OpenRSI-Foundation/physics-commons/issues/9709), [#10185](https://github.com/OpenRSI-Foundation/physics-commons/issues/10185).
- 2026-12-29T16:39:50.713477+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `26c2ae0759893eec8ad55d7d1048c59809df5c5c69a9edb02aba33095fa034d4`
- Saved output SHA-256 `def338688a6abae4db90d6b9b43f52b48db0228da8716c4b92bb89d724227d72`
