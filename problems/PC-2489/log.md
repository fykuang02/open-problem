# PC-2489 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected research events in UTC, not a transcript.

2026-12-29 15:33–15:35 · Read the problem statement from the site snapshot and searched all issue states via GitHub. [The audit #6496](https://github.com/OpenRSI-Foundation/physics-commons/issues/6496) and [the DQMC/FLEX study #4178](https://github.com/OpenRSI-Foundation/physics-commons/issues/4178) address finite clusters or approximations. I obtain a different analytic regime, including the short interval over which the peak moves continuously.

2026-12-29 15:34–15:35 · Looked up related literature. See [the Hubbard review](https://arxiv.org/abs/2104.00064), [Xiao et al.](https://arxiv.org/abs/2202.11741), [Hubbard high-temperature series](https://doi.org/10.1103/PhysRevB.46.6313) and [Ueltschi on polymer expansions and correlations](https://arxiv.org/abs/math-ph/0304003).

2026-12-29 15:35–15:40 · Identified the degenerate line at the leading hopping threshold. The first draft predicted a third-order shift of that line, corrected below. Isolated the fourth-order vertical harmonic by the balanced hopping constraint. The alternating two-step sum stays positive at both thresholds.

2026-12-29 15:40:56 UTC · Prepared the note and ran the local verification script. The script enumerates the two-step paths, extracts the curvature coefficient and checks the proposed center displacement using exact arithmetic in Q(√2). The analytic argument controls the omitted terms.

2026-12-29 15:45:32 UTC · Cross-check of the free propagator expansion identified an extra factor of diagonal hopping in the cubic contribution. The cross term is a single hop times a two-step convolution. Summing over the actual bonds cancels the edge slope at both thresholds. The interval width is unchanged. Replaced the displacement consistency test by direct sums over both vertical signs and reran the revised script twice with identical outputs.

## Reproduction record

- 2026-12-29T23:42:54+08:00 · Checked open and closed Physics Commons issues for PC-2489. Same-problem records include [#6496](https://github.com/OpenRSI-Foundation/physics-commons/issues/6496), [#4178](https://github.com/OpenRSI-Foundation/physics-commons/issues/4178).
- 2026-12-29T15:46:03.618549+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `f1d1e271d4603d3aa32914162c9ac658ec12f885f94085b124d747872b839a63`
- Saved output SHA-256 `ac61c011f52a96174944217e6bea9649d8cf92166a1318cfaac80388428a3df9`
