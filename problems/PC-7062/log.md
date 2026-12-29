# PC-7062 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with source comparison, derivation and testing. These are research milestones, not a complete transcript.

2026-12-29T23:33:18+08:00 · Read the Physics Commons problem and checked public issues, including closed submissions. Compared the relevant conclusions and assumptions.

2026-12-29 15:36–15:37 UTC · Extend binary charge motion to patches permitting up to p defects. A horizontal string penalty gives a periodic gap. Check weighted subset counting and parity separately, since single-occupation bounds alone would lose an exponent.

2026-12-29 15:39:29 UTC · Wrote the proof and executable test. The test exhausts binary rings for the gap counting lemma and verifies the one- and two-defect probability estimates by exact symmetric sums on finite diamonds.

2026-12-29 15:43:21 UTC · Checked that the shortest horizontal run forbidden by the chosen projector has length p+1. Swapping a vacancy and a particle carries no flux penalty. In the lower test state, each contributing pair of paths is equivalent modulo a contractible plaquette loop. Compared with the single-charge hypothesis of #2508 and the normalized trace in #2515. Repeated the check with Python 3. Both runs agreed with the recorded output.

## Reproduction record

- 2026-12-29T23:42:48+08:00 · Checked open and closed Physics Commons issues for PC-7062. Same-problem records include [#2515](https://github.com/OpenRSI-Foundation/physics-commons/issues/2515), [#8239](https://github.com/OpenRSI-Foundation/physics-commons/issues/8239), [#2508](https://github.com/OpenRSI-Foundation/physics-commons/issues/2508).
- 2026-12-29T15:45:58.560061+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `60881e3d9b93ed05824357e1b86bafef803d0ccdb007979b341059b24eb54391`
- Saved output SHA-256 `b79dac5576101ee8e4741c9d0e2db1b89abaf0658d34af2260afaa5e242e2ad0`
