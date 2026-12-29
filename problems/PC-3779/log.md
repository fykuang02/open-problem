# PC-3779 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with source comparison, derivation and testing. These are research milestones, not a complete transcript.

2026-12-29T23:32:57+08:00 · Read the Physics Commons problem and checked public issues, including closed submissions. Compared the relevant conclusions and assumptions.

2026-12-29 15:36–15:37 UTC · Consider the complete echo shape in a finite-depth tower state. A time-ordered connected expansion can use small leakage at both endpoints of each moment while retaining the exact integrated variance.

2026-12-29 15:41:34 UTC · Wrote the proof and executable test. The test exponentiates a three-cell Hamiltonian and checks quadratic versus quartic loss at one period. The large-system profile follows from the analytic bounds.

2026-12-29 15:43:21 UTC · Checked the combinatorial factor after grouping disconnected moment products. Quotient trees lift injectively when the connecting edges are marked. Checked that the coefficient at second order is the real time-symmetrized covariance, and that a vanishing quadratic loss forbids an odd cubic leading correction. Compared to the worst-case envelopes of #4035. Repeated the check with Python 3. Both runs agreed with the recorded output.

## Reproduction record

- 2026-12-29T23:42:48+08:00 · Checked open and closed Physics Commons issues for PC-3779. Same-problem records include [#2535](https://github.com/OpenRSI-Foundation/physics-commons/issues/2535), [#4788](https://github.com/OpenRSI-Foundation/physics-commons/issues/4788), [#4035](https://github.com/OpenRSI-Foundation/physics-commons/issues/4035), [#2522](https://github.com/OpenRSI-Foundation/physics-commons/issues/2522), [#8274](https://github.com/OpenRSI-Foundation/physics-commons/issues/8274).
- 2026-12-29T15:45:58.926817+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `a15aebaecb89b9ab4cb1a46990d2ac9dad6cc79fb07af1b71c5edb71a43844fa`
- Saved output SHA-256 `e92524dc310a9d2bb10d3378ca9022f6252f55c73a0515b967761e4d9d64d938`
