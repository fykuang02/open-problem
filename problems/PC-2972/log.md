# PC-2972 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones, not a transcript.

2026-12-29 15:33–15:35 UTC · Read both earlier issue decisions. The missing ingredient was a projected recursion with error control independent of choosing a phase in advance.

2026-12-29 15:36–15:40 UTC · Considered quantizing the overlap at every level. Repeated deterministic rounding can accumulate. Subsampling independent slots instead gives exact preservation of bounded-degree moments. Checked the disagreement argument and retained the cap in a second-moment comparison.

2026-12-29 15:44:14 UTC · Prepared the note and the local check. A rational example propagates compressed two-replica overlap histograms on a three-dimensional cube and compares their mass and first two moments with enumeration. The script also checks a conservative Gaussian bound. The calculation is illustrative.

## Reproduction record

- 2026-12-29T23:42:48+08:00 · Checked open and closed Physics Commons issues for PC-2972. Same-problem records include [#7346](https://github.com/OpenRSI-Foundation/physics-commons/issues/7346), [#3108](https://github.com/OpenRSI-Foundation/physics-commons/issues/3108).
- 2026-12-29T15:45:57.875539+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `eb7cb39a3547ca0144b13604f802a042e155a8712ede692513a4bca9ab235bac`
- Saved output SHA-256 `cc2be7c35e5d8159df36949824625f8f2faddd505e3e041391910fd38642fda8`
