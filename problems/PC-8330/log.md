# Research record for PC-8330

Feng-Yuan Kuang (Huazhong University of Science and Technology). Research assistance by OpenAI GPT-6 in Codex. Selected events only.

- 2026-12-29 14:27:45 UTC · Retrieved the open and closed issue search. [#3022](https://github.com/OpenRSI-Foundation/physics-commons/issues/3022) uses probe calibration. I modify the increment method and use the Ising-chain visibility lemma of [#5672](https://github.com/OpenRSI-Foundation/physics-commons/issues/5672). Cancelling the quartic trace terms reduces the required time grid from order D⁴ to order D² and removes the midpoint selection step, at the cost of two traces and a tracial state. The source discussed by [#8357](https://github.com/OpenRSI-Foundation/physics-commons/issues/8357) is not used.
- 2026-12-29 14:29 UTC · Checked both earlier probe constructions. Reversing the second ladder orientation cancels the quartic trace terms. Full-rank onset with two separate endpoints then needs simultaneous visibility, tested by multiplying two polynomial determinants.
- 2026-12-29 14:35:46 UTC · Prepared the note and ran `python -B -X utf8 check.py`. The example checks the cancellation and gap reconstruction and a decoupled obstruction. Floating-point recovery in this test is not a certified noisy-data verdict. The output is saved in [check_output.txt](check_output.txt).

## Reproduction record

- 2026-12-29T22:41:18+08:00 · Checked open and closed Physics Commons issues for PC-8330. Same-problem records include [#3022](https://github.com/OpenRSI-Foundation/physics-commons/issues/3022), [#5672](https://github.com/OpenRSI-Foundation/physics-commons/issues/5672), [#8357](https://github.com/OpenRSI-Foundation/physics-commons/issues/8357).
- 2026-12-29T14:45:06.489917+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `9ea6f67740a593a4c6f6c4b37956cafccd7f1a44bf608f68912c2d0b6110b4c9`
- Saved output SHA-256 `0573ab43b77e06098c8878d884f2f1a5416b790d2534083d8561397664d056d6`
