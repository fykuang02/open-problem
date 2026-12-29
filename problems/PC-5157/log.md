# PC-5157 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with source comparison, derivation and testing. These are research milestones, not a complete transcript.

2026-12-29T23:33:18+08:00 · Read the Physics Commons problem and checked public issues, including closed submissions. Compared the relevant conclusions and assumptions.

2026-12-29 15:36–15:37 UTC · A periodic local unitary change of frame retains complete positivity of the average. Seek moment cancellations beyond time reflection and an all-times estimate by local mixing.

2026-12-29 15:40:28 UTC · Wrote the proof and executable test. The test checks the one-period fifth-power defect against a noncommuting dissipative qubit and contrasts an unbalanced waveform. The proof treats finite-range interactions and all times.

2026-12-29 15:43:21 UTC · Checked the degree-four Dyson terms against the moment conditions, including the mixed term with one insertion of the double commutator. Compared the frame average with the full-noise-margin hypothesis in section 5 of #4766. Verified that the periodic correction uses forward propagation only outside a finite Taylor polynomial. Repeated the check with Python 3. Both runs agreed with the recorded output.

## Reproduction record

- 2026-12-29T23:42:51+08:00 · Checked open and closed Physics Commons issues for PC-5157. Same-problem records include [#4766](https://github.com/OpenRSI-Foundation/physics-commons/issues/4766), [#268](https://github.com/OpenRSI-Foundation/physics-commons/issues/268), [#8265](https://github.com/OpenRSI-Foundation/physics-commons/issues/8265).
- 2026-12-29T15:45:59.688897+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `0eb88e7808a1e77167eb0c3a4f6099304597cfb1f381018365928daa8ecabb32`
- Saved output SHA-256 `dcce6c56971fa4bc31446eeb29d36c6fe6ba72b83f970e41e5cc190042d0f2f1`
