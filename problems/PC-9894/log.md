# Research record for PC-9894

Feng-Yuan Kuang (Huazhong University of Science and Technology). Research assistance by OpenAI GPT-6 in Codex. Selected events only.

- 2026-12-29 14:27:42 UTC · Retrieved the open and closed issue search. [#7169](https://github.com/OpenRSI-Foundation/physics-commons/issues/7169) isolates a possible nonzero slope in the SU(3) 27 channel and excludes it under a charge-component expansion. I derive the needed affine control at the tracial energy from energy-only regularity across all copies of each representation. This tests the simultaneous consistency of the different reduced amplitudes with locality.
- 2026-12-29 14:29 UTC · Compared the SU(3) single-copy condition against the permutation average over every copy. The mean identity alone leaves a possible energy slope. A second mixed moment and a fourth-moment estimate control that slope.
- 2026-12-29 14:32:38 UTC · Prepared the note and ran `python -B -X utf8 check.py`. The check builds the six-qutrit symmetric-three highest-weight multiplicity space and verifies the exact 27-channel mean for every bond. It also tests the disjoint mixed-moment cancellation. ETH is not tested numerically. The output is saved in [check_output.txt](check_output.txt).

## Reproduction record

- 2026-12-29T22:41:15+08:00 · Checked open and closed Physics Commons issues for PC-9894. Same-problem records include [#7169](https://github.com/OpenRSI-Foundation/physics-commons/issues/7169).
- 2026-12-29T14:45:05.272091+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `8fc94e4283bb8a1af645b7d0de79f54889c872789a6ad4805b1f1bd5fc6234cc`
- Saved output SHA-256 `77d745234e1e2bb41218b727a2e0d662d58abdb2aa37fa3129b139d49553b6e3`
