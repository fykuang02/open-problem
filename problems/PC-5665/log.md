# Research record for PC-5665

Feng-Yuan Kuang (Huazhong University of Science and Technology). Research assistance by OpenAI GPT-6 in Codex. Selected events only.

- 2026-12-29 14:27:42 UTC · Retrieved the open and closed issue search. [#4209](https://github.com/OpenRSI-Foundation/physics-commons/issues/4209) gives a localized bounded-entropy example and [#5644](https://github.com/OpenRSI-Foundation/physics-commons/issues/5644) gives unbounded logarithmic growth in a scheduled drive. [#6510](https://github.com/OpenRSI-Foundation/physics-commons/issues/6510) reports a finite computational archive. Here a static finite-range Hamiltonian gives an all-time entropy formula and two different late-time behaviors, by interlacing the spectra of its mirror channels.
- 2026-12-29 14:30 UTC · Compared the scheduled construction with an autonomous mirror perturbation. The geometric splitting produces bounded recurrence subsequences, so a single pointwise logarithmic slope would fail. Tested the finite secular identity and vectorized Fock entropy before recording the time-density claim.
- 2026-12-29 14:34:21 UTC · Prepared the note and ran `python -B -X utf8 check.py`. Finite rank-one spectra and full Fock-space entropy checks test the construction. The late-time statements use the infinite-chain analysis. The output is saved in [check_output.txt](check_output.txt).

## Reproduction record

- 2026-12-29T22:41:15+08:00 · Checked open and closed Physics Commons issues for PC-5665. Same-problem records include [#6510](https://github.com/OpenRSI-Foundation/physics-commons/issues/6510), [#5644](https://github.com/OpenRSI-Foundation/physics-commons/issues/5644), [#4209](https://github.com/OpenRSI-Foundation/physics-commons/issues/4209).
- 2026-12-29T14:45:05.757981+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `252ee547b2c15acc15092d9c7306f31197563808158a73b03126368f0bbc8d29`
- Saved output SHA-256 `b68db0e0a5fa2731342509153b6535ccb54e26976608a7dd7d5f1fc53623238f`
