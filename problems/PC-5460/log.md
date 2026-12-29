# PC-5460 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones, not a transcript.

2026-12-29 16:22–16:24 UTC · Checked all issue states and read #4314 for the spectral normalization and earlier projection tables. The all-coupling estimate there leaves room for mixed exchange words.

2026-12-29 16:24–16:30 UTC · Added a spectator representation and generated the two integer Gram tables using the Pauli expansion. Compared the low-order entries and used the cited dopant paper for scope. Sampled the large eigenvalue-ratio region before selecting interval tests.

2026-12-29 16:30–16:31 UTC · Checked determinant positivity by polynomial transformation on bounded intervals and a shifted tail.

2026-12-29 16:31:37 UTC · Prepared the note and the local check. The default test validates the exact polynomial certificates from the included integer tables. To independently regenerate the tables from the Hamiltonian use `python -B -X utf8 check.py --rebuild` (several minutes and about 2 GB of free memory).

2026-12-29 16:32–16:36 UTC · Ran the full optional reconstruction with the --rebuild flag. Both integer tables agreed term by term, including the mixed powers, and the determinant checks passed.

## Reproduction record

- 2026-12-30T00:36:46+08:00 · Checked open and closed Physics Commons issues for PC-5460. Same-problem records include [#4314](https://github.com/OpenRSI-Foundation/physics-commons/issues/4314).
- 2026-12-29T16:41:00.587944+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `dcd8a65f0108e0d723ccd55d563e0dfa435a0790a9bc9212d9a2f75f95c62ff4`
- Saved output SHA-256 `8f4d81c378749284e2b6578bec78fb020042e0e53072e301ebe3d3b07be4b0d2`
