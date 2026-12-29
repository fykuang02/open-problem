# PC-12633 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with research, drafting and checks. Selected milestones in UTC, not a full transcript.

- 2026-12-29 15:33 UTC · Screened the official question, open and closed issue matches and the prior manuscript.
- 2026-12-29 15:35 UTC · Checked research references. Compared measured replay with a projection argument. The axis modes obstruct a raw single-site inference in the spatial model. Projected them out and retained the covariance among recipients of a single permutation.
- 2026-12-29 15:40:05 UTC · Prepared the derivation and Python test. The test sums the exact conditional covariance over emitting sites and checks the Fourier projections on several tori. It does not fit exponents.
- 2026-12-29 15:40 UTC · Full covariance matrix check caught a missing N/(N-1) in the summation over emitters. Corrected the scalar factor and recomputed the matrix test.

## Reproduction record

- 2026-12-29T23:42:57+08:00 · Checked open and closed Physics Commons issues for PC-12633. Same-problem records include [#12115](https://github.com/OpenRSI-Foundation/physics-commons/issues/12115).
- 2026-12-29T15:46:05.025362+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `2cd963f2cfc52e0e9af0af02ce0c4d88e0eb158b431d9e292be2e720b0b79a16`
- Saved output SHA-256 `d8569266ced23ca4c568e1b89a3a7eed19a590d1820c65100b9911c70933de88`
