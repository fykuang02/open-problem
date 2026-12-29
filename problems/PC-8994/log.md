# PC-8994 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with research, drafting and checks. Selected milestones in UTC, not a full transcript.

- 2026-12-29 15:33 UTC · Screened the official question, open and closed issue matches and the prior manuscript.
- 2026-12-29 15:35 UTC · Checked research references. Chose a cooperative force law for pathwise comparison. Separated the sign proof from the accuracy estimate, which requires strict single-particle contraction. Used the two independent force expressions to test the one-particle prediction.
- 2026-12-29 15:43:04 UTC · Prepared the derivation and Python test. The sample one-particle calculation compares endpoint and integrated force predictions. Its collocation error is not included in the analytic finite-size bound.

## Reproduction record

- 2026-12-29T23:42:57+08:00 · Checked open and closed Physics Commons issues for PC-8994. Same-problem records include [#9707](https://github.com/OpenRSI-Foundation/physics-commons/issues/9707).
- 2026-12-29T15:46:04.885616+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `eebe3cce7ad1039bbb7ec333b83b9fd5979c69883866aa22a72dd3d8a894e1ec`
- Saved output SHA-256 `01c4a7efe2a491795defafac8db20b3a5a1995d0bb10a2047604d2b5e6940e37`
