# PC-10343 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones, not a transcript.

2026-12-29 13:30:39 UTC · Checked earlier stationary work and distinguished incidental issue-number hits.

2026-12-29 13:32 UTC · Compared the reciprocal estimate at a variable frequency with the fixed low-frequency bands. The capped branch needs a variance lower bound, which follows by averaging the interval kernels.

2026-12-29 13:38:52 UTC · Prepared the note and the local check. Finite tests verify the cutoff, disjoint-band arithmetic and the triangular covariance count. They do not certify the ARW inputs.

## Reproduction record

- 2026-12-29T21:41:23+08:00 · Checked open and closed Physics Commons issues for PC-10343. Same-problem records include [#10464](https://github.com/OpenRSI-Foundation/physics-commons/issues/10464).
- 2026-12-29T13:42:27.713012+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `5167a2a99908dcf3d2c8a68ccef987ed2c949344522386324f050adaaf97c512`
- Saved output SHA-256 `8d7dfb5501b7ee707a72a090b49d017fad741009ce396d23667fbbbabff86eae`

## Revision of [#13772](https://github.com/OpenRSI-Foundation/physics-commons/issues/13772#issuecomment-8206602602)

2026-12-30 17:56 +08:00 · Read (7) and (9) of the [earlier argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc10343/blob/ee536487dba982ab808af1f6121dc6c13952e4af/spectrum.md) together. Retracted the power-log illustration. A lacunary tail keeps the old truncated second moment large while testing (1) just after a jump. The statement compares numerical sequences only.

2026-12-30T17:56:25+08:00 · Ran `python -B -X utf8 check.py` successfully. SHA-256 of the revised check and output files follows.

- 4766a9ab4013b1fd1bf856a15c7ffa8a83e0c794a6cc1db6249e3109816b67da
- 6c4c4a94046d2f2152b13bde02346de9db7457965751077146d3eca8960776ef
