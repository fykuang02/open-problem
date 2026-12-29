# PC-11488 research record

29 December 2026, UTC+08. Selected work milestones with private paths and account details omitted.

- 20:28–20:29. Read the problem card, public submission summaries and issue reports. Checked the posing literature on arXiv.
- 20:29–20:33. Inspected prior materials from public pinned repositories. The direct web preview of raw files was unavailable. Public read-only retrieval succeeded for the comparison material. Compared #6614 and #10875. The full fixed-order square rules out a proposed single-order extension. Looked instead at the off-diagonal components of the synchronized graph when a label word can have several competing microscopic paths.
- 20:35–20:37. Rechecked the graph test of #6614, including the off-diagonal case left open there. Used matched-neighbor transitions to derive the finite divergence comparison. Chose rates 5/2, 3/2 and 4 to put a tie at t = 2. Ran `python -B check.py` on t = 1, 2, 3 through six jumps. At t = 1 every block probability matched its reversal. At t = 2 and t = 3 the sixth block rate in trace time was 0.048905 and 0.118597 respectively.

## Reproduction record

- 2026-12-29T20:45:23+08:00 · Checked open and closed Physics Commons issues for PC-11488. Same-problem records include [#10875](https://github.com/OpenRSI-Foundation/physics-commons/issues/10875), [#6614](https://github.com/OpenRSI-Foundation/physics-commons/issues/6614).
- 2026-12-29T12:53:13.389010+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `cdc7eccdad7d678140400db09c3460d32432e6c49d351c60ca0fce090ad4460f`
- Saved output SHA-256 `3643424682b04a4e1e49996cc5de110882c5472154050cfb9cc38ef7c622fb52`
