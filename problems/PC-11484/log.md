# PC-11484 research record

29 December 2026, UTC+08. Selected work milestones with private paths and account details omitted.

- 20:28–20:29. Read the problem card, public submission summaries and issue reports. Checked the posing literature on arXiv.
- 20:29–20:33. Inspected prior materials from public pinned repositories. The direct web preview of raw files was unavailable. Public read-only retrieval succeeded for the comparison material. Compared the boundary deficit, square completion for internal flux and concentration of the conditional remaining lifetime. A test with a triangular derivative separates the two putative equality points. First trial with separate triangle bounds gave a small improvement. Combined the residuals by a weighted Cauchy inequality to improve the constant.
- 20:33–20:35. Organized the deficits as a weighted sum of five squares. Derived the trapezoidal residual on internal edges. Ran `python -B check.py` with outward rational bounds. The upper test value 0.2115022996 is below 0.2143705463. This rules out excess cost at most 19/2000 per entry. Wrote the unrestricted result and checked the rate conversion.

## Reproduction record

- 2026-12-29T20:45:23+08:00 · Checked open and closed Physics Commons issues for PC-11484. Same-problem records include [#7388](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388), [#7582](https://github.com/OpenRSI-Foundation/physics-commons/issues/7582).
- 2026-12-29T12:53:10.673623+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `60350e74b53d5d43c905bb440482e9ae586b9eb8017e826ec2b8f12becd6af66`
- Saved output SHA-256 `bffc07cc821368f03f022347b5b1e8fb72b5b747a8b02c7efa2af4740c7d73df`
