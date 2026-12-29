# PC-90514 technical record

29 December 2026, UTC+8. Selected milestones.

* 20:57–21:00. Compared the accepted and all-state issue lists, the proposal's source audit, and the proofs of [#4507](https://github.com/OpenRSI-Foundation/physics-commons/issues/4507) and [#12494](https://github.com/OpenRSI-Foundation/physics-commons/issues/12494). Read the original [forest conjecture](https://arxiv.org/pdf/2610.00549).
* 21:00–21:01. Examined two-vertex separators. The between-condition covariance has no automatic sign. Conditioning on the entire unmarked forest instead gives identical pair probabilities under the stated contact symmetry.
* 21:05–21:06. Revisited the four-mark reduction. Implemented a small direct partition enumeration avoiding any outside enumeration theorem. Ran `python -I -B -X utf8 check.py`. The counts for zero through four pieces were 1, 11, 66, 286 and 1,001. No negative score sum occurred.
* 21:06–21:07. Wrote the variance bound and the separate insertion identity for the two unrestricted pair weights. No sign for arbitrary nonsymmetric attachments is claimed.

## Reproduction record

- 2026-12-29T21:11:45+08:00 · Checked open and closed Physics Commons issues for PC-90514. Same-problem records include [#12494](https://github.com/OpenRSI-Foundation/physics-commons/issues/12494), [#4589](https://github.com/OpenRSI-Foundation/physics-commons/issues/4589), [#4507](https://github.com/OpenRSI-Foundation/physics-commons/issues/4507), [#3807](https://github.com/OpenRSI-Foundation/physics-commons/issues/3807).
- 2026-12-29T13:12:24.204371+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `bdc353b70460f3ae237ca66a32ed8c928b9255f07bf3cd6c36171fc60c0717c9`
- Saved output SHA-256 `c6297f4f67ed6ed41a13f4dc1661d3a3f2d7937cb0e634c8e98abc773faaba47`
