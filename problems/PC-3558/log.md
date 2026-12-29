# PC-3558 technical record

29 December 2026, UTC+8. Selected milestones.

* 20:30–20:31. Read the problem and issue results. The matches were number collisions with an unrelated strain problem. No same-problem entry appeared in the accepted index.
* 20:32–20:33. Read the comparison statements in [Beffara, Faipeur and Oke](https://arxiv.org/pdf/2512.16486). Examined four-edge blocks. Vertex identifications can turn the cycle into several smaller cycles. Conditional splitting avoids assuming that free wiring is an extremal FK law. The star calculation yields the other comparison directly.
* 20:36 and 20:42. Located the independent anisotropic critical surface and exponential-decay input in [Grimmett and Manolescu](https://arxiv.org/pdf/1108.2784). Checked the choice of the larger directional coefficient.
* 20:42–20:44. Ran `python -I -B -X utf8 check.py`, testing 5,040 exact event comparisons across the two examples. Wrote the proof for arbitrary exterior partitions and finite-dimensional limits. The local budget test leaves an undecided interval.

## Reproduction record

- 2026-12-29T20:45:27+08:00 · Checked open and closed Physics Commons issues for PC-3558. No earlier submission on this problem was identified.
- 2026-12-29T12:53:15.348335+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `dbb8e1ae9220ae36ccff77d15cad9e618627e89d78dc98d149360f68d2092de7`
- Saved output SHA-256 `cddc25d721ec6c1bc226568573d4bb2f71f7346f925e682427e359915f031a7b`
