# PC-7345 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:55–20:58. Inspected the filtered Physics Commons inventory, statement and accepted records. Queried GitHub issue history via fetch60.py and compared pinned materials via read_prior.py. [Issue 7722](https://github.com/OpenRSI-Foundation/physics-commons/issues/7722) supplies a strip upper bound. Other number matches concerned unrelated issues.
- 20:58–21:01. Compared the mean-drop mechanism of Mele et al. to a mixed difference between the two ends, and checked fixed-order brickwork convergence.
- 21:05–21:06. Checked Haferkamp's Theorem 2 and proved the mixed endpoint evaluation formula and the second-difference lower bound. Ran `python -B -I -X utf8 check.py`. All 28 deletion tests at three orders agreed within 1e-10, and the subset and curvature tests passed.

## Reproduction record

- 2026-12-29T21:11:35+08:00 · Checked open and closed Physics Commons issues for PC-7345. Same-problem records include [#7722](https://github.com/OpenRSI-Foundation/physics-commons/issues/7722).
- 2026-12-29T13:12:20.987375+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `abd394c3c6092b311700a4af9160b79fce6ec4b99346da64eff598af34910b4f`
- Saved output SHA-256 `108e63d67e90aee20d760ff1905e5f075335776c96eefc9fa4d338cf91f671d3`
