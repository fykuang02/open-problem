# PC-15820 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:55–20:58. Inspected the filtered Physics Commons inventory, statement and accepted records. Queried GitHub issue history via fetch60.py and compared pinned materials via read_prior.py. Compared [issue 6586](https://github.com/OpenRSI-Foundation/physics-commons/issues/6586) on static spatial couplings and heavy branches.
- 20:58–21:01. Checked the gate definition and entanglement context. An ordinary resolution of independent Bell letters fails because individual letters can be flipped cheaply. Considered partitions with a controlled address coordinate.
- 21:01–21:03. Used sparse dependencies between address permutations and proved the list-count lower bound. Ran `python -B -I -X utf8 check.py`, testing 128264 matches plus Bell trajectories and three local-lemma parameter values. The tiny matching test does not attempt the asymptotic construction.

## Reproduction record

- 2026-12-29T21:11:35+08:00 · Checked open and closed Physics Commons issues for PC-15820. Same-problem records include [#6586](https://github.com/OpenRSI-Foundation/physics-commons/issues/6586).
- 2026-12-29T13:12:21.102397+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ba3529a57b6af8ecd5fbe4909dd2d303e71208a43b6e087d447ed69d8d0fb4cc`
- Saved output SHA-256 `448e00e0e663f4f39b24557e4cc352acf92f3a59fc3f2345feede622fdd1227c`
