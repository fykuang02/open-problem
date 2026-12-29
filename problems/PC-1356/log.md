# PC-1356 research record

29 December 2026, UTC+08. Selected milestones, with private account details and paths omitted.

- 20:56–20:58. Checked the current candidate inventory, issue search, accepted reports and pinned material. Reviewed the problem statement and posing literature.
- 20:58–21:01. Compared #2749's facilitated process with a two-variable heat bath. Planned a fixed microscopic model with an explicit threshold and first-passage fluctuations.
- 21:06–21:09. Increased the fixed label count to 2^76 so that an ordinary heat bath copies the local thermal bit with a controlled error even in the worst neighboring field. Used independent flags for whole paths up to time one, then a finite-radius approximation for the actual dynamical covariance and a martingale passage argument. Ran `python -B check.py` with rational bounds. The ordering failure bound at side 256 is below 0.00005 and the off-site covariance sum is below 0.02.

## Reproduction record

- 2026-12-29T21:11:39+08:00 · Checked open and closed Physics Commons issues for PC-1356. Same-problem records include [#2749](https://github.com/OpenRSI-Foundation/physics-commons/issues/2749).
- 2026-12-29T13:12:21.531086+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `e4069b05a58cb401b8d561be063e663911920f7210ba5ef3fd132d96318893b1`
- Saved output SHA-256 `2443323ad2b58cced543eb3ab8e3277166d1243174533433644c63e6370a904b`
