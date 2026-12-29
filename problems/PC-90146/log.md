# PC-90146 research record

29 December 2026, UTC+8. Selected milestones.

* 20:57–21:00. Checked the problem statement, prior proposals and the overlapping cube argument in issue 3659. Consulted the plate model literature linked in the proof.
* 21:00–21:11. Worked out the face matching matrix, separated the signed adjacent pairs and bounded the permanent without discarding the negative diagonal corrections. Considered the four disjoint corner exposures to improve the single cut estimate.
* 21:12. Ran `python -I -B -X utf8 check.py`. Checked the rational cut bound, the local averaging formulas in 1944 cases and the constants in the comparison. Output retained in `check_output.txt`.

The checks have no sampling error. They concern local formulas only. The result leaves the order prediction unresolved.

## Reproduction record

- 2026-12-29T21:11:45+08:00 · Checked open and closed Physics Commons issues for PC-90146. Same-problem records include [#13112](https://github.com/OpenRSI-Foundation/physics-commons/issues/13112), [#3659](https://github.com/OpenRSI-Foundation/physics-commons/issues/3659), [#1793](https://github.com/OpenRSI-Foundation/physics-commons/issues/1793).
- 2026-12-29T13:12:23.479388+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `241689d4d981aa16b79b30693ced6ef5eabf3fcf9420f8659aa32e20205d2be7`
- Saved output SHA-256 `e43da281f0a605f8a31759378c73dccaabce50bdccdefe9b4867765bfdff4763`
