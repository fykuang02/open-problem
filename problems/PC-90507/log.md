# PC-90507 technical record

29 December 2026, UTC+8. Selected milestones.

* 20:57–20:58. Reviewed the issue history and [interface proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/12495), as well as [#4418](https://github.com/OpenRSI-Foundation/physics-commons/issues/4418).
* 21:03–21:04. A floating-point scan at densities 0.24 through 0.27 showed that merely resolving more Fourier modes would fail at one quarter. Added the two constrained bridge ends and detours for the column. A short-displacement estimate using isolation of a boundary site and a second-order union bound for even separations reached 0.26.
* 21:04–21:05. Implemented the rational folded estimate with explicit exponential tails. Ran `python -I -B -X utf8 check.py`. The certified second-moment ratio was below 3.421. Reviewed the problem paper and the earlier low-density theorem.
* 21:08–21:10. Wrote the proof and checked the reversal recursion at height zero and the treatment of omitted residue classes. The checks do not treat larger intermediate densities.

## Reproduction record

- 2026-12-29T21:11:45+08:00 · Checked open and closed Physics Commons issues for PC-90507. Same-problem records include [#12495](https://github.com/OpenRSI-Foundation/physics-commons/issues/12495), [#4418](https://github.com/OpenRSI-Foundation/physics-commons/issues/4418), [#3762](https://github.com/OpenRSI-Foundation/physics-commons/issues/3762).
- 2026-12-29T13:12:23.536351+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `64b1d01267d90d3d83a583434eebe89b0d7b6351f22c351d2a3e6b7d9977ee76`
- Saved output SHA-256 `68ef66a165eec17ad9154945691b80527542f0e7bd23d5a04a3f79d9ac59ff02`
