# PC-15375 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:55–20:58. Inspected the filtered Physics Commons inventory, statement and accepted records. Queried GitHub issue history via fetch60.py and compared pinned materials via read_prior.py. Reviewed the kinematic floor and numerical comparisons of [issue 7545](https://github.com/OpenRSI-Foundation/physics-commons/issues/7545).
- 20:58–21:01. Checked decoherent-history sources and considered local Haar layers. Used finite-range Bell purification to enforce exact initial decoherence and sparse observation patches to amplify subsequent interference.
- 21:03–21:05. Checked the purity calculation and the matching cost after arbitrary typical-set selection. Ran `python -B -I -X utf8 check.py`. One hundred two-step trace tests passed, the reference four-pair minimum removed mass was 1/2, and the exact recursion passed on even sizes through 98.

## Reproduction record

- 2026-12-29T21:11:39+08:00 · Checked open and closed Physics Commons issues for PC-15375. Same-problem records include [#7545](https://github.com/OpenRSI-Foundation/physics-commons/issues/7545).
- 2026-12-29T13:12:21.440050+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `e2eae52161dd198d03c291680a9395a40dfa74d8545ed0fa2ae05b82720cd7f3`
- Saved output SHA-256 `a36cd1652077f49e2f0c991498fa29342ab75c5c102d22685b81983793c58a04`
