# PC-90987 technical record

29 December 2026, UTC+8. Selected milestones.

* 20:57–21:02. Read [#8870](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870), [#9812](https://github.com/OpenRSI-Foundation/physics-commons/issues/9812) and the attached proofs. Compared the subgroup edit inequality and the protected-plane count. An exploratory enumeration of possible local masks for period-five rows did not force singleton masks.
* 21:02–21:04. Tested shorter diagonal periods instead. At period two, repeating a horizontal link with its opposite orientation forces a winding staircase. One clean slab rules out any fully vacant row on the nominally occupied parity. Verified the tree-packing model against [Chen and Zhou](https://arxiv.org/abs/2612.33817).
* 21:07–21:08. Ran `python -I -B -X utf8 check.py` for sides 20, 30, 40 and 70. The walks returned after exactly twice the side length, with distinct sites before the return. Wrote out the incidence and component counts yielding the linear bound.

## Reproduction record

- 2026-12-29T21:11:45+08:00 · Checked open and closed Physics Commons issues for PC-90987. Same-problem records include [#9812](https://github.com/OpenRSI-Foundation/physics-commons/issues/9812), [#8870](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870).
- 2026-12-29T13:12:24.243515+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `b904d2618ca8124a238a491cd5258a6929853a184f736ca75a0ff4088c3e3ef2`
- Saved output SHA-256 `7192f01392270425311707e0cf4dae5714a47ca58772d0083ecb1d1cd1f1bebd`
