# PC-11318 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:28–20:31. Inspected the problem statement, Physics Commons accepted record, GitHub issue history and earlier materials. Read the pinned proof of #3925, especially the interval swap and entropy increment steps.
- 20:31–20:33. Looked at operator entanglement and Lieb–Robinson results. Separate decoders for different sites need not preserve their joint correlations. Developed a rank argument for the swap on many independent copies of a tracial window.
- 20:37–20:39. Dropped a proposed arbitrary-state proof. Truncating the operator Schmidt sum generally loses the operator norm bound needed after typical-state projection. Changed the setting to independent basis inputs and controlled the conditional label entropy with separate decoders.
- 20:39–20:41. Derived the postselection bound uniformly in interval length. Ran `python -B -I -X utf8 check.py`. The decoder error sum was 0.15016291 against 2.43547796 for the commutator bound. Tested the upper entropy quartile separately.

## Reproduction record

- 2026-12-29T20:45:23+08:00 · Checked open and closed Physics Commons issues for PC-11318. Same-problem records include [#4563](https://github.com/OpenRSI-Foundation/physics-commons/issues/4563), [#3925](https://github.com/OpenRSI-Foundation/physics-commons/issues/3925).
- 2026-12-29T12:53:03.312014+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `6111e3b302f95a264551ac9c4106c9ac694d28062c47ce768fca763e66b7c2ea`
- Saved output SHA-256 `c15623d492414341ee5897fdde3b82972843f296e4928b46faae738360aadec3`
