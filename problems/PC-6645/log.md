# PC-6645 research record

29 December 2026, UTC+08. Selected milestones, with private account details and paths omitted.

- 20:56–20:58. Checked the current candidate inventory, issue search, accepted reports and pinned material. Reviewed the problem statement and posing literature.
- 20:58–21:01. Examined #7044's increment counterexample. A volume modulus of the heat capacity can replace a sign condition on the pressure curvature. Tried anisotropically scaled telescoping rectangles.
- 21:03–21:04. Balanced the thermal and mechanical errors with an extra power of the scale index in the temperature mesh. Built nested bumps whose pure derivatives are supported on separate shells and whose mixed derivatives add at the center. Ran `python -B check.py` for 1,440 rational identities and 10 blocks of the harmonic lower-bound construction.

## Reproduction record

- 2026-12-29T21:11:42+08:00 · Checked open and closed Physics Commons issues for PC-6645. Same-problem records include [#7044](https://github.com/OpenRSI-Foundation/physics-commons/issues/7044).
- 2026-12-29T13:12:22.227889+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `8847cebdde2867cb36a49d61c0e5f25003e5e61853ecaa4ef7f03413a32c3f73`
- Saved output SHA-256 `ce4c388b1d727fd06a665398326bde807561493a6230e6eb9ebb5033a79bfd66`
