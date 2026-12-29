# PC-10387 research record

29 December 2026, UTC+08. Selected milestones, with private account details and paths omitted.

- 20:56–20:58. Checked the current candidate inventory, issue search, accepted reports and pinned material. Reviewed the problem statement and posing literature.
- 20:58–21:01. Compared #3018 and #3059's rate constraints with fixed geometric means on each edge. Parametrized the steady state by the two opposite-pair probability ratios.
- 21:01–21:03. Differentiated the fixed-current affinity cost and used equality of the two parity masses. Capped the more extreme probability ratio at a value set by the opposite pair. In the two-fast-edge limit this comparison becomes sharp. Ran `python -B check.py` at affinity 4. The power ratio for G = 10^7 was 1.088615634, approaching the analytical 1.088662108.

## Reproduction record

- 2026-12-29T21:11:42+08:00 · Checked open and closed Physics Commons issues for PC-10387. Same-problem records include [#3059](https://github.com/OpenRSI-Foundation/physics-commons/issues/3059), [#3018](https://github.com/OpenRSI-Foundation/physics-commons/issues/3018).
- 2026-12-29T13:12:22.796510+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `2ce7d486aca6c8aa3e8b10fcbf1c402b70eeaa88ac1dad367f79ea024e2a38f4`
- Saved output SHA-256 `2350480e75e5843eb510a47b2268fa31a44a80f1a1b550026d6bbca52da278a0`
