# PC-7608 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones only.

2026-12-30T00:45:47+08:00 · Retrieved the problem and checked open and closed issue results. No earlier same-problem submission was found for PC-7608. The separate PC-7609 calculation in this batch treats a different doping, hopping sign and observable.

2026-12-30 00:46–00:48 +08:00 · Studied the electron-like cylinder results and the staggered observable. A directional magnetization bound does not directly control a symmetric state's structure factor, so I used polynomial filtering and angular moments.

2026-12-30 00:52–00:53 +08:00 · Compared trial and cluster energies, scanning staggered fields from 1 to 30 in nearest-exchange units. The small fields gave bounds above the elementary ceiling. Chose field 30 and rationalized the hole-count multiplier. Verified the rounded lower matrix by exact elimination rather than relying on numerical eigenvalues.

2026-12-30T00:54:10+08:00 · Ran check.py and saved check_output.txt. Integer elimination checks strict positive definiteness in all sectors, and the trial bound is checked with rational arithmetic. Decimal output is for readability.

## Reproduction record

- 2026-12-30T00:58:15+08:00 · Checked open and closed Physics Commons issues for PC-7608. No earlier submission on this problem was identified.
- 2026-12-29T17:00:49.535178+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `2ac93094ff5b803ff9f1064a0460859d3ad3941319e76e9a414444cb31ee83d1`
- Saved output SHA-256 `cadc6df9a63ddb9b4e040c6cef430a5093b6680c7ee2d6b31c023a38c4818b80`
