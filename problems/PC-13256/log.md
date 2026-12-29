# PC-13256 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected milestones in Shanghai time, not a transcript.

2026-12-30 00:46–00:48 +08:00 · Read the problem statement and screened the all-state issue search for earlier claims. [Challenge #2958](https://github.com/OpenRSI-Foundation/physics-commons/issues/2958) motivates explicit compatibility tests. [#3855](https://github.com/OpenRSI-Foundation/physics-commons/issues/3855) treats MPS, imperfect data and general network hardness. [#6963](https://github.com/OpenRSI-Foundation/physics-commons/issues/6963) reports finite MPS benchmarks. Here the exact algorithm uses stabilizer structure on arbitrary bounded-probe lattices and allows high network width.

2026-12-30 00:48–00:50 +08:00 · Compared the MPS contraction approach with stabilizer orbits. The key obstacle was persistence of state-dependent linear identities after projection. Added the identity-class commutation check to keep local relative phases on all branches.

2026-12-30T00:56:24+08:00 · Completed the local check. The check exhausts Pauli actions on four repeated classical labels in a small coherent state, detects local stabilizer redundancy, and checks the outcome dependence. It is a small independent test, not the general simulator.

## Reproduction record

- 2026-12-30T00:58:21+08:00 · Checked open and closed Physics Commons issues for PC-13256. Same-problem records include [#6963](https://github.com/OpenRSI-Foundation/physics-commons/issues/6963), [#2958](https://github.com/OpenRSI-Foundation/physics-commons/issues/2958), [#3855](https://github.com/OpenRSI-Foundation/physics-commons/issues/3855).
- 2026-12-29T17:00:54.373529+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `b4774c1a3a520907ed8da862efc31b7426dfcdc5c68890d839ed0a857f50023e`
- Saved output SHA-256 `5c856a17027fd8308fc7ec137c82fb25f7385fc3b0a185f3ac6024c15c80ee69`
