# PC-1907 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with research, drafting and checks. Selected milestones in UTC, not a full transcript.

- 2026-12-29 15:33 UTC · Screened the official question, open and closed issue matches and the prior manuscript.
- 2026-12-29 15:35 UTC · Checked research references. Set up the advected linearized equation. Projecting before accounting for the moving direction misses the source from the normal stress. Retained both direction derivatives and derived the two tails.
- 2026-12-29 15:41:13 UTC · Prepared the derivation and Python test. The check compares quadrature against a separately integrated full tensor differential equation and tests the large-time ratio. It is a continuum response calculation.
- 2026-12-29 15:41 UTC · The full tensor test caught a projection error. The shear coupling uses cos(2 angle), giving a fourth-power tail instead of the initially considered fifth power. Updated the quadrature and checked it against the tensor solution.

## Reproduction record

- 2026-12-29T23:42:57+08:00 · Checked open and closed Physics Commons issues for PC-1907. Same-problem records include [#3157](https://github.com/OpenRSI-Foundation/physics-commons/issues/3157).
- 2026-12-29T15:46:05.738216+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `be8faf21a7a050a20b3034b7d570f78ede3e481b901bd762bfb814cfc79f4d4f`
- Saved output SHA-256 `2cc0e255d5d0887199043dfd44666d16bacd39f72eb4a1af1b2febb423b0a5cc`
