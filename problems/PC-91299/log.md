# PC-91299 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:29:15+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091299/) or its public issue history for comparison. [Zhang and Cui, #11850](https://github.com/OpenRSI-Foundation/physics-commons/issues/11850) gave the global factor 64/27 and the scalar comparison. [#13049](https://github.com/OpenRSI-Foundation/physics-commons/issues/13049) treats a transverse strip at the exact threshold for large N. The present estimate changes the global factor without a strip hypothesis.
- 2026-12-29T12:37:18+00:00 — Split the scalar slack by direction, derived a block extension from the cut force equation, and tested the worst-case counting constants exactly. The quantitative gain concerns unrestricted competitors.

For the local instability context see [Fishman et al.](https://arxiv.org/abs/0710.1831). The argument below the original global factor uses no continuum-density model.

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). The bound separates the global ratio uniformly from 64/27. Equality g_N = b_N, or a counterexample at b_N, remains unresolved.

## Reproduction record

- 2026-12-29T20:45:17+08:00 · Checked open and closed Physics Commons issues for PC-91299. Same-problem records include [#13049](https://github.com/OpenRSI-Foundation/physics-commons/issues/13049), [#11850](https://github.com/OpenRSI-Foundation/physics-commons/issues/11850).
- 2026-12-29T12:46:58.770695+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `60228ced9aeb257c4cc1a038bdc81c6cac042358228fa563f93e70c7dc5465dc`
- Saved output SHA-256 `6308525ce79327f416c7a20f4bfba05e108a51040379596cd7d72bd4dab3435b`
