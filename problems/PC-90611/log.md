# PC-90611 research record

Selected events from the research session. This is a summary.

- 2026-12-29T21:29:36+08:00 — Retrieved issue history for the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090611/). For [#4692](https://github.com/OpenRSI-Foundation/physics-commons/issues/4692) I extend the recursive thinning method of [#13337](https://github.com/OpenRSI-Foundation/physics-commons/issues/13337). The new criterion works even when its factorial-moment ratio is unbounded. [#5228](https://github.com/OpenRSI-Foundation/physics-commons/issues/5228) treats short witnesses, [#5479](https://github.com/OpenRSI-Foundation/physics-commons/issues/5479) gives a separator and planar-exit approach, and [#5871](https://github.com/OpenRSI-Foundation/physics-commons/issues/5871) treats independent hits and dependent-core conditions.
- 2026-12-29T21:40:36+08:00 — Replaced the factorial-moment criterion by a generating function inequality implied by bounded residual means. Derived a uniform slack for heterogeneous independent child counts by comparison with the zero-truncated Poisson law and checked stability under random port losses. Ran the accompanying script with Python 3 (standard library). Exit code zero. Exact arithmetic checks the residual inequalities on heterogeneous child laws with adversarial port loss, and the clique estimates for several sizes. These checks illustrate the uniform proof.

See [Flammant's finite-graph question](https://arxiv.org/abs/2609.03492v2) and [the pinned thinning proof](https://github.com/yuema137/physics-commons-tasks/blob/3b5815161bb3ebf377445b2074daff87de564e6b/results/pc-090611-pc-90611/boundary-thinning.md). All count inequalities used here are derived in the note.

OpenAI GPT-6 via Codex assisted with derivation, issue lookup, writing and checks. The bound is uniform in depth, branching and overall hit probability on this class. The unrestricted graph question including arbitrarily reconverging descendants remains open.

## Reproduction record

- 2026-12-29T21:41:36+08:00 · Checked open and closed Physics Commons issues for PC-90611. Same-problem records include [#13337](https://github.com/OpenRSI-Foundation/physics-commons/issues/13337), [#4692](https://github.com/OpenRSI-Foundation/physics-commons/issues/4692), [#5228](https://github.com/OpenRSI-Foundation/physics-commons/issues/5228), [#5871](https://github.com/OpenRSI-Foundation/physics-commons/issues/5871), [#5479](https://github.com/OpenRSI-Foundation/physics-commons/issues/5479).
- 2026-12-29T13:42:35.822701+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `3e78ce51b386b4b9298822b03470a04f0b88ba27a829a26847f1b2b54d101631`
- Saved output SHA-256 `2fba93967c436141bb0f21d11c60f73c8e88397873a6529da732d52d06a9046f`
