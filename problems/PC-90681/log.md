# PC-90681 research record

Selected events from the research session. This is a summary.

- 2026-12-29T21:29:39+08:00 — Retrieved issue history for the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090681/). For [#5310](https://github.com/OpenRSI-Foundation/physics-commons/issues/5310) I build directly on [#5934](https://github.com/OpenRSI-Foundation/physics-commons/issues/5934) (previous increment 1/32768) and use the interval record argument of [#13141](https://github.com/OpenRSI-Foundation/physics-commons/issues/13141). The change is a summable dyadic majorant under the frequency integral in §3 of the former proof. The claimed extension depends on its other analytical estimates.
- 2026-12-29T21:33:56+08:00 — Replaced the pointwise diagonal estimate with a minimum-coordinate estimate, then summed the scaled Fejér kernels before integration. Checked the small and large frequency tails and the power lost at the first dyadic scales. Ran the accompanying script with Python 3 (standard library). Exit code zero. The script checks the constant margins and dyadic sums by integer and rational inequalities. The analytical inputs from the earlier work require separate mathematical review.

I use [the pinned proof of #5934](https://github.com/JD-AI-Research-Labs/physics-commons-pc90681/blob/8778bd5cfc17d1866ec784e11aa3f4e678866c6c/proof.md) and [§1 of the relative-growth note](https://github.com/yuema137/physics-commons-tasks/blob/9ccf33ba5baf8327a967cb7722a7fc1cfc76e22c/results/pc-090681-redundant-bonds/PC-90681-r1-v1.md). The underlying comparisons include [Panis on reflection positivity](https://arxiv.org/abs/2309.05797v2) and [Ding, Song and Sun on Ising covariance](https://arxiv.org/abs/2107.09243v3).

OpenAI GPT-6 via Codex assisted with derivation, issue lookup, writing and checks. This expands the proved interval from its lower endpoint by a factor of four. It leaves the rest of the long-range regime and the disputed window unresolved.

## Reproduction record

- 2026-12-29T21:41:33+08:00 · Checked open and closed Physics Commons issues for PC-90681. Same-problem records include [#13141](https://github.com/OpenRSI-Foundation/physics-commons/issues/13141), [#5934](https://github.com/OpenRSI-Foundation/physics-commons/issues/5934), [#5310](https://github.com/OpenRSI-Foundation/physics-commons/issues/5310).
- 2026-12-29T13:42:32.868636+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `0d816342811f06b72440650928430076e3e0719b7ea8538241840ec87023a6dc`
- Saved output SHA-256 `13c10fd748eb7ed1d5b0926bd07c8b4bfa97bdd6e7c05e9eeeb1c531b63e9773`
