# PC-90716 research record

Selected events from the research session. This is a summary.

- 2026-12-29T21:29:42+08:00 — Retrieved issue history for the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090716/). For [#5695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5695), [#6899](https://github.com/OpenRSI-Foundation/physics-commons/issues/6899) determines the zero-temperature support and [#13002](https://github.com/OpenRSI-Foundation/physics-commons/issues/13002) proves a necessary cooling scale with fourth- and square-root errors. I use the latter's slab estimate, extend its small-time range and integrate returns, obtaining a first-power error. A separate one-step argument yields exponential bounds for a larger family at fixed temperature.
- 2026-12-29T21:36:45+08:00 — Integrated the stationary return inequality using exact beta integrals, including lags below one. Compared pre-existing differences with forced vertical exchanges to obtain a uniform one-step bound. Ran the accompanying script with Python 3 (standard library). Exit code zero. The code tests the combinatorial dichotomy on every half-filled 4 by 4 configuration and verifies the integrated binomial formula with rational arithmetic. It does not simulate the thermodynamic limit.

See [the zero-temperature paper](https://github.com/wwwbxy123/physics-commons-solutions/blob/65c82b329450f9a09dbcd687b5de861a7a69d70f/pc-90716/PROOF.md), [the earlier return estimate](https://github.com/yuema137/physics-commons-tasks/blob/c878cc90bf2b9fba31f4a0ee399d9365a94072ee/results/pc-090716-strip-support/kls-return.md) and [Caracciolo et al. for the driven model](https://arxiv.org/abs/cond-mat/0312175).

OpenAI GPT-6 via Codex assisted with derivation, issue lookup, writing and checks. The estimates give stronger probabilities at and below the known cooling scale. They exclude nearly perfect row words and leave the macroscopic transverse order parameter and the phase transition at fixed temperature open.

## Reproduction record

- 2026-12-29T21:41:36+08:00 · Checked open and closed Physics Commons issues for PC-90716. Same-problem records include [#13002](https://github.com/OpenRSI-Foundation/physics-commons/issues/13002), [#6899](https://github.com/OpenRSI-Foundation/physics-commons/issues/6899), [#5695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5695).
- 2026-12-29T13:42:33.244203+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `708e2f23f726294518d122a0c549c4350b8fb47e801ddeb08fc04c2e56a50bf3`
- Saved output SHA-256 `08f65000082c90cc829f652c19705de73d7850cabd62600b97e69a6452414c53`
