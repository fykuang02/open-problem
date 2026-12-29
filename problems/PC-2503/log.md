# PC-2503 research record

Selected events and methods, summarized rather than a transcript.

- 2026-12-29T21:30:21+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002503/) and looked up earlier work. [#848](https://github.com/OpenRSI-Foundation/physics-commons/issues/848) proves the all-temperature charge bound and low-temperature heat ratio. [#2574](https://github.com/OpenRSI-Foundation/physics-commons/issues/2574) reviews its scope. I use its single-band spectral kernel and current normalization, and establish the all-temperature heat inequality.
- 2026-12-29T21:37:02+08:00 — Changed variables to mean energy and difference, derived the required curvature inequality, and checked the rational substitution and unique negative coefficient by exact symbolic arithmetic.

See [Hartnoll and Mackenzie](https://arxiv.org/abs/2107.07802) for the Planckian question. The model formulas used here are in [the microscopic charge proof](https://github.com/DTitovAI/physics-commons-research/blob/69bd2d108b48fcaa458a503748d47cd41f850bfb/pc-2503-current-velocity/metal.md) and [the heat supplement](https://github.com/DTitovAI/physics-commons-research/blob/69bd2d108b48fcaa458a503748d47cd41f850bfb/pc-2503-current-velocity/channels.md) of #848.

OpenAI GPT-6 via Codex assisted with the derivation, literature search, writing and checks. The script recomputes the log-concavity certificate in exact polynomial arithmetic and verifies the coefficient table.

## Reproduction record

- 2026-12-29T21:41:33+08:00 · Checked open and closed Physics Commons issues for PC-2503. Same-problem records include [#2574](https://github.com/OpenRSI-Foundation/physics-commons/issues/2574), [#848](https://github.com/OpenRSI-Foundation/physics-commons/issues/848).
- 2026-12-29T13:42:32.620847+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `a56a8fd11910aaf98e62aa74ccbb9bae773f918f597e9710a7cadb77fd4cce63`
- Saved output SHA-256 `46d0497b96b1a6a96dbb273131db395f3e898cba9ecddbccb29eb5eee57343b6`
