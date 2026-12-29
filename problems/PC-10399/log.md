# PC-10399 research record

29 December 2026, UTC+08. Selected work milestones with private paths and account details omitted.

- 20:28–20:29. Read the problem card, public submission summaries and issue reports. Checked the posing literature on arXiv.
- 20:29–20:33. Inspected prior materials from public pinned repositories. The direct web preview of raw files was unavailable. Public read-only retrieval succeeded for the comparison material. Compared #4953 with a generator having a reaction coordinate that can jump down by two. Wrote a positive recursion for adjacent mean hitting-time differences. Considered a stochastic clock to incorporate a second extensive variable.
- 20:43–20:46. Extended the two-step recursion to bounded downward jumps. Retained the actual volume-dependent Perron root in the barrier integral. Tested a shift of order V^(-1/2), which moves both saddle and well. Ran `python -B check.py` on V = 200, 800, 3200, 10000 with a section at 5/2. At the largest V the physical-reward ratio to its asymptotic prediction was 0.99067887 and the saddle-section ratio was 0.49989483. The diffusion barrier was 0.0497576285. Proved its strict separation analytically and checked the final-neighborhood argument.

## Reproduction record

- 2026-12-29T20:45:27+08:00 · Checked open and closed Physics Commons issues for PC-10399. Same-problem records include [#4953](https://github.com/OpenRSI-Foundation/physics-commons/issues/4953), [#3497](https://github.com/OpenRSI-Foundation/physics-commons/issues/3497).
- 2026-12-29T12:53:15.148112+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `25360b66daecbb0885edc7057305e5cd150c246c4ae5444187b9f93f2d91b626`
- Saved output SHA-256 `0a4e111c3448d09f04308d1b95adc500eea222550ce523576289e2259ab69383`
