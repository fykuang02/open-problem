# PC-91283 research record

Selected events and methods, summarized rather than a transcript.

- 2026-12-29T21:30:21+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091283/) and looked up earlier work. I use the model and ratio proposed in [#11285](https://github.com/OpenRSI-Foundation/physics-commons/issues/11285). The proof uses only permutations of a single cubic graph at each size.
- 2026-12-29T21:32:34+08:00 — Derived a permutation martingale bound and a separate matching argument. Tested the hopping signs, inclusion probability and swap bound directly.

The concentration step uses [Tropp, User-friendly tail bounds for sums of random matrices](https://arxiv.org/abs/1004.4389), matrix Azuma. For context see [Lee, Raghavendra and Steurer](https://arxiv.org/abs/1411.6317) on unrestricted semidefinite lower bounds. Their combinatorial lower bounds are not applied to Hubbard energies here.

OpenAI GPT-6 via Codex assisted with the derivation, literature search, writing and checks. The check diagonalizes the two-particle dimer and enumerates relabelings of the eight-vertex graph to test the mean and bounded-difference estimates.

## Reproduction record

- 2026-12-29T21:41:29+08:00 · Checked open and closed Physics Commons issues for PC-91283. Same-problem records include [#11285](https://github.com/OpenRSI-Foundation/physics-commons/issues/11285).
- 2026-12-29T13:42:31.483196+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `d32f355f67c7ea93295fd7ba23561538297d940b456725d1fdb4e310b0290715`
- Saved output SHA-256 `8164cfaeb9d25f04ba0e40203afe751127704f2642ff6e4782893fbec3ca8fd5`
