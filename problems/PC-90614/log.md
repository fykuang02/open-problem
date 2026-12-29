# PC-90614 research record

Selected events and methods, summarized rather than a transcript.

- 2026-12-29T21:30:24+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090614/) and looked up earlier work. [Proposal #5014](https://github.com/OpenRSI-Foundation/physics-commons/issues/5014) fixes the collision equation. [#5943](https://github.com/OpenRSI-Foundation/physics-commons/issues/5943) obtains the initial kinetic slope for general data on a shorter time scale. [#13036](https://github.com/OpenRSI-Foundation/physics-commons/issues/13036) treats weak collision closure and the remaining non-Wick source. I instead control the full evolution for a stationary kinetic family by an entropy estimate.
- 2026-12-29T21:39:37+08:00 — Compared the short-time and collision-closure results. Derived the conditional double-occupancy concentration inequality and checked the all-time bound in a two-mode quench.

For the kinetic background see [Lukkarinen](https://arxiv.org/abs/1712.06290) and [Hubbard–Boltzmann well-posedness](https://arxiv.org/abs/1212.2575). The conditional count argument uses the [determinantal Bernoulli representation](https://arxiv.org/abs/math/0503110), derived below in finite volume.

OpenAI GPT-6 via Codex assisted with the derivation, literature search, writing and checks. Exact diagonalization on a small periodic free band with local Hubbard interaction tests the normalization, energy identity and both entropy inequalities. The proof is uniform in the volume.

## Reproduction record

- 2026-12-29T21:41:29+08:00 · Checked open and closed Physics Commons issues for PC-90614. Same-problem records include [#13036](https://github.com/OpenRSI-Foundation/physics-commons/issues/13036), [#5943](https://github.com/OpenRSI-Foundation/physics-commons/issues/5943), [#5014](https://github.com/OpenRSI-Foundation/physics-commons/issues/5014).
- 2026-12-29T13:42:31.638655+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `cbc32f916cd87806cf9a39eda14d1021d8150c42decbcab4fb061fc9fc1b4fb9`
- Saved output SHA-256 `3ee5f8b4c68bc2e293734ed815432406debb54e2b96b4176265b63d73e95f537`
