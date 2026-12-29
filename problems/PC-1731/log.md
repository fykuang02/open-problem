# PC-1731 research record

Selected events and methods, summarized rather than a transcript.

- 2026-12-29T21:30:18+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001731/) and looked up earlier work. [#4439](https://github.com/OpenRSI-Foundation/physics-commons/issues/4439) bounds boundary-MPS contraction error for fixed tensors. [#4880](https://github.com/OpenRSI-Foundation/physics-commons/issues/4880) discusses certification against a ground-energy reference. I give a variational error and resource bound by a different construction.
- 2026-12-29T21:41:18+08:00 — Derived the marked-history norm estimate and used spatial packing separately at each size scale. Checked the Boolean inversion with deliberately small thresholds and included sector handling in the trial-state construction.

I build on [Molnár et al., Gibbs states with PEPS](https://arxiv.org/abs/1406.2973) for cluster expansions and compression. See [Lee et al.](https://arxiv.org/abs/2208.02199) for the computational motivation and [fermionic tensor network cluster expansions](https://arxiv.org/abs/2602.22113) for related work.

OpenAI GPT-6 via Codex assisted with the derivation, literature search, writing and checks. The script checks the cluster inversion on a tiny noncommuting system at deliberately severe cutoffs. It does not test a polynomial scaling hypothesis.

## Reproduction record

- 2026-12-29T21:41:33+08:00 · Checked open and closed Physics Commons issues for PC-1731. Same-problem records include [#4880](https://github.com/OpenRSI-Foundation/physics-commons/issues/4880), [#4439](https://github.com/OpenRSI-Foundation/physics-commons/issues/4439).
- 2026-12-29T13:42:32.821872+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `10c1e4b8cbfa5161d650bec684bbe25ca522e01755c0a211d6fb3c7fd954a929`
- Saved output SHA-256 `25d8f5b9f6602dbdf301b27e9d328cbf88be702fc7673e7a1e5911a2a8559f3c`
