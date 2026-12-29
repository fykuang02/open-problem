# PC-90684 research record

Selected events from the research session. This is a summary.

- 2026-12-29T21:29:36+08:00 — Retrieved issue history for the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090684/). For [#5321](https://github.com/OpenRSI-Foundation/physics-commons/issues/5321) this extends the Gaussian spanning-tree and order-of-heights argument of [#5562](https://github.com/OpenRSI-Foundation/physics-commons/issues/5562). The latter proves a lower bound on the product of three enlarged radii for the full mesh. The logarithmic occupancy estimate and the all-subsets determinant statement require keeping the ill-conditioned faces and controlling thin slabs.
- 2026-12-29T21:35:13+08:00 — Decomposed all but a boundary strip into spanning-tree anchor families. Binned by projection condition, kept the type entropy in the factorial estimate, then used a separate slab bound to remove enlargement of the principal radii. Ran the accompanying script with Python 3 (standard library). Exit code zero. The finite checks validate the tree attachments for all residue classes and the conditioning algebra for a sample of nonsingular projected matrices. They do not estimate the constants of the large-deviation bound.

See [the proof of the 2/3 bound](https://github.com/QingyunQian/OpenProblemHunter/blob/3b40c5c5e5bb77dd9fd08254dd8d76ede6558c31/problems/PC-090684-result/proof.md) and [Bowick et al. on impenetrable plaquettes](https://arxiv.org/abs/cond-mat/0006383).

OpenAI GPT-6 via Codex assisted with derivation, issue lookup, writing and checks. The bound applies to arbitrary subsets, with an exponential penalty in the reciprocal mass fraction. It does not increase the global 2/3 exponent lower bound, prove tightness at that exponent or establish flatness.

## Reproduction record

- 2026-12-29T21:41:36+08:00 · Checked open and closed Physics Commons issues for PC-90684. Same-problem records include [#5562](https://github.com/OpenRSI-Foundation/physics-commons/issues/5562), [#5321](https://github.com/OpenRSI-Foundation/physics-commons/issues/5321).
- 2026-12-29T13:42:33.064246+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `fa6896f81a366c6d9c76b887374bf122983c52f172ac014e2b7696d26c4e078e`
- Saved output SHA-256 `538f99b3f53de41b80bbef2ca89a4895630b5266df184cb0ea653eed100fab9d`
