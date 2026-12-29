# PC-91276 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:57:34+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091276/) or its public issue history for comparison. [Zhang and Cui, #11173](https://github.com/OpenRSI-Foundation/physics-commons/issues/11173) derive the projector at small momenta and a pointwise infinite-volume dipole with an extra third moment and mode matching. [#12414](https://github.com/OpenRSI-Foundation/physics-commons/issues/12414) gives an absolute scalar trace estimate. Here the traceless tensor survives, and its absolute mass grows logarithmically for a nonzero limiting amplitude.
- 2026-12-29T13:10:54+00:00 — Separated the constant mode and applied second differences to localized frequency annuli. Checked the reciprocal-grid projector, real inverse transform, cell volume and zero-mode normalization on three tori.

Inputs from the [fixed circulation analysis](https://github.com/DelicateNorman/spin-ice-circulation/blob/c185208ed878a4ad7b316b7ad231f4953b62d446/proof.md). See [Isakov et al.](https://arxiv.org/abs/cond-mat/0407004) for dipoles and [Jaubert et al.](https://arxiv.org/abs/1204.6266) for sector fluctuations.

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 with NumPy. This gives a conditional tensor tail and amplitude test without a third absolute moment. It does not prove the circulation tail itself, pointwise decay under that tail, or agreement with the winding mode.

## Reproduction record

- 2026-12-29T21:11:35+08:00 · Checked open and closed Physics Commons issues for PC-91276. Same-problem records include [#11173](https://github.com/OpenRSI-Foundation/physics-commons/issues/11173), [#12414](https://github.com/OpenRSI-Foundation/physics-commons/issues/12414).
- 2026-12-29T13:12:20.647101+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `a60caf88128a0b60280962a34ac4f6f12135582e97190a990797718d61cbdc9c`
- Saved output SHA-256 `fd54a1f20b6cb534b1607dadc7dd6a274761770453805aad6d02bb593feea8df`
