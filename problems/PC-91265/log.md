# PC-91265 research record

Selected research and verification events. No full session trajectory is attached.

- 2026-12-29T21:30:24+08:00 — Retrieved the issue history for [Physics Commons, PC-91265](https://openrsi.foundation/openrsi-physics/commons/p/PC-091265/). I use the setting of [#11316](https://github.com/OpenRSI-Foundation/physics-commons/issues/11316), the sharp opposite-drive lemma of Yu in [#12291](https://github.com/OpenRSI-Foundation/physics-commons/issues/12291) and the sign-pair concatenation in [#13048](https://github.com/OpenRSI-Foundation/physics-commons/issues/13048), which treats at most one change per end. The weaker support bound in [#12361](https://github.com/OpenRSI-Foundation/physics-commons/issues/12361) is separate. Here two interfering histories are separated by a nonreal overlap ratio, followed by a parity argument for all prefixes.
- 2026-12-29T21:37:46+08:00 — Compared the opposite-drive bounds and the single-switch proof. Derived the sign factorization by prefix flips and tested the constraints over the binary field together with the noncoplanar overlap identity.

For the indirect gate problem see [Khaneja et al.](https://arxiv.org/abs/quant-ph/0605071) and the attaining middle-driven protocol of [Carlini et al.](https://arxiv.org/abs/1009.5968).

OpenAI GPT-6 via Codex assisted with derivation, source comparison, writing and the reproduction script. Python 3 with NumPy. This rules out one additional class of speedups. A coplanar triple of axes with two switches, more general interference from repeated changes, and smooth end controls are outside the unconditional restricted theorem. The full-control infimum remains open.

## Reproduction record

- 2026-12-29T21:41:26+08:00 · Checked open and closed Physics Commons issues for PC-91265. Same-problem records include [#12361](https://github.com/OpenRSI-Foundation/physics-commons/issues/12361), [#13048](https://github.com/OpenRSI-Foundation/physics-commons/issues/13048), [#11316](https://github.com/OpenRSI-Foundation/physics-commons/issues/11316), [#12291](https://github.com/OpenRSI-Foundation/physics-commons/issues/12291).
- 2026-12-29T13:42:27.908396+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `acb5e38ca79122ca6d2f79ef28baf628f09f2592c11173c7ffbdfdf6c88c1e58`
- Saved output SHA-256 `4fe3249cc1e022e8152ee2897da6fbc42223ec013796986fca0a7d747c6c74b8`
