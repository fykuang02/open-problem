# PC-15428 research record

Selected research and verification events. No full session trajectory is attached.

- 2026-12-29T21:30:24+08:00 — Retrieved the issue history for [Physics Commons, PC-15428](https://openrsi.foundation/openrsi-physics/commons/p/PC-015428/). Qian's [#9933](https://github.com/OpenRSI-Foundation/physics-commons/issues/9933) separates the early connected crossing from the late minimum numerically and tests depth equalization. I give a volume-uniform first-root inversion, derive a conditional coefficient and test the response residual separately.
- 2026-12-29T21:40:11+08:00 — Derived the uniform local expansion and trace-matched coefficients including the off-diagonal exchange. A preliminary energy check omitted the exchange contribution and failed. The corrected test uses the exact product-state variance and separate trace identities. Ran the finite-size residual check at three sizes.

I use the connected observable in Eq. (7) of [Lezama et al.](https://arxiv.org/abs/2102.11882). Related detection questions include [many-body chaos detection](https://arxiv.org/abs/2401.01401) and [single-site measurements](https://arxiv.org/abs/2505.05572).

OpenAI GPT-6 via Codex assisted with derivation, source comparison, writing and the reproduction script. Python 3 with NumPy, SciPy and threadpoolctl. The uniform local expansion needs no thermalization hypothesis. The plateau asymptotic assumes central-state selection, a quadratic diagonal-response residual and vanishing summed local memory. It does not establish those assumptions, the other three exponents or the timing of a late spectral dip.

## Reproduction record

- 2026-12-29T21:41:29+08:00 · Checked open and closed Physics Commons issues for PC-15428. Same-problem records include [#9933](https://github.com/OpenRSI-Foundation/physics-commons/issues/9933).
- 2026-12-29T13:42:30.194710+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `6a98e938a8be731ee871436ac0d5957c521afb005a35fc0d55d6055900e3d2d3`
- Saved output SHA-256 `8df7aff14735e98fe679dd8de47fee6ec71b5a8a731f29752b00b3b5a42a723b`
