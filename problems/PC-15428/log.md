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

## Revision of [#13777](https://github.com/OpenRSI-Foundation/physics-commons/issues/13777#issuecomment-8206608308)

2026-12-30 17:55 +08:00 · Checked [Lezama et al.](https://arxiv.org/pdf/2102.11882), including the discussion of Fig. 1, the Fig. 2 caption and Eq. (14). Separated the initial transient from the late connected crossing in the opening and scope. The phrase “the other three exponents” in the earlier notes is superseded. This revision estimates none of the reported late crossing exponents.

2026-12-30T17:55:35+08:00 · Ran `python -B -X utf8 check.py` successfully. SHA-256 of the revised check and output files follows.

- 6a98e938a8be731ee871436ac0d5957c521afb005a35fc0d55d6055900e3d2d3
- ce0cbe7fda3a7f628bdbc39219f326c0b0de91d6d06ba08eae8d98f7c3f65753
