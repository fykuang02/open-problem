# Public research notes

2026-12-30T04:12:11+08:00 · Compared the [official card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090737/), the accepted catalogue and an all-state GitHub search for PC-90737. Prior A grades belong to the earlier results only.

- [#6264](https://github.com/OpenRSI-Foundation/physics-commons/issues/6264) [PC-90737] Solution: 3D hard-core bosons condense at every filling for beta >= 6000/(6-|mu|)^2, with n_0 >= (6-|mu|)/1250

2026-12-30T04:16:52+08:00 · Checked the statement and constants of #6264. Focus on the scale of the temperature near saturation and the infrared bound used for nonzero chemical potential.

2026-12-30T04:22:11+08:00 · Read #6264 Lemmas 3 and 4. Replace the per-site spin entropy cost by comparison to the ordinary bosonic heat trace, treating the zero mode separately. Positivity of the zero-mode double commutator gives a density floor even at the larger temperature scale. Test the scale T = 0.4 m^(2/3), with m the distance to saturation.

2026-12-30T04:26:32+08:00 · Closed the density and energy estimates on arbitrary sequences with Vm tending to infinity. The weighted momentum cutoff at 7/5 and temperature coefficient 2/5 leave a condensate fraction above 0.04 by the rational certificate. Retained the finite-size hypothesis and did not extrapolate to a sharp transition.

## 2026-12-31T00:31:00+08:00 · Review and parameter comparison

Following the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15071#issuecomment-8225025663), checked [Zenodo record 25616703](https://zenodo.org/records/25616703) and its 29-page main.pdf using the record checksum. Read [pp. 2–3](https://zenodo.org/records/25616703/files/main.pdf#page=2), [pp. 5–6](https://zenodo.org/records/25616703/files/main.pdf#page=5) and [pp. 13–14](https://zenodo.org/records/25616703/files/main.pdf#page=13). Theorem 1.3 establishes the prescribed-filling scale and successive limit. Equation (1.2) distinguishes the field distance from the condensate density. Lemma 2.1 already uses a free-boson entropy comparison.

## 2026-12-31T00:33:03+08:00 · Added density-based certificate

The density floor used alone with the earlier temperature condition would lose the field coefficient. Tested the actual minority filling as the small parameter, with product and vacuum trials and a kinetic energy share of 3/5. The entropy comparison then controls both energy and excess field. A bound on the square-root slope in the occupation estimate absorbs the excess-field term. Used floating-point quadrature formulas to select cutoff parameters and rational enclosures to verify them.

## 2026-12-31T00:34:56+08:00 · Final checks

Ran python -IB -X utf8 check.py. The new lower remainders rounded to eight decimals are 0.68204339, 0.05014065 and 0.00639800. Both conversions of field coefficients to density coefficients passed the strict rational comparisons. The finite test concerns the constants and local kernel, leaving the analytical estimates for review. OpenAI Codex assisted with the revision.
