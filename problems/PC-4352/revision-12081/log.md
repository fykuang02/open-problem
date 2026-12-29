# PC-4352 research log

2026-12-28 UTC. Selected technical record. The problem has expert review.

- 11:40–11:41. Read the current card, accepted entry, prior issues and [#7170, fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7a8d459cba7967e35a2e3eb74e4fd8a5202e2795/problems/PC-004352-result/proof.md) with `Get-Content -Encoding UTF8`. A microscopic absolute bound loses the normalization needed at onset.
- 11:41–11:42. Checked the fluctuation proposal and considered moment tests in critical units. The escaping annulus at a putative early onset costs a power of the length against a vanishing thermal prefactor. The crossover is at order d+z. At z=2 the fluctuation comparison degenerates, motivating a separate Fourier shape test.
- 11:47–11:48. Verified [2310.16948, Eqs. (22)–(23) and Sec. 4.1](https://arxiv.org/pdf/2310.16948) and checked the scopes of [2208.05509](https://arxiv.org/abs/2208.05509), [2409.17242](https://arxiv.org/abs/2409.17242) and [2602.17638](https://arxiv.org/abs/2602.17638). Searched “Planckian retarded hydrodynamics equilibration time critical disordered fixed points spatial moment diffusivity 2026 z=2”. A single comparison at the thermal time avoids the vanishing prefactor if the same diffusivity applies from onset.
- 11:48:16. Ran `python -B -I -X utf8 check.py`. The exact lower and upper ratios in `check_output.txt` lie on opposite sides of 0.48. Tested three dimensions and the rescaled Gaussian moment factors.
- 11:49. Wrote the conditional comparisons and distinguished single-slice profile sharpness from a microscopic example. Neither the thermal tail estimate nor the nonzero marginal curvature follows here from the exponent alone.

## Review update, 2026-12-29 07:37 UTC

Compared [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12081#issuecomment-8175457744) with [Delacrétaz, Eqs. (20)–(23)](https://arxiv.org/pdf/2310.16948#page=11). Separated the assumed fixed-point power from the thermal tail hypothesis. Rechecked the normalization, removed the general threshold claim and added exact rational examples for moments as small as 1/8 and for the amplitude substitution. Re-ran the two-wave-number and isolated-profile checks.

This is a summary of checks and sources.
