2026-12-24T13:53:12.0281637Z Use the exact finite-volume Lieb-Liniger split and retain the sector of total momentum zero. Compare a symmetry-resolved statistical ensemble with the energy-block time average. The one-particle sector in a balanced pair gives an exact test of reversed momenta.
2026-12-24T14:08:20.4978414Z For N=2 use three pre-split interacting relative modes. The contact form makes all populations after a coupling change samples of one rational function. Five free-sector projectors and a restricted inversion give a fixed ensemble. For N>=3 an alternative real two-mode Fock family allows two scalars plus inversion.
2026-12-24T14:10:14.4273609Z Used three free and two interacting projectors instead of five free ones to reduce extrapolation in the interpolation test. Across 45 trials and 91 spatial points, curve differences from explicit reversal blocks were below 2e-9 at the common cutoff. The omitted probability is bounded independently by a second-moment estimate.

## Independent check

At 2026-12-24T21:49:57+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-002231/), contribution index and GitHub searches were checked. The search returned 1 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T22:15:29+08:00 to 2026-12-24T22:15:30+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).

## Revision 2

In response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6825#issuecomment-8050166360) I classified the work as a partial result. I rechecked the observables and coupling change in [Kaminishi et al.](https://arxiv.org/abs/1410.5576) and the degeneracy discussion in [Mori et al.](https://arxiv.org/abs/1712.08790), Section 5.9.4. The amended scope separates the three interacting modes for two particles from the two noninteracting Fock states for larger particle numbers. The latter require precomputed full energy blocks. The interacting ground-state preparation at those larger sizes remains open. The calculation and test parameters are unchanged.

From 2026-12-25T05:43:24.691318Z to 2026-12-25T05:43:28.139130Z I ran `python -I -B -X utf8 check.py` in the problem directory. The command exited successfully and reproduced [output.txt](output.txt) line for line. The original research trace is unchanged.
