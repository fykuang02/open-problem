# PC-6522 research record

27 December 2026 UTC. Edited log. No full session export is attached.

- 19:09–19:11. Read [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006522/), the Commons record, and issue search. No earlier submission for this number surfaced.
- 19:11–19:13. Read the [interface study](https://arxiv.org/abs/2408.08750) and [review](https://arxiv.org/abs/2411.06495) abstracts and checked experimental status against [the chiral device](https://arxiv.org/abs/2511.07640), [lifetime and HBT study](https://arxiv.org/abs/2410.17890) and [directional emission work](https://arxiv.org/abs/2604.06410). Searched for chiral arrays, retardation, endpoint response ratios and transmission zeros. The present calculation concerns site-to-site coherent responses. The search cannot establish priority.
- 19:12–19:13. Factored the two long cofactors using the directional propagation rule and integrated the logarithm after cancellation of the common resolvent denominator. Ran the original check.py. A direct midpoint check near the logarithmic transmission zero missed the band-tail bound. Integrated the singular log term analytically and repeated the test, obtaining the [recorded values](check_output.txt). No device data were fitted.
- 19:13–19:14. Added the early population, eigenstate decay and conditional two-click comparisons, specifying separate preparations and calibration assumptions.

## Final local check

27 December 2026, 19:30–19:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced the original saved output after line-ending normalization. This is a local calculation, subject to independent review.

## Revision for [#12010](https://github.com/OpenRSI-Foundation/physics-commons/issues/12010#issuecomment-8174454671)

29 December 2026 07:39 UTC. The entries above refer to the [original version](https://github.com/fykuang02/open-problem/blob/c92b1a6b210d580777d7c69e69f4974d23b19706/problems/PC-6522/log.md).

Checked [Sheremet et al.](https://arxiv.org/pdf/2103.06824), especially the single-site transmissions on page 29 and the chiral transfer matrix on page 43. Distinguished the existing determinant relation from the site coupling factors and the logarithmic integral. Added a separate product of 2 by 2 transfer matrices with arbitrary reciprocal segment phases and tested its determinant against the product formula in the seeded examples.

Run `python -B -I -X utf8 check.py` here to reproduce the [revised output](check_output.txt). The checks are finite diagnostics.
