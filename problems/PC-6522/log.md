# PC-6522 research record

27 December 2026 UTC. Edited log. No full session export is attached.

- 19:09–19:11. Read [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006522/), the Commons record, and issue search. No earlier submission for this number surfaced.
- 19:11–19:13. Read the [interface study](https://arxiv.org/abs/2408.08750) and [review](https://arxiv.org/abs/2411.06495) abstracts and checked experimental status against [the chiral device](https://arxiv.org/abs/2511.07640), [lifetime and HBT study](https://arxiv.org/abs/2410.17890) and [directional emission work](https://arxiv.org/abs/2604.06410). Searched for chiral arrays, retardation, endpoint response ratios and transmission zeros. The present calculation concerns site-to-site coherent responses. The search cannot establish priority.
- 19:12–19:13. Factored the two long cofactors using the directional propagation rule and integrated the logarithm after cancellation of the common resolvent denominator. Ran [check.py](check.py). A direct midpoint check near the logarithmic transmission zero missed the band-tail bound. Integrated the singular log term analytically and repeated the test, obtaining the [recorded values](check_output.txt). No device data were fitted.
- 19:13–19:14. Added the early population, eigenstate decay and conditional two-click comparisons, specifying separate preparations and calibration assumptions.

## Final local check

27 December 2026, 19:30–19:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced [the saved output](check_output.txt) after line-ending normalization. This is a local calculation, subject to independent review.
