# PC-10363 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:27:57+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010363/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:45+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the two orders of limits and traced the role of rotation invariance in the prior moderate result. Replaced stationarity by a smooth average over admissible translations. A configuration-dependent choice required simultaneous bounds, so I estimated the cost derivative along the pulled-back collar field and used high moments before selecting from a net. I tested the composition formula in a nonuniform chart.

[曹皓玮, #16059](https://github.com/OpenRSI-Foundation/physics-commons/issues/16059) establishes the general lower bound with the particle limit first, and joint moderate bounds for radial models at 0 < β < 2. I use that work's local estimates and annular transport. Averaging in coordinates preserving the density and bounding the composition cost for a polynomial list of translations yields a joint lower bound in general traps in the stated subrange.

## Verification

- 2027-01-02T11:40:46+08:00 · Study file modification time.
- 2027-01-02T11:40:55+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- On twelve point configurations the program tests a nonuniform chart, density preservation and the score pullback by independent differentiation. Rational arithmetic checks the scale conditions at 249 exponents. The local probability estimates are analytic.

**Scope.** No general probability upper bound or sharp constant. The method needs α > 3/4 and incurs an arbitrarily small loss in the exponent. It relies on the cited local inputs from #16059.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010363/) · [曹皓玮, #16059](https://github.com/OpenRSI-Foundation/physics-commons/issues/16059) · [Pinned estimates and transport proof](https://github.com/gitchw/physics-commons-contributions/blob/de6d90b964ce59e03835c7e0aaddc0f5a8ab2a95/pc10363/proof.md) · [Armstrong and Serfaty, local laws](https://arxiv.org/pdf/1906.09848v3) · [Thermal approximation](https://arxiv.org/pdf/1912.13018v5)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
