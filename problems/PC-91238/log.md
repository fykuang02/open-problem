# PC-91238 research record

28 December 2026, UTC. Selected research notes.

- 10:59–11:14. Checked the public issues, records index and accepted-results list. Read [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091238/), [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11038) and [proof](https://github.com/DelicateNorman/frenkel-kontorova-width-order/blob/0eeeec02012fbd645c1d405fd328c6352671284c/proof.md). Searched for width ordering in the Frenkel–Kontorova staircase. [Classical staircase theory](https://doi.org/10.1088/0022-3719/16/13/012) supplies context.
- 11:16–11:21. Counted lag-two pairs in the lower word, keeping four end corrections. Using the positive fourth-order contribution but charging every higher coefficient for the full window gave a sufficient threshold of 33. Coupling only the intervals actually touched by each monomial improved the estimate.
- 11:22–11:24. Separated the fifth-order terms supported on neighboring sites. Checked 594 parameter families of the finite counts. The order-36 rational certificate including the analytic tail leaves a normalized lower bound above 3.07 for K at least 24. Run `python -B -I -X utf8 check.py`. No independent verification of every input theorem is claimed.

- 11:27. In a separate review, the count of translates meeting an endpoint required one additional term. The two innermost translates each have only one changed factor with power difference at most one. The resulting cost bound and threshold are unchanged. A direct expansion also tested the quartic and neighboring fourth-power products on 2,502 pairs of numerators with denominators up to 30.
