2026-12-24T11:05:29.5769264Z Reviewed the pure bilinear exception after the six patterns in Sengoku and Watanabe. Try leading strings with transverse ends and a longitudinal spine. Their coefficient is a four-component recurrence. A quadrupole on the first site can be propagated until a forced extra spin-raising letter at the penultimate site makes right extension impossible.
2026-12-24T11:05:53.3107536Z For signs a,b the highest coefficient obeys b C_i + a C_(i+d)=0 at stride d. The rank-two defect gives d_1=-C_i/2, d_2=-(2+[a=-b])C_i/2 and then d_l=d_(l-1)-C_i/2. At the terminal slot d_l must vanish. In the third-neighbour case the off-stride endpoints survive every partial extension and are killed by projection. Shared three- and one-step edges tie the residual bond coefficients together.
2026-12-24T11:11:18.0204939Z Checked the angular momentum commutators and the short-range rank recurrence. The third-neighbour coefficient locking uses the span-four and span-five equations after removal of all longer terms. Kept N at least 12 there to separate supports on the ring.

2026-12-24T11:26:20.847+00:00  The original size restriction left a narrow gap near half the ring. Comparing the largest circular gaps isolates the only two- and three-letter obstructions. One extra probe for each sparse support eliminates them. Added enumeration through N=29 and checked a range-three swap exception on the eight-site complete bipartite graph.

2026-12-24T11:26:22.038+00:00  Repeated python -I -B -X utf8 check.py after incorporating these checks. Passed. See [output](output.txt).

2026-12-24T11:28:04.039+00:00  Extended the short-ring analysis using unique-parent elimination and weighted local commutators. Rechecked the list of residual supports and distinguished repeated-diameter and equal-weight exchange graphs. The resulting short exceptions do not give charges at fixed range for growing system size.

2026-12-24T11:28:05.257+00:00  Repeated python -I -B -X utf8 check.py after incorporating these checks. Passed. See [output](output.txt).

## Independent check

At 2026-12-24T19:03:09+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-009483/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:17+08:00 to 2026-12-24T19:28:18+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
