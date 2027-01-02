# YM-C10 · Redacted research record

2 January 2027, UTC+08. Times are approximate, grouped by work interval. This is a summary of the research steps and reproducible checks. Account data, machine paths and private conversation are omitted.

| Time | Work and observations |
|---|---|
| 03:26–03:28 | Reviewed the block, the public issue history and the accepted interval in [#15438](https://github.com/OpenRSI-Foundation/physics-commons/issues/15438). Retrieved the linked proof files at revision 1f910489ae49a7e9b8a3d83786521d0e6a771204. Checked the arithmetic by replaying the upper, flux, endpoint and opposite tests during the investigation. Their outputs agreed with the recorded files. |
| 03:28–03:33 | Parallel work on the score, support and pressure arguments. Explored polynomial lifts, the defect dual polynomial and exponential tilting for the residual simplex coordinates. A preliminary lower calculation using the previous score ceilings and a same-slice comparison reached 0.97180. On the upper side, optimized a second frame on each exterior link with a smoothed objective and rounded the weights. |
| 03:33–03:37 | Derived a separate cross-slice evaluation for mixed derivatives using distinct links. Checked which runs share flipped letters. Four patterns would spend three RMS bounds. Kept two and bounded the third trace by one. Tested both contraction orders by direct two-color sums. Generated additional eight-edge stencils from uniform starting weights. |
| 03:37–03:40 | Replaced earlier numerical score inputs by the seven new stencils. Checked the 112 contour products, all 72 mixed patterns, the integral upper sum and both elimination gaps. The improved lower cutoff was 0.97188. Removing the new saving failed the bond test. Removing the second-frame weights failed the upper test even at 0.974955. |
| 03:40–03:42 | Checked the varying-coupling margins and the volume-first interpretation. Simplified the rectangular argument using the unitary orientation estimate and two direct comparisons of partition functions. Replayed the independent arithmetic scripts and checked the public issue list again. |

The explorations used Python, NumPy and SciPy. The released verifiers use only Python's standard library. The numerical optimizers select candidates only. The proof uses explicit weights and inequalities. The full session is retained separately.
