# Research record

2026-12-30T03:31:08+08:00 · Read the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090400/) and checked accepted results and all-state GitHub search for PC-90400. Compared the research target with the following existing solution(s) and related issues.

- [#3546](https://github.com/OpenRSI-Foundation/physics-commons/issues/3546) [PC-90400] Solution: Sharp curvature of jamming probabilities on every open two-row ladder
- [#3559](https://github.com/OpenRSI-Foundation/physics-commons/issues/3559) [Solution review] #3546 — PC-90400: the length-five minimum and a uniform gap for all other triples
- [#3432](https://github.com/OpenRSI-Foundation/physics-commons/issues/3432) [Newly posed problem] Is the curvature of jamming probabilities on a two-row ladder smallest at length five?

2026-12-30T03:35:14+08:00 · Read the run factorisation in #3432 and #3546. The layer average does not test the distribution among labelled patterns. Examine random choices within one layer, where the gap sensitivity is the difference between arithmetic and geometric means of products of run weights.

2026-12-30T03:40:42+08:00 · The largest-priority recursion gives interior weights 1/4, 1/6, 1/8. Non-affinity gives a strictly positive overlap exponent after projecting out the total run length. Exact greedy enumeration through n=9 matched every pattern. Truncation experiments at 70 and 120 terms are diagnostics only.
