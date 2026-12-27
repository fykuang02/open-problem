# PC-12291 verification record

## Scope and provenance

I checked the [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012291/), the [earlier note and code](https://github.com/fykuang02/open-problem/tree/a30be852b0e8e7394e9ef87cacd01eda7c6fb433/problems/PC-12291), and local records of [Titov, #8684](https://github.com/OpenRSI-Foundation/physics-commons/issues/8684) and [Zhang and Cui, #9265](https://github.com/OpenRSI-Foundation/physics-commons/issues/9265). The comparison with [Titov's check output](https://github.com/DTitovAI/physics-commons-research/blob/75ad13d9a3037b210b6e58b32f55b2507ea1d4e8/pc-12291-puncture-bound/checks.txt) uses the previously recorded ranges. I did not rerun either external verifier. The earlier study's two-puncture estimate has the same asymptotic order as Titov's when the relative and absolute errors are put in the same units. This extension focuses on the strict disk.

The starting recurrence is the one underlying [Royle and Sokal, Appendix B](https://arxiv.org/pdf/1307.1721). I rederived the polynomial identities with the two endpoint colors fixed. Testing each denominator for zero winding allows induction from the constant initial ratio, avoiding reliance on the global convergence of the critical orbit.

## Construction and checks

The earlier code encloses a single integer power on each parameter arc. To handle an infinite set of branching factors I used intervals in reciprocal branching. The function of reciprocal branching has an integral logarithm near zero, giving a finite error on the unbounded tail. The new verifier evaluates a nearby integer power by repeated squaring with a bound on the accumulated logarithmic error. Direct integer powers are retained for small singletons.

I checked the translations in both ray tests, inclusion of both endpoints of each arc, the cover of the integer tail after splitting, the sign of the derivative in the complex argument and the count of roundings after expanding shared squares as a tree. The latter count matters because an early error gets raised to later powers. The two-coordinate floor error is accounted for even when the coordinate is negative.

Initial integer trials certified all branching factors at heights through 12 and then 20. To choose a subdivision rule, I compared refining by arc radius and reciprocal-branch width with two other relative thresholds. For height 20 the direct comparison needed 59,115 accepted cells, fewer than either variant. The final run increases the heights and uses the direct-power shortcut at small singleton branching factors. The procedure is deterministic and uses no external code or data.

Run `python -I -B -X utf8 check.py` with assertions enabled and compare [check_output.txt](check_output.txt). The proof requires the full traversal including the infinite upper endpoint. There is no extrapolation to larger heights. External checking of the argument and implementation remains appropriate.
