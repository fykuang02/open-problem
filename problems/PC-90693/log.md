# PC-90693 · P3 research notes, 2026-12-31 (Asia/Shanghai)

Local exploratory work. The original interactive history, including the initial retrieval and tool outputs, remains separate. This is a concise timeline, not a session export. The times below are approximate, rounded to minutes.

- 16:43–16:45. Scope selected by the team for the open [P3 analytic block](https://openrsi.foundation/openrsi-physics/ising-3d/P3/). Looked up local sources and the public issue list, fetched the current page and sources by public GitHub and site endpoints after the site failed in the search interface. The P3 page showed 10 accepted results. Local source copies from this inquiry are private reference material. The project instructions and collection snapshot are under the sibling sources folder.
- 16:45. The latest #14835 already supplies a logarithmic comparison of the two edge deficits. Its Fourier weight ratio diverges in the tail. Pointwise replacement by a fixed coefficient cannot establish the hoped-for linear comparison. Read its mixed test alongside #14758. Checked #13267 and the further moment extension for overlap with the question of response orders.
- 16:46. At the internal scale that normalizes response two, the first deficit is positive while the second vanishes. The low-zero part must pay for the two positive terms, and the existing tail estimate applies there without any support hypothesis. An initial estimate with a zero-moment probability and Jensen suggested a larger exponential base, but lost a constant in the exponent.
- 16:47. Retain the mixed-test remainder instead. Expand it about the half-period and compare series with geometric powers. This yields an explicit finite-order bonus at orders above five. Web search on Lee–Yang, sixth cumulants, response hierarchies and high magnetic cumulants returned primarily the Jiang–Newman limit theorem and papers using cumulants to infer zeros.
- 16:48–16:49. A confluent three-row determinant implies strict convexity of the order-n increment as a function of the order-two increment. This avoids the loss for orders three through five and improves the exponential base. Confirmed the factorization reference and reviewed the project's session-retention and posting rules.

- 16:49–16:52. Wrote the main proof and independent derivations of the earlier Fourier signs and tails in the appendix. Confirmed [Jiang–Newman](https://arxiv.org/pdf/2210.03602), in particular the fixed-order convergence in equation (41). Also screened [Deger, Brange and Flindt](https://arxiv.org/abs/2006.15125) on high cumulants and zeros. No paper seen provides the finite-order convexity bonus. This search cannot exclude an unindexed or differently phrased precedent.
- 16:52–16:54. Wrote and ran a standard-library exact verifier. The Fourier constants, rational coefficient comparisons, the explicit crossover example, and six graphs through response index 16 passed. The graph tests compare against an upper estimate of the claimed lower bound to avoid approximating its nested inverse functions. Cross-checked broader GitHub searches for "Ising P3" in titles, "PC-90693" in recent issue bodies, and recent Lee–Yang titles. The latest relevant hit remained [#14835](https://github.com/OpenRSI-Foundation/physics-commons/issues/14835). Reviewed signs and series boundaries. No public posting or repository changes. The proposed result is analytic partial progress. It does not close the CFT target.

- 16:56–16:59. Corrected the zero-sum successive ratio to 153x/155 by log-convexity. Reoptimized the split at 1−2R/9, kept the second tail logarithm, and obtained the constant 2. Combined the two known constraints to get the best quadratic coefficient 1 over finite graphs. A strongly coupled path plus isolated spins shows optimality. Updated the rational envelope to q/8 and cited Jiang–Newman Theorem 1 for convergence of the edge.

- 17:00–17:02. Archived a second, independent four-site check for the revised inequalities. It computes the first zero from the magnetization polynomial. Its tests are separate from the proof of optimality.

## Independent pre-submission audit, 31 December 2026 (UTC)

10:29–10:38. The earlier mixed test itself improves when its scale is optimized. Section 5 compares against that maximum using a positive remainder and relates a family of finite-order bounds to the refined logarithmic edge constraint. Rechecked the fourth-order sign convention, low-side mass normalization, factor two in Jensen, convergence of the first zero, and the distinction between best constants over finite graphs and the cubic lattice. Compared the chain from #4769 through #14835. The latest targeted searches for high susceptibilities, sixth cumulants and Lee–Yang bounds yielded no duplicate of the strengthened comparison. The elementary quadratic corollary combines two earlier constraints. Its finite-graph optimality example is a separate step. The priority search is limited to accessible sources and public issue records.

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B verify.py
python -I -B check_edge.py
python -I -B opt.py
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
