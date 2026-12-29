# Research record

2026-12-30T03:31:08+08:00 · Read the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090113/) and checked accepted results and all-state GitHub search for PC-90113. Compared the research target with the following existing solution(s) and related issues.

- [#1489](https://github.com/OpenRSI-Foundation/physics-commons/issues/1489) [PC-90113] Verifier: Exact finite hypercube balance inequalities across continuous activity ranges and strict-event jumps
- [#1340](https://github.com/OpenRSI-Foundation/physics-commons/issues/1340) [PC-90113] Solution: Completing the sharp cube balance estimate down to C/d
- [#1308](https://github.com/OpenRSI-Foundation/physics-commons/issues/1308) [PC-90113] Solution: Sharp order for balance down to C log(d)/d and a probability lower bound down to C/d
- [#1242](https://github.com/OpenRSI-Foundation/physics-commons/issues/1242) [New problem] What is the large-deviation cost of occupying both parity classes in the hard-core gas on the hypercube?

2026-12-30T03:35:14+08:00 · Read the uniform order estimates #1308 and #1340 and the question of Hadas and Peled. A bare counting of arbitrary holes incurs an entropy loss of order s log d at deficiency s. Instead extend to a maximal independent set, sample both sides to expose nearly all exterior sites, then pay one bit per residual deletion, since each decision spends at least one omitted vertex. Combine with Harper after parity projection. This route targets diverging activity, not a sharp fixed-activity constant.

2026-12-30T03:40:42+08:00 · Verified closure and budget inequalities on all subsets of one parity class through d=5. Checked the binomial boundary normalization and the strict-event construction. Kept t=log(1+lambda) in the error so no hidden relation between activity and dimension is needed.
