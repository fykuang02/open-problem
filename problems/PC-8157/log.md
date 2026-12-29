# Research record

2026-12-30T03:31:08+08:00 · Read the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008157/) and checked accepted results and all-state GitHub search for PC-8157. Compared the research target with the following existing solution(s) and related issues.

- [#6996](https://github.com/OpenRSI-Foundation/physics-commons/issues/6996) [PC-8157] Solution: A uniform gap for both periodically restarted hard-square trees

2026-12-30T03:32:44+08:00 · Read Scott–Sokal Example 8.8 and #6996, particularly the distinction between a depth-k leaf and an earlier trap. A comparison of arbitrary longer and shorter blocks cannot simply assume more depth is better. Test a last-entry construction into a square around a suffix root. The old history outside can be replaced by a straight ray through that same last entry, which can only increase the depth-boundary message. For the literal all-leaves convention this comparison is unavailable. Test a deeper independent integer suffix obstruction there.

2026-12-30T03:35:14+08:00 · The test at 0.113 with depth 11 did not force a pole, and the same difficulty persisted for the most blocked relative order at 0.1142 with depth 12. At 0.11425 all nine straight-ray suffixes reached the cap. The certificate also verifies every smaller depth including 12. For the limit at a fixed order use joint rescaling of activity and terminal weight. The first term depending on the boundary has degree at least m+1.

2026-12-30T03:42:49+08:00 · Rechecked the rotation and reflection quotient, including a separate test of k equal to 12 so every suffix has an incoming direction. For the limit proof, comparison with a zero-input tree at the intermediate activity avoids any assumption about monotonicity of the restart threshold.
