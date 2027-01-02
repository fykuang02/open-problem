# PC-4657 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:44+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004657/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:03+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the Delaunay update and compared the prior count-versus-shape argument. Reduced a single basin to three empty caps, then bounded the sites that could generate a second triangle of sufficiently small area. Expanded at the three acute-domain corners and checked the coefficient by quadrature.

Qingyun Qian (#18681) separates count and geometry and gives a controlled collective counterexample. Using the actual planar iteration of Folena et al., I identify an explicit shape mechanism and bound the extra incoming triangles tightly enough to obtain the first density-dependent coefficient.

## Verification

- 2027-01-02T08:48:29+08:00 · Study file modification time.
- 2027-01-02T08:50:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Independent strip quadrature tests the cap formula and angle quadrature recovers the first correction for the single-triangle term. The estimate for larger basins is analytic.

**Scope.** The result is planar and concerns the left tail. It does not infer the bulk log-volume variance or a mechanism for narrowing in polydisperse soft disks.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004657/) · [Folena et al., planar iteration](https://arxiv.org/pdf/2410.05784) · [Suryadevara et al., soft disks](https://arxiv.org/abs/2409.12113) · [Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/18681) · [Qian, fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/88facea5b32843bee024ca09e3a01f6b53135fc5/problems/soft-matter/PC-004657-conditional-basin-tilt/submission/solution.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
