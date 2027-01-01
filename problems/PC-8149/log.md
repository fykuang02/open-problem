# PC-8149 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:19+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008149/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:29+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the corrected variance with the lab-frame conservation form and expanded the normalized transition before integrating angles. The discrete response gradient suggested an oscillatory integral in the middle slice. I checked the treatment of branch cuts and separated the unweighted total-angle sector from the tilted one. The second issue search found #18696. I compared its regularization, extended the estimate to its comoving phase and net pair tilt, and checked the nonadjacent-site argument, including the small torus exception for collinear triangles.

Using the variance convention in #7656, I compare with Qingyun Qian’s [#18696](https://github.com/OpenRSI-Foundation/physics-commons/issues/18696), which already reconstructs responses and rules out division by the zeroth harmonic as a route to weak coupling. My added estimate bounds cancellations after integration, including for that submission’s pair tilt. It uses two nonadjacent sites and keeps the constant harmonics.

## Verification

- 2027-01-02T03:50:10+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Quadrature tests a one-step harmonic and its response. A separate four-site angular grid tests the normalization derivative, and a periodic example tests total drift cancellation. These are finite checks. Binary fields on side-three and side-four tori check the two-site selection.

**Scope.** Neither estimate controls the continuum flow or establishes Lifshitz scaling. The comoving rule can retain winding dependence. Iteration modulo total angle is proved only for the lab-frame model at unit weight.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008149/) · [Correction #7656](https://github.com/OpenRSI-Foundation/physics-commons/issues/7656) · [Flock divergence form](https://arxiv.org/pdf/2608.05805#page=11) · [Flock dynamics](https://arxiv.org/abs/2606.20552) · [Compact KPZ duality](https://arxiv.org/abs/1604.01043) · [Qingyun Qian, #18696](https://github.com/OpenRSI-Foundation/physics-commons/issues/18696) · [Comoving rule](https://github.com/QingyunQian/OpenProblemHunter/blob/acd0c34c820dcc6e7ef3d5e1dc28db5653851c04/problems/statistical/PC-008149-integer-current-response/submission/solution.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
