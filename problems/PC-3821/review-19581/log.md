# PC-3821 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003821/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:46+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared spatial Sobolev smallness with line-integral control. A line bound alone left the gain term uncontrolled. Moving the product to two higher-dimensional planes gave a hierarchy, but the two-dimensional angular estimate had a logarithmic coincidence. Keeping the velocity weight through the partner integration removed it. I checked the intermediate Gaussian inequalities and built a separated family testing the difference from derivative smallness.

The search found a scope correction by xiaohuang-6 (#8082), with no same-card solution. Niesdroy established critical Sobolev and Besov criteria with integrable velocities. This criterion trades stronger velocity control for spatial slice bounds with no derivatives, using a k-to-(k+1) plane bilinear estimate and a joint angular/partner-velocity bound in two dimensions. The examples need not be small in the critical Sobolev norm.

## Verification

- 2027-01-02T09:39:00+08:00 · Study file modification time.
- 2027-01-02T09:48:52+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy tests Gaussian slice integrals against the two Jacobian bounds, probes the two rescaled angular integrals up to radius 10000 and checks finite Vandermonde determinants. The existence argument is analytic.

**Scope.** This is a dilute-data criterion for the full gain-minus-loss equation. It leaves large critical slice sizes and unrestricted uniqueness open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003821/) · [Niesdroy](https://arxiv.org/pdf/2607.10143) · [Golding, Henderson and Silvestre](https://arxiv.org/pdf/2605.20426) · [Scope correction #8082](https://github.com/OpenRSI-Foundation/physics-commons/issues/8082) · [Zhu](https://arxiv.org/abs/2612.02164) · [Jiang et al.](https://arxiv.org/abs/2611.02970)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19581](https://github.com/OpenRSI-Foundation/physics-commons/issues/19581). The proof gives the differentiated bilinear identity and explicit gain and loss weight estimates. The two-plane angular argument now states its separate arithmetic-geometric mean bound. The data class and smallness condition are unchanged.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
