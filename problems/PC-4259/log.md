# PC-4259 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:27:52+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004259/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:47+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the UD71 polarization table and (003) control, compared the tilted-loop proposal and decomposed the graphs by cycles. The oxygen-edge sum rule motivated adding radial currents. I tested the resulting triangular area integrals against a separate wire Fourier transform.

No same-problem submission was located. Building on the loop geometries of Yakovenko and Tang et al., I integrate the extended current paths, eliminate arbitrary face weights on the oxygen graph and derive a test for the enlarged graph that is independent of a common form factor.

## Verification

- 2027-01-02T11:31:35+08:00 · Study file modification time.
- 2027-01-02T11:40:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy independently integrates the bond currents along straight edges for 100 random networks in each geometry. It checks the axial relation, the (10L) amplitude and the polarization ratios, and compares angle conventions.

**Scope.** A classical current model for one layer. No microscopic stability proof, sensitivity-calibrated experimental exclusion or NMR reconciliation. I explicitly separate squared components and quoted angles in the Tang et al. preprint because their central values give different effective tilts.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004259/) · [Tang et al.](https://arxiv.org/pdf/1805.02063) · [Yakovenko](https://arxiv.org/abs/1409.2183) · [Bourges et al.](https://arxiv.org/abs/2103.13295) · [Bounoua et al.](https://arxiv.org/abs/2302.01870) · [He and Varma](https://arxiv.org/abs/1203.5864) · [Apical NMR](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.111.187003)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
