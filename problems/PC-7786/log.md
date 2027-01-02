# PC-7786 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T16:35:53+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007786/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T16:46:54+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I inspected the reduced equations and the allowed angle couplings. Comparing individual vertices is coordinate dependent, so I differentiated a sound eigenvalue along its own characteristic. The density dependence of the off-diagonal product cancels, leaving a rotation term with opposite signs near parallel and transverse incidence. I used two variations of the stream multiplier and the disk filter as a separate numerical check. The coefficient at slope 0.22 was about −0.02363 and at slope 1 about 0.07202.

No same-card submission was found. The angular and density couplings are already present in the literature, including Chaté and Solon. I derive a scalar combination invariant under smooth field changes, obtain its noise-dependent angular zero from the discrete updates and compare it with Jentsch and Lee’s truncation.

## Verification

- 2027-01-02T16:48:55+08:00 · Study file modification time.
- 2027-01-02T16:49:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The 2D script uses a uniform angular noise interval, independent eigenvalue differences and angular quadrature of the discrete second variation, with the disk-filter series truncated after 12 terms. It tests the small-slope powers and first-order convergence over one unit of rescaled time.

**Scope.** The model uses fixed metric radius and independent axially symmetric angular noise satisfying the stated speed separation. The order of limits is high occupancy, then infinitesimal amplitude, then long wavelength. The stochastic fixed point and exponents at fixed density remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007786/) · [Jentsch and Lee](https://arxiv.org/pdf/2402.01316) · [Chaté and Solon](https://arxiv.org/pdf/2403.03804) · [Symmetry analysis](https://arxiv.org/pdf/2503.17064) · [Ikeda](https://arxiv.org/pdf/2402.05577) · [Review](https://arxiv.org/pdf/2607.02318) · [Ihle](https://arxiv.org/pdf/1501.03570) · [3D kinetic theory](https://arxiv.org/pdf/1805.03182) · [Fava, abstract](https://arxiv.org/abs/2609.28593)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
