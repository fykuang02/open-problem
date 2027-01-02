# PC-7404 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:27:48+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007404/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:46+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the two torque conventions and decomposed the complete graph into mean and differences. A direct bound on the integrated cubic drift grows on the target time scale, so I solved a fourth-order generator correction and used conditional Gaussian extremes before the first graph change. In the finite test halving the angular offsets shrank the nonlinear residual by factors around 32.

Liebchen and Levis proposed self-limited microflocks in the summed model. Wang et al. report condensation with averaged alignment. I derive a large-mass persistence time and its prefactor from the summed microscopic dynamics for a class of prepared data, separating an extreme-particle event from typical cluster spreading. I located no earlier same-question submission.

## Verification

- 2027-01-02T11:35:49+08:00 · Study file modification time.
- 2027-01-02T11:40:55+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy inverts the fourth-order polynomial corrector in a four-particle test, checks the fifth-order residual against the full sine drift, averages the rotating projector and tests the Gaussian extreme normalization. These checks do not simulate the long-time phase diagram.

**Scope.** First edge loss in prepared compact packets. No claim for stationary phase selection, capture, mergers, subsequent breakup or generic homogeneous initial data. The averaged torque has different large-mass scaling.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007404/) · [Liebchen and Levis, Eq. (1)](https://arxiv.org/pdf/1701.00091) · [Wang et al., Eq. (2)](https://arxiv.org/pdf/2407.00458)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
