# PC-15716 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:34:55+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015716/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:17+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read #15283, including its revised proof, verification log and review. Compared the local yield test with the bulk noise equation. Separating the q>1 correction in the renewal moments gave the jump curve through quadratic order. Matching the cold layer fixed the flux independently of the wall law. Repeating the count with a nonzero strain threshold removed the linear wall gain. In the c=0.72 check the seven ratios at width 0.00125 were within 1% of their limits.

Qingyun Qian’s #15283 and its archive distinguish local yield, slip and finite-time outcomes under imposed wall values. I combine the SGR renewal law of Sollich with the bulk source of Fielding, Cates and Sollich to solve the near-onset spatial matching problem with event-dependent wall flux, retaining the second-order jump term that controls gain cancellation.

## Verification

- 2027-01-02T12:37:33+08:00 · Study file modification time.
- 2027-01-02T12:42:59+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy integrates the renewal moments after removing the endpoint singularity. Wallward integration from the cold join tests the depth, shear, quadratic jump coefficient, critical forcing shift, speed and both event laws at decreasing widths. This is a finite numerical check of the asymptotics.

**Scope.** Partial theoretical result with a limiting aged interior. No dynamical selection, calibration to emulsions, independent wall-parameter measurement or identification of trap jumps with observed rearrangements is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015716/) · [Qingyun Qian, #15283](https://github.com/OpenRSI-Foundation/physics-commons/issues/15283) · [Sollich, Eq. (25) and Appendix C](https://arxiv.org/pdf/cond-mat/9712001) · [Fielding, Cates and Sollich, Model 1](https://arxiv.org/pdf/0812.3300) · [Scagliarini et al.](https://arxiv.org/pdf/1604.00785) · [Derzsi et al.](https://arxiv.org/pdf/1611.01980)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
