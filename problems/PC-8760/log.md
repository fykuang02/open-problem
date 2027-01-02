# PC-8760 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:35:05+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008760/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the accepted construction, activation lemma and ordered-path bound. Used rate differentiation and the edge variance constraint to estimate the off-diagonal mass. Combined a spatial moment estimate with the cube overlap formula and tested the inequalities by count-moment propagation.

[Qingyun Qian, #13644](https://github.com/OpenRSI-Foundation/physics-commons/issues/13644) introduced the two-continuation observable and proved the exponent for T = o(log r) bounded away from zero. Combining an attempt-count projection with the bounded nearest-neighbor slope gives a linear lower bound in place of the exponentially decaying one. The two-box estimate includes common times T = r^γ for 0 < γ < 1.

## Verification

- 2027-01-02T10:41:41+08:00 · Study file modification time.
- 2027-01-02T10:46:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Uniformization on a 2 by 2 periodic graph tests the conditional count moments, positivity, monotonicity and the projection and diagonal inequalities at six times. It is a finite check with repeated neighbors identified, separate from the asymptotic proof.

**Scope.** The same-time slope is distinct from changing both time and side. The dynamical regime beyond ballistic times, unconditional noise and the proposed roughness relation remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008760/) · [Qian, #13644](https://github.com/OpenRSI-Foundation/physics-commons/issues/13644) · [Pinned argument](https://github.com/QingyunQian/OpenProblemHunter/blob/07968be6d6200f42db5504559436bfdaa2af081f/problems/statistical/PC-008760-connected-growth-noise/proof.md) · [Challenge #7650](https://github.com/OpenRSI-Foundation/physics-commons/issues/7650) · [Gomes-Filho et al.](https://arxiv.org/abs/2402.15576)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
