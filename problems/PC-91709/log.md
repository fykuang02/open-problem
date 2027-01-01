# PC-91709 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:53+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17970) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:37+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

Constructed the positive path representation, tested removal of boundary rows and columns, and converted a free-energy difference into a bound on any visit to the empty diagram. The first finite-box estimate missed the extra Δ/2 diagonal at the staircase. Corrected the linear term and checked the boundary correction in the finite enumeration. Checked the sign in Stéphan's evolution convention.

The estimates come from deleting rows and columns in a positive loop representation and controlling an interior return to the vacuum. They hold in the easy-axis regime discussed as open by Jordan and Abanov. The imaginary-time sign matters when comparing with Stéphan.

## Verification

- 2027-01-02T00:36:48+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- All 4,706 spin configurations and 31,182 directed exchanges through 14 sites, plus walk counts through order 12.

**Scope.** The transport and confinement bounds do not determine a half-filled plateau on arbitrary off-center subintervals.

## Sources

[Xiaotian Li, proposal #17970](https://github.com/OpenRSI-Foundation/physics-commons/issues/17970) · [Jordan and Abanov, p. 22](https://arxiv.org/pdf/2612.48793#page=22) · [Stéphan, Eqs. (1)–(3)](https://arxiv.org/pdf/2112.12092#page=5) · [Return probability after a quench](https://arxiv.org/abs/1707.06625)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
