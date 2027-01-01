# PC-91693 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:26:50+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15997) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:40+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the proposal, review and Wei's crossing conventions. Sorted walks by partial matching and varied the location of the change of sign among unmatched steps. Tested simultaneous unmatched positions. Restricted the moment count to odd positions after a parity check, computed the two-record coincidence sum and imposed macroscopic rank windows. Verified by enumeration and exact rational integration bounds. Checked the related weak-record method in the text of #2551 and added the comparison.

The review of #15997 gives a dynamic projection inequality and finite-size estimates. Zhang and Cui (#2551, PC-90261) use simultaneous weak records and conditioning for the opposite-crossing problem. Here the cut covariance formula, macroscopic rank constraints and the two-record second moment give a quantitative lower bound on endpoint memory.

## Verification

- 2027-01-02T01:40:21+08:00 · Study file modification time.
- 2027-01-02T01:41:12+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- All pairs of walk strings through nine increments using the literal graph definition. Verified the matching cuts, forced rectangles, covariance identity, first two moments for odd coincidences and a rational lower bound for the limiting coefficient.

**Scope.** The bound tends to zero. It neither proves a positive liminf of a_n nor rules out crossing decorrelation on every subcubic time scale.

## Sources

[Xiaotian Li, proposal #15997](https://github.com/OpenRSI-Foundation/physics-commons/issues/15997) · [OpenRSI review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15997#issuecomment-8253517354) · [Wei, Section 2.3 and Conjecture 3](https://arxiv.org/pdf/2610.03730v2) · [Zhang and Cui, proposal #2551 for PC-90261](https://github.com/OpenRSI-Foundation/physics-commons/issues/2551)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
