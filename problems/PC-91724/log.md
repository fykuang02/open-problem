# PC-91724 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:56+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17989) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:39+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

2027-01-02 UTC+8. At 00:29–00:34 read the card, proposal and published uniqueness criterion. At 00:35 wrote the directional-variance comparison and a separate rotation estimate. At 00:35:49 ran python -B check.py. All tests passed. The finite checks cannot decide uniqueness beyond the criterion.

Remove the small-hole mass restriction m² > 4(N−1) of Proposition 6.2 by bounding the variance of a Lipschitz observable and a directional fluctuation separately. Existence uses Proposition 6.1.

## Verification

- 2027-01-02T00:35:33+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script evaluates the Hessian from a planar noncentral chi-square series at 32 parameter choices and checks shell counts through radius 15.

**Scope.** Uniqueness for the complementary radii is open here. Rotation invariance alone cannot exclude distinct radial or relative-angle statistics.

## Sources

[Xiaotian Li, proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17989) · [Korzhenkova and Sepúlveda](https://arxiv.org/pdf/2509.21538#page=31) · [Pei](https://arxiv.org/abs/2609.30330)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
