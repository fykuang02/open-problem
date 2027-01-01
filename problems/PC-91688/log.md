# PC-91688 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T05:33:34+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15750) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T05:45:35+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

A direct truncation of Gaussian labels can lose logarithmic factors. I instead exposed one sum per interval and tested whether the later directed path stays inside or outside the paid cells through every subsequent sign choice. I checked the variance by counting visits to squares and transferred the upper bound by convexity. The lower bound only needs sign conditioning to extend past bounded labels.

[Denis Titov, #18135](https://github.com/OpenRSI-Foundation/physics-commons/issues/18135) gives the sharp Gaussian bounds and describes Shmalo’s tent construction. Here each decision uses a single sum over a tube and preserves its conditional reward for arbitrary later refinements. This establishes a non-Gaussian lower bound, with a convex comparison transferring the earlier Gaussian upper bound.

## Verification

- 2027-01-02T05:45:11+08:00 · Study file modification time.
- 2027-01-02T05:47:18+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact arithmetic tests worst-case margins for sample slopes, offsets and scales, and checks the expected positive sum of fair signs. These are finite diagnostics.

**Scope.** The matching upper bound uses #18135, pending review. The integrable class has only a lower bound here. No leading constant is identified.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15750) · [Ganguly, Ginsburg and Nam](https://arxiv.org/abs/2411.08018v3) · [Denis Titov, fixed proof and discussion of Shmalo’s geometry](https://github.com/DTitovAI/physics-commons-research/blob/2d807795211ef333db06e005b20c1bfcf21c8b1a/pc-91688/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
