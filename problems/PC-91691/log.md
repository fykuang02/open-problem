# PC-91691 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:26:50+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15878) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:42+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the revised problem and the cited pinned manuscript. Separated the growing-radius hole estimate from the particle-void estimate. Replaced the sequence of good boxes by conditioned walks with a supply cap imposed one smoothing interval earlier. Tracked the discarded supply, parity, likelihood transfer and all scale-dependent errors. Ran exact finite checks.

Shmalo proves the qualitative comparison and discusses a rate for a prescribed hole radius. I cap the number of source particles per cell before smoothing, control the discarded excess by a Lipschitz variance estimate, and average conditioned paths to obtain a rate for the random-distance comparison.

## Verification

- 2027-01-02T01:32:39+08:00 · Study file modification time.
- 2027-01-02T01:41:12+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Enumerated 18,435 admissible five-step bridges in four dimensions with correlated test obstacles, verified the truncation inequality on 1,296 pairs of counts and checked the power balance.

**Scope.** The bound is too weak to imply a strictly positive exponent on the requested scale. Existence and value of the limit remain open here. I use the preprint density inputs without independently reproving them.

## Sources

[Xiaotian Li, proposal #15878](https://github.com/OpenRSI-Foundation/physics-commons/issues/15878) · [Y. Shmalo, pinned preprint, density and particle estimates](https://github.com/yspennstate/the-nearest-car-and-the-nearest-free-spot-in-critical-parking/blob/17b72652ebe6d0da60fa373be47ee04f26e86b4c/paper/main.tex#L258-L497) · [Bou-Rabee and Panagiotis, Lemma 2.3](https://arxiv.org/pdf/2609.02820v1)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
