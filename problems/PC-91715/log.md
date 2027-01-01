# PC-91715 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:55+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17976) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:38+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

2027-01-02 Asia/Shanghai. At 00:29 the proposal and existing all-state query were checked. Around 00:32–00:34 the cited lace bounds and coefficient asymptotics were consulted. By 00:36 the periodic grid and contact-correction proof was written. At 00:39:58 exact small lattice enumerations passed.

The complete-graph conjecture and spread-out subcritical results motivate the problem. A Fourier grid estimate from Hara’s bounds identifies the limiting pair-count measure for nearest-neighbor trees. A neighboring-leaf insertion then subtracts a strictly positive overlap term from the collision bound.

## Verification

- 2027-01-02T00:44:11+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact origin-rooted tree and torus counts agree after collision exclusion on the side-3 square torus through five edges. Rerooting and 1009 successor-link bounds passed.

**Scope.** No proof of profile convergence, matching positive-window upper bounds, or extension to all d > 8. The dimension restriction comes from the infinite-volume inputs.

## Sources

[Original proposal #17976](https://github.com/OpenRSI-Foundation/physics-commons/issues/17976). [Liu and Slade, Conjecture 1.4](https://arxiv.org/pdf/2412.05503v2#page=5) and [Theorem 1.3 of the companion paper](https://arxiv.org/abs/2412.05491v2). [Hara, Proposition 1.3 and Lemma 1.7](https://arxiv.org/pdf/math-ph/0504021). [Fitzner and van der Hofstad, §1.4](https://arxiv.org/pdf/1905.02785#page=9).

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
