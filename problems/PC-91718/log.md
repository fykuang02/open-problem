# PC-91718 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:55+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17979) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:38+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

2027-01-02 Asia/Shanghai. At 00:29 the proposal and existing all-state query were checked. Around 00:30 and 00:40 the published diameter estimates and contiguous giant model were consulted. At 00:42 the multiscale proof was written and at 00:42:38 both exact enumerations passed.

Following Makowiec, Salvi and Sun’s giant-subtree reduction and kernel heuristic, the exterior error is reduced to O(log(n)/a) by conditional exterior path counting across nested levels. A simultaneous metric bound covers kernel paths selected dependently on the subdivision lengths.

## Verification

- 2027-01-02T00:44:11+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exhaustive checks passed on 125 weighted K5 trees for the exchange inequality and 3464 forests on a subdivided K4 with a pendant path for the retained-chain accounting.

**Scope.** The conjectured diameter exponent is equivalent to a square-root exponent for the retained kernel forest. Its law is not identified with an independent kernel spanning tree, and the square-root exponent remains open.

## Sources

[Original proposal #17979](https://github.com/OpenRSI-Foundation/physics-commons/issues/17979). [Makowiec, Salvi and Sun, Proposition 4.2, Lemma 4.3 and §5](https://arxiv.org/pdf/2410.16830v4). [Kúsz, Problem 1](https://arxiv.org/abs/2410.18269v2). [Ding, Kim, Lubetzky and Peres, Theorem 2](https://arxiv.org/pdf/0906.1839#page=3).

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
