# PC-91726 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:26:49+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17991) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:40+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the quadratic and general statements in the cited work, then differentiated both moments before symmetrizing on the ordered half-plane. The derivative ratio chooses a different center at each start. I used the derivative weights again to control the test variance, including arbitrarily distant starts, and checked the smoothing bound by a predictable noise shift.

Papagiannouli, Romito and Settecasi give the general window and a quadratic deterministic-start theorem. A lower bound on the derivative determinant of the first two output moments supplies a centered quadratic separation test for asymmetric nonlinear scalar factors. The potentials can differ and the remaining block can be fully interacting.

## Verification

- 2027-01-02T01:32:12+08:00 · Study file modification time.
- 2027-01-02T01:41:12+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Ten-node Gauss-Hermite product quadrature tests both inequalities through five steps for an asymmetric potential on eight input points. This is a consistency check only.

**Scope.** The proof needs sufficiently many independent scalar factors after one orthogonal change of coordinates. It does not settle Conjecture 5.1 for fully coupled targets.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17991) · [Papagiannouli, Romito and Settecasi, Conjecture 5.1](https://arxiv.org/abs/2612.45645v1)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
