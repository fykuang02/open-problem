# PC-90556 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T02:28:11+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/4115) with an all-state GitHub issue search. No earlier accepted solution appeared in the catalogue snapshot for this problem.
- 2027-01-02T02:39:08+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the full-field question and compared the perturbative effective term with the physical Zeeman perturbation. I used a local anti-Hermitian generator adapted to a zero-field flux eigenvector, bounded its second energy derivative by overlap counting, and iterated a separated-spectrum equation over defect shells. I checked the physical bond-to-pair map directly.

Kitaev's effective Hamiltonian motivates the cubic scale. I treat the actual Zeeman operator, proving an extensive second-order variational energy gain and a flux-shell operator norm recursion without assuming a zero-field vortex gap. Direct restriction to few bare defects even misses an extensive amount of energy.

## Verification

- 2027-01-02T02:31:04+08:00 · Study file modification time.
- 2027-01-02T02:42:08+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact Pauli commutation and distinct pair flips are tested on tori of side 6, 12 and 18, along with the numerical constants. There is no extrapolation of spectral gaps.

**Scope.** The bound allows a dressed effective theory. It does not prove the three-state degeneracy or the cubic lower gap. Constants are very small.

## Sources

[Liang Yan, proposal #4115](https://github.com/OpenRSI-Foundation/physics-commons/issues/4115) · [Kitaev, Sections 4–6](https://arxiv.org/abs/cond-mat/0506438)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
