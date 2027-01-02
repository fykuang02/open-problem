# PC-2645 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:34:56+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002645/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:15+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the card and the fixed proof in #5500. Replaced its initial ball isolation by a synchronous tube graph. Bounded close, fast interactions by a projected impulse, and grouped slow particles for a moving-frame energy estimate. Integrated the external relative forcing conditionally on successful pair data and checked the power constraints.

Qingyun Qian and Huai-Ming Yu [#5500](https://github.com/OpenRSI-Foundation/physics-commons/issues/5500) established divergence for γ > 7/5. I retain their final two-body bootstrap and free-pair counting. The new range 4/3 < γ ≤ 7/5 uses sparse synchronous trajectory encounters, separate impulse and velocity-group energy estimates, and a conditional relative-force integral.

## Verification

- 2027-01-02T12:42:53+08:00 · Study file modification time.
- 2027-01-02T12:42:58+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks strict exponent inequalities with exact rational arithmetic for four choices of γ and verifies the two limiting equalities. No particle simulation is used.

**Scope.** The range 1 < γ ≤ 4/3 is open here. The conclusion concerns a supremum and gives no obstruction to weak Vlasov convergence.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002645/) · [Kiessling, background](https://www.researchwithrutgers.org/en/publications/the-microscopic-foundations-of-vlasov-theory-for-jellium-like-new/) · [Qian and Yu #5500](https://github.com/OpenRSI-Foundation/physics-commons/issues/5500) · [Fixed earlier proof](https://github.com/QingyunQian/OpenProblemHunter/blob/99ca74514ef0cb25dd01be023b120bc16b839942/problems/PC-002645-result/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
