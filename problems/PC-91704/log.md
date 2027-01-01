# PC-91704 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:26:49+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17962) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:40+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the occupation question to the recurrence theorem. Applied paired outgoing clocks to leakage and the centre density. Analyzed five-site limits and then bounded accumulation over successive doublings. Exact profile tests caught a denominator in the log-ratio identity. Corrected it to A+B, used the centre lower bound explicitly, and reran all tests.

Basdevant, Schapira and Singh conjecture three-site concentration, and Qin proves recurrence. I give a five-site sufficient condition with no assumed split, prove that the relative share of the two odd sites can only converge to 0, 1/2 or 1 under it, and bound the unavoidable leakage even for time-dependent triples.

## Verification

- 2027-01-02T01:39:16+08:00 · Study file modification time.
- 2027-01-02T01:41:12+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact clock comparisons for 51,200 path-centre pairs, 625 rational limiting profiles and sample margins for both full and partial doublings.

**Scope.** It remains open here whether a five-site interval satisfies the hypothesis almost surely, or the three-site assertion holds by another argument. No lower bound on the probability of that hypothesis is claimed.

## Sources

[Xiaotian Li, proposal #17962](https://github.com/OpenRSI-Foundation/physics-commons/issues/17962) · [Basdevant, Schapira and Singh, p. 79](https://math.univ-lyon1.fr/~schapira/articlespdf/sublinVRRW.pdf#page=5) · [Qin, Theorem 1.1 and (4)](https://arxiv.org/pdf/2612.44698#page=3)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
