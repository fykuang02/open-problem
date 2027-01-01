# PC-91720 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:45+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17983) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:25+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the earlier proof and replaced the uniform reference count by the number of prior completions. On the upper side I checked the only shared row edge, then optimized the number of exposed seeds and balanced the coordinate disagreement sets. I checked the trial exponent separately against the union bound.

[Denis Titov, #18127](https://github.com/OpenRSI-Foundation/physics-commons/issues/18127) obtained the 1/n order with constants 1/100 and 2²⁰ and a round bound near 2n/3. I count references by completion time, sharpen the path second moment and pair disjoint slices after testing two-coordinate seeds. Pair-specific dummy marks preserve full row density.

## Verification

- 2027-01-02T04:50:55+08:00 · Study file modification time.
- 2027-01-02T04:50:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The offline checks enumerate path overlaps through dimension seven, check composition bounds through 60 and test all separations at three dimensions along with the limiting margins.

**Scope.** These are asymptotic bounds. The sharp constant and limiting transition law remain open.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17983) · [Gravner and Kolesnik](https://arxiv.org/abs/1910.01800) · [Denis Titov, pinned witness and slice proof](https://github.com/DTitovAI/physics-commons-research/blob/f043bed1dd4b2552f0a73078307d5394724ac872/pc-91720/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
