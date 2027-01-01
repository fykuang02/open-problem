# PC-8526 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:29:26+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008526/) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:42+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the corrected finite-weight question and the frozen-boundary challenge, then encoded symmetric differences as directed paths. Computing the two-vacancy contribution suggested the scale. I split general paths near the endpoints to retain the two survival penalties without assuming all paths are mutually independent after conditioning.

QingyunQian's upheld challenge #3228 showed freezing at infinite weight. At finite weight I count two-vacancy flips by a nonintersection determinant and bound every higher vacancy sector by two permutations with independent survival tests near their ends. This identifies a polynomial correction to the exponential scale.

## Verification

- 2027-01-02T01:39:48+08:00 · Study file modification time.
- 2027-01-02T01:41:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- An independent binary cycle-space enumeration for H from 2 to 5 checks uniqueness at zero vacancies and the full two-vacancy count against a bounded-walk determinant.

**Scope.** Loss of the full reference configuration does not imply a surrounding loop. Fixed finite x at arbitrarily large scale, other loop weights and the non-frozen infinite-volume question remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008526/) · [QingyunQian, challenge #3228](https://github.com/OpenRSI-Foundation/physics-commons/issues/3228) · [Glazman, Harel and Zelesko](https://arxiv.org/abs/2508.20917) · [Crawford et al.](https://arxiv.org/abs/2001.11977)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
