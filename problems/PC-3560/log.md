# PC-3560 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:26:54+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003560/) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:42+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the flat boundary definition with diagonal stochastic evolution. Included the terminal constraint and additional boundary vertices in a relative entropy estimate. Derived the mean slope energy bound, tested the centered equation, and enumerated both small diamonds with exact arithmetic.

For part (iii), a polynomial lower bound rules out uniformly logarithmic bulk roughness at this endpoint. A finite bridge argument includes the side weights. A discrete energy estimate ensures enough stochastic updates, and tests on parabolic boxes turn this into a centered variance lower bound.

## Verification

- 2027-01-02T01:38:57+08:00 · Study file modification time.
- 2027-01-02T01:41:12+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exhaustive enumeration on n=2,4 diamonds gave 18 and 868 histories. Checked all side factors, reference return probabilities 11/64 and 1769/32768, and the centered local variance equation exactly.

**Scope.** This is a spatial average of pointwise variances. It does not establish a sharp exponent or limiting field, and makes no assertion against logarithmic growth at a fixed disordered parameter.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003560/) · [Glazman and Lammers, Definition 2.6](https://arxiv.org/html/2306.01527v2#S2) · [Borodin, Corwin and Gorin](https://arxiv.org/abs/1407.6729) · [Averous et al.](https://arxiv.org/html/2610.07454v1)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
