# PC-4063 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T02:28:10+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004063/) with an all-state GitHub issue search. No earlier accepted solution appeared in the catalogue snapshot for this problem.
- 2027-01-02T02:39:10+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the challenge and recent work on bulk fluctuations, then tried a projected conditional density. Taking the logarithm after cutting out the window introduces an error. I retained that error with its sign in the curvature inequality and used a second window to control the exponential moment. A vector test yielded the complementary constraint.

In addition to the long-wavelength fluctuation question, I treat fixed nonzero modes of individual configurations. I project a one-particle log-Laplacian inequality to the circle, control the window error and iterate conditional exponential bounds without independence. Challenge #3227 concerns a separate interaction.

## Verification

- 2027-01-02T02:34:31+08:00 · Study file modification time.
- 2027-01-02T02:42:07+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Midpoint quadrature compares the envelope with a family of circular test densities and checks the associated integration-by-parts identity. A scalar grid checks the exponential inequality. These are consistency tests.

**Scope.** The normalized almost-sure statements require the displayed local density growth conditions. The estimates restrict possible crystalline amplitudes but neither construct a broken-symmetry state nor exclude it.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004063/) · [Challenge #3227](https://github.com/OpenRSI-Foundation/physics-commons/issues/3227) · [Lewin, survey](https://arxiv.org/abs/2202.09240) · [Bulk fluctuations, Theorem 4.1](https://arxiv.org/pdf/2606.22940) · [Isotropic averaging](https://arxiv.org/pdf/2210.05902) · [Maximum principle](https://arxiv.org/pdf/2501.02733)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
