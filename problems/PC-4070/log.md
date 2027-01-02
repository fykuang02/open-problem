# PC-4070 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T17:26:39+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004070/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T17:40:20+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the unitarity form with MS (2.2)–(2.7), the translated kernel in §4 and the all-N variational test. Developed an angular norm estimate retaining the exact constant-weight norm at each odd degree. Chose the radial Schur profile using exploratory computations, then bounded the whole scaled parameter domain, including coincident radii and the large-radius tails. Applied the resulting strict inequality to hyperradial cutoffs.

Moser and Seiringer report m ≈ 0.36 for their all-N sufficient test. Splitting the diagonal between active momenta before contracting the odd angular tensors gives a sufficient m of 1/6 here. The corrected few-body scope in #14540 is respected.

### Dated calculation notes

- 2027-01-02T17:29:18+08:00 PC-4070. Compared Moser–Seiringer, Eqs. (4.2)–(4.14). Instead of taking the absolute kernel before the angular average, insert the share |s|²/(|s|²+Q²), project on each odd tensor power and then take the radial Schur bound. A trace split looks useful only to m≈0.26, a trial radial weight of power 3/2 gives exploratory maxima about 0.954 at m=0.18. Need rigorous integration and angular refinement.
- 2027-01-02T17:35:53+08:00 PC-4070. With the uniform spherical component split off at every odd power, the 1120 by 1760 by 608 cell enclosure returns 0.98275035, versus 1.10806296 without the angular saving. The remaining steps are tail estimates and a Hardy comparison for the strict threshold.

## Verification

- 2027-01-02T17:38:20+08:00 · Study file modification time.
- 2027-01-02T17:41:05+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The NumPy enclosure checks the finite part of the continuous Schur row. The manuscript gives tails, bounds for overlapping cells, and arithmetic assumptions. Use standard double-precision matrix products.

**Scope.** The calculation assumes binary64 arithmetic as specified. The canonical extension and its cutoff domain matter. This does not settle the window above 6 and below the proper-subsystem threshold near 13.279.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004070/) · [Moser and Seiringer, contact form and stability test](https://arxiv.org/abs/1609.08342) · [Bazak and Petrov](https://arxiv.org/abs/1612.09341) · [Bazak](https://arxiv.org/abs/1812.11499) · [Scope of the card's numerical evidence](https://github.com/OpenRSI-Foundation/physics-commons/issues/14540)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
