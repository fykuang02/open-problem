# PC-7353 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T05:33:33+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007353/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T05:45:35+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the spin-system bounds and the hard-sphere cavity literature with the self-scattering observable. I used a translation average to put the tagged particle inside each test cavity, treated disconnected components as spectral weight, and separated the size-bin error through failed conditional exchanges. I checked the reduction against exact enumeration of discrete hard-core states and a numerical quadrature.

The all-state hits for this identifier concerned other problems. Montanari and Semerjian gave spin-system length–time bounds, and Alkemade, Smallenburg and Filion studied cage-state sensitivity. The present result treats the labelled scattering phase by a translated-ball resolvent comparison. A conditional coordinate exchange bounds the error of grouping unequal diameters without permitting physical swap dynamics.

## Verification

- 2027-01-02T05:37:40+08:00 · Study file modification time.
- 2027-01-02T05:47:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy tests 216 spectral inequalities on three discrete hard-core controls, including inaccessible swaps and nonconstant zero modes, and the three-dimensional ball transform at five arguments. The discrete controls do not simulate the continuum liquid.

**Scope.** The bound requires labelled equilibrium conditioning, size resolution and a local dynamical input. It may be vacuous. I do not obtain a two-sided power law, a Newtonian result or either mechanism fraction.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007353/) · [Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018) · [Royall et al.](https://arxiv.org/abs/2305.02452) · [Alkemade, Smallenburg and Filion](https://arxiv.org/abs/2507.16339) · [Pica Ciamarra](https://arxiv.org/abs/2610.36071)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
