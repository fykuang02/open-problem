# PC-13499 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:37+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013499/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I first considered an unweighted magnetization inequality, which would leave possible sign cancellations between droplets. I chose a different test phase for each pair at each position readout. The Gaussian sum then requires a local crowding estimate. Neumann boxes supply it via Pauli exclusion. I used conservation and a partition-function tail bound to retain the size of the uniform mode in the reverse product. The test program separates spin algebra from the spatial kernel.

No same-card submission appeared in the issue search. The positive-temperature order restriction follows the Mermin–Wagner line of argument, including the Bogoliubov method of Loss, Pedrocchi and Leggett. Here I use position-dependent bilocal spin tests in a continuum gas and retain the conserved uniform mode in a thermal estimate to improve the susceptibility bound.

## Verification

- 2027-01-02T15:39:29+08:00 · Study file modification time.
- 2027-01-02T15:52:24+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- A four-spin auxiliary system tests the two commutator identities, the thermal inequality and the rotation factor. Four Fourier grids check the heat-kernel normalization. These are algebraic tests, not a jellium simulation.

**Scope.** Canonical equilibrium with a neutral background, a single valley, spin-independent interactions and bounded disorder. Neither a finite thermodynamic susceptibility nor the fate of the resistance, local dynamics or zero-temperature magnetism is proved.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013499/) · [Punnoose and Finkel'stein](https://arxiv.org/abs/cond-mat/0105471) · [Finkel'stein and Schwiete](https://arxiv.org/abs/2303.00655) · [Nayak and Yang](https://arxiv.org/abs/cond-mat/0302503) · [Loss, Pedrocchi and Leggett](https://arxiv.org/pdf/1107.1223) · [Koma and Tasaki](https://arxiv.org/pdf/cond-mat/9709068)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
