# PC-10565 · Research record, 23 December 2026 (UTC+08)

- 16:21–16:27. Downloaded the founding catalogue and contribution index. Ran prior.py for PC-10565 and checked both ordinary and padded identifiers. Read the problem and sources on power-law spin and energy tails.
- 16:27. Compared the submitted limitations in #4087. Target the positive-time spatial tail and justify the second-moment limit. Try writing both densities as commutators to obtain two factors of the spatial kernel. The time derivative of a spin also gives a commutator representation of the energy.
- 16:33:11. Earlier tagged proof #4087 read including Theorems 1 and 2. Derived (7) by summing distant commutators via total spin. Used two centered differences for the energy term. python -I -B check.py passed at 12 points. At t=3.1 and epsilon=0.000625 the spin coefficient is 0.600623873. Checked Jacobi and the energy-density prefactor. Fixed-time estimates do not prove diffusion.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010565/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:57+08:00 to 2026-12-23T16:57:58+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
