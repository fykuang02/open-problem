# PC-10711 research log

2026-12-26. Checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010711/), the contradictory numerical context in arXiv:1007.4260, 1103.3315 and 1612.03646, and the single-spin variational comparison in cond-mat/9512060. No same-number prior appeared in the issue search.

The first idea of twisting a maximal-spin vector gives a cheap state at any fixed spin projection, but that projection alone imposes no total-spin deficit. Projecting to exact spin introduces a weight problem, especially at zero spin. Distinct spin-summed momentum occupations make the projection diagonal between the twisted determinants. Choosing a nonaxial winding avoids a hidden full-orbit exception. Concentration of momentum double occupations then removes the small-singlet-weight problem.

Ran python -B -I -X utf8 check.py. Direct site-space projection uses a polynomial in the raising and lowering operators, followed by constrained hopping with fermion reordering signs. The check includes zero spin and half-integer spins. The result is a variational obstruction to an energy-density diagnostic, not a calculation of the actual ordering of total-spin levels.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
