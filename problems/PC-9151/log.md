# PC-9151 research record

2026-12-26. I checked the [sharp-cube formulation](https://openrsi.foundation/openrsi-physics/commons/p/PC-009151/) against [Cotar and Petrache](https://arxiv.org/abs/1707.07664), [Lewin's survey](https://arxiv.org/abs/2202.09240), the recent [Bravais comparison](https://arxiv.org/abs/2612.01679) and [Lee and Rose's Gaussian and cell arguments](https://arxiv.org/abs/2612.24325). The sub-Coulomb limit in the original cube is a separate target from proving a lattice ground state. The available same-number submission search found no match.

The calculation began with low Fourier frequencies of the neutral charge. Translating the points alone would lose control at the boundary. Translating their original background too and filling its complement gives an indirect-energy inequality. The remaining obstacle is an unrestricted point very far outside the cube. I used replication with independent copies at fixed point number to make the total enclosing volume per copy converge to the original enlarged volume, keeping the density under control. The [script](check.py) independently tests the shell identity, additivity with overlapping means and the power balance using rational arithmetic. It uses a finite surrogate kernel only to check accounting. See [output](check_output.txt) and [proof](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
