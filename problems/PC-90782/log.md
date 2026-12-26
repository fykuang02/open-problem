# PC-90782 · Local research record

I checked the Pauli normalization, Gaussian variance, order of limits and free-energy milestone in the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/5780). I compared [Crawford's concentration argument](https://arxiv.org/pdf/math-ph/0610031) and [the replica analysis](https://arxiv.org/pdf/2312.14598). The transverse-field reduction in the former uses a different structure. I used no result about its thermodynamic limit.

Two failure modes mattered in this derivation. A source exponentiated together with the Hamiltonian would give Duhamel correlations. An annealed estimate with bounded positive moments of the partition function alone would allow a large lower tail. I checked the former by expanding two separately ordered traces and the latter by relating the gradient of log partition function to the very susceptibility being estimated, then closing the scalar mean and variance inequalities. For the leading-tree argument only the unsourced side of a split between copy groups needs a rotation.

The independent arithmetic check uses signed permutations in the spin basis and exact rational Wick averages through four letters. Polynomial interpolation on the first three sizes predicts both remaining sizes, including the sign reversal of the finite pressure coefficient. The single-site case is an empty-bond identity used only for polynomial evaluation. Run `python -B -I -X utf8 check.py` locally. The small disk and the fixed-temperature order of limits preclude an inference on the low-temperature or ground-state order parameter.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
