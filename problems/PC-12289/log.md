# PC-12289 research record

2026-12-26. Checked [the lattice question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012289/) and the [modified continuum model](https://arxiv.org/abs/2510.24825). No same-problem submission was found in the issue search. The convex-envelope limit alone permits smooth approximating pressures.

A single block has exact Fourier zeros even where the attraction has a positive transform. Averaging over dyadic sides with exponent between one and two retains a summable boundary error and supplies a lower envelope slower than the Fourier decay of the kernel. The double tangent also controls the variance of each reference trial, avoiding an assumed correlation sign. Clearing a shell handles hereditary exclusions. The last estimate counts changes of a discrete label before passing back to density.

Ran the [frequency comparison](check.py) and retained the [output](check_output.txt). It tests the zero obstruction and low-frequency margin. The unrestricted claim of coexistence would still require excluding a divergence of the density self-averaging scale. The result covers a specified class of reference interactions and kernels.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
