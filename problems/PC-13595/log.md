# PC-13595 research record

2026-12-27. I compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013595/) with [Bourgain and Klein](https://arxiv.org/pdf/1112.1716), [Combes, Hislop and Klopp](https://arxiv.org/abs/math-ph/0605029), [spectral shift methods](https://arxiv.org/pdf/math-ph/0412078) and the setting of [discrete monotone sampling](https://arxiv.org/abs/2407.00705). The supplied same-number search found no prior contribution.

My first estimate used local affine approximations. Comparing the two spectral subspaces directly leaves an energy deficit that controls an inhomogeneous Dirichlet correction. Only the homogeneous solution component then requires high accuracy. I checked [Hauck, Ma and Peterseim](https://arxiv.org/pdf/2610.25230) on related elliptic approximation rates and proved the local volume estimate with a bounded scalar potential using spherical Gram matrices. The final bound uses only two phases, with one collection of local constraints per reset cube. It does not transfer automatically to general ergodic laws.

The [test](check.py) checks the spectral deficit in a finite crossing example and verifies ranks and sums for solid harmonics. See [output](check_output.txt) and [proof](README.md). The finite tests do not simulate the continuum limit.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
