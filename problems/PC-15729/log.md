# PC-15729 research log

2026-12-27. Read [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015729/), [the crossover paper](https://arxiv.org/pdf/2306.09075#page=21), [the hybridization study](https://arxiv.org/pdf/2606.20440#page=3) and the distinct [repulsive Fröhlich limit](https://arxiv.org/abs/2411.11655). No prior same-problem submission appeared in the batch search.

I kept the molecular internal index separate from extra phonons so a projection can test the trimer component alone. I derived a many-annihilation recurrence, used the strong scaled resolvent limit instead of a spectral gap, then controlled the higher occupations by factorial moments. The [check](check_output.txt) tests hybridization, recoil, counting factors and continuum normalization. The effective vertex and trimer weight are inputs to a physical application.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
