# PC-6104 research record

2026-12-26. I checked [the simulation motivation](https://doi.org/10.1103/physreve.111.034102) and [the discussion of crossover in the ordered phase](https://arxiv.org/pdf/2510.27507). I restricted the calculation to an exactly decimable lattice and used [Pei's Lemmas 5.8 and 5.9](https://arxiv.org/pdf/2609.38220#page=21) for the interaction distribution. The effective-coupling estimate and the ancestor construction are prior work.

I sought a bound on the central probability at fixed low temperature. A single-site union bound leaves a contribution from the last few generations even as the size grows. By using flags independent of all actual endpoint choices one can average disjoint descendants at each level and pay only a triangle inequality between levels. The other direction uses reflection with one replica reversed when the poles disagree. The finite checks test the recursive Gibbs distribution and the sign and volume estimates separately. The two powers leave a gap even on this lattice.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
