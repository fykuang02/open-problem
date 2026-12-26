# PC-5576 research record

2026-12-27. I read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005576/) and the particle-number support question on [p. 9 of Lewin, Lieb and Seiringer](https://arxiv.org/pdf/1912.10424#page=9). I checked the [classical particle-number result](https://arxiv.org/pdf/2201.06859#page=24) and found no same-number submission in the supplied search.

The main obstacle to a direct distance-weighted argument is that a density with finite kinetic energy may have sparse distant peaks. Instead I localize a single sector of positive mass, rotate the two copies outside a larger radius and integrate the resulting variational inequalities over radii. This preserves the density of the total output and makes localization costs summable. The common cutoff in the [proof](README.md) uses Markov's inequality to choose that reference sector without information about the minimizer.

The [test](check.py) implements the fermionic rotation by exterior multiplication, compares the result to the expanded pair formula with nonzero exchange and verifies the derivative and integrated radial constants. The [output](check_output.txt) records finite algebra checks. This proposed full solution awaits external review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
