# PC-14576 research log

2026-12-27. Read [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014576/), [Palm et al.](https://arxiv.org/pdf/2407.18873), [Teo and Kane](https://arxiv.org/pdf/1111.2617#page=10) and [Tasaki](https://arxiv.org/abs/1708.05186). No same-problem submission found in the batch search.

I tested whether a paired interpretation forces distinct momentum sectors. A bare half twist has an uncontrolled parity at the seam. Compressing a dressed variational description to integer pair charges fixes this and yields a total-energy accuracy test. The reduced numerator rules out sector doubling at five legs. A separate double-commutator test concerns odd charge.

[Finite spectra](check_output.txt) compare the two offsets with charge-one and onsite pair correlations, leg currents and excitation residues. The continuity equation tests both hopping phases and the normalization of the projected states. The four-particle data motivate an extended length test, without assigning a thermodynamic phase.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
