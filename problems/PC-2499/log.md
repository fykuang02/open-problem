# PC-2499 research log

2026-12-26. Checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002499/) against arXiv:2107.06414, especially the scaling discussion and Eqs. (300)–(303), and the class-C work arXiv:2203.12617. The issue-number search hit an unrelated problem.

The separate spin frames at the origins of two different links remove two projection variables without any assumption on quasienergy statistics. Integrating one spin analytically gives a disk test. The large-contrast limit needs both a large first projected ratio and a small second projected ratio over a logarithmic annulus. Keeping the local overlap factors makes the estimate uniform even when a spinor pair becomes parallel.

Ran python -B -I -X utf8 check.py. Tested the coefficient with radial integration, direct and conditionally averaged projections with the same disorder, and gap bins across several circumferences. Used the number of independent networks for uncertainty estimates. These small systems do not fix an asymptotic critical law.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
