# PC-5611 research record

2026-12-27. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005611/), [Benet and Weidenmüller](https://arxiv.org/pdf/cond-mat/0207656), the related [binary SYK study](https://arxiv.org/abs/2208.12098) and the model of [Benigni and Cipolloni](https://arxiv.org/abs/2608.03771). The latter is a Majorana problem. I do not transfer its local law to the fixed-particle embedded ensemble. No previous same-number submission was found in the supplied search.

To go beyond fixed moments I used Fourier traces at frequencies growing with the orbital count. A separate rank bound for each third derivative loses a power when the entry laws are asymmetric. The cyclic transition constraint and a common random-matrix interpolation recover that power. I also checked the effect of sample centering and width normalization.

The [test](check.py) enumerates all off-diagonal blocks at six orbitals, including overlapping labels, and all cyclic sign words. Run with NumPy and a single BLAS thread. See the [output](check_output.txt) and [proof](README.md). No microscopic universality conclusion is drawn.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
