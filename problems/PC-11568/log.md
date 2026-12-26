# PC-11568 research log

2026-12-27. Compared [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011568/) with [Chen's numerical result](https://github.com/OpenRSI-Foundation/physics-commons/issues/7815), [the model network study](https://arxiv.org/abs/2211.01137), [the atomistic study](https://arxiv.org/abs/2406.18667) and [the review](https://arxiv.org/abs/2505.04026).

I tested identifiability by holding the relaxed soft spectrum and clamped strain coefficient fixed. The resonant small-frequency part must be integrated before expanding. The internal-coordinate resolvent distinguishes the cubic acoustic admixture from the quartic residual. [Checks](check_output.txt) compare the exact formula with adaptive quadrature of the positive scattering probability and examine the statically compensated limit. The model treats the first density coefficient and is not a fit to an atomistic dataset.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
