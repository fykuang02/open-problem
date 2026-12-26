# PC-90704 research record

2026-12-26. I compared the infinite-activity formulations in [Dario, Harel and Peled](https://arxiv.org/pdf/2101.02199#page=36) and [Dembin, Elboim, Hadas and Peled](https://arxiv.org/pdf/2401.06768#page=58) with the thermal bound in [Garban and Sepúlveda](https://arxiv.org/pdf/2002.12284#page=46). The model uses an unhalved energy. Completing the square or integrating the free-energy Hessian gives the factor one half in the thermal covariance. For the disorder term I compared translated phase configurations and decomposed the Green column by clipping its levels. The resulting estimate reaches positive temperature but still costs a power of the box size.

At zero temperature I mapped the integer nearest-point cell to cut inequalities. A linear optimization over edge flows yields a dissection by spanning trees and separates a logarithmic within-piece term from a residual second moment. Averaging the auxiliary optimization costs removes a choice of ordering, at the cost of signed correlations of fundamental cycles. I tested the dissection by direct polygon integration, including parallel edges at the root, and the thermal identity by independent discrete sums. The small graph is a normalization test. No critical exponent is extrapolated from it.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
