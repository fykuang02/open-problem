# PC-90772 research record

I used the revised [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090772/) after checking the [gap challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/7552). The earlier objection leaves the normalized comparison and the susceptibility question open. I checked the Yukawa definition in [Giuliani](https://arxiv.org/pdf/0803.3576), the physical prediction in [Biltmo and Henelius](https://arxiv.org/pdf/0903.1603), and the free bubble in [Bauerschmidt, Brydges and Slade](https://arxiv.org/pdf/1403.7424).

The two partial Fourier transforms isolate opposite signs and avoid conditional real-space summation at zero screening. As a normalization check I compared independent real-space sums at positive screening against the series, including longitudinal and transverse momenta. I used the exact exchange comparison to shift the quadratic form by a diagonal and bound the hard-spin variance. For the bubble I first integrated at positive mass, then handled the actual finite grid separately. The lowest transverse plane invalidates identifying the two cutoffs by a single momentum substitution. The printed decimals use finite series and are diagnostic. The estimates in the proof use analytic bounds. Neither the numerical test nor the quadratic diagram determines the interacting critical law.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
