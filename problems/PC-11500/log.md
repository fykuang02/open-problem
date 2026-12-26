# PC-11500 research record

2026-12-26. Reviewed [the last-time question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011500/), [Johnson's subcritical odometer paper](https://arxiv.org/pdf/2510.05514) and the original [layer correspondence](https://arxiv.org/pdf/2406.01731). No prior submission for this question was identified. The question already reports exponential cut gaps in [Shmalo, Proposition 5](https://doi.org/10.5281/zenodo.25402555). The initial web search did not retrieve the PDF. At final review the Zenodo record yielded the manuscript and we checked Proposition 5, including the line with Poisson input. The argument below was derived independently. No novelty is claimed for the cut-gap estimate.

I adapted the supercritical finite-interval odometer estimate to Poisson positions, changed the density only in a window and bounded the potential exterior population by the expected range of ordinary walks. This gives the near-critical continuous-time result. For the other direction I checked the migration hypotheses of Proposition 5.8 and separated the stack-based cuts from the physical-time probability estimates.

The [checks](check.py) enumerate possible endpoint certificates and compute maximum distributions exactly for short walks. The [output](check_output.txt) also tests the coefficient arithmetic at an illustrative threshold. No simulation is used to determine the tail power, which remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
