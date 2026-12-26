# PC-8835 · Research record

26 December 2026. I compared the original mixed-chain threshold in [Benettin and Ponno](https://www.math.unipd.it/~ponno/docs/Lavori/Articoli/JSP11.pdf), the [perturbed Toda scans](https://arxiv.org/abs/1901.04245) and the [2026 review](https://arxiv.org/abs/2603.23347). The review identifies a prefactor issue even after the strength of the quartic deviation is specified. The 2011 computation uses the mean of individual passage times. A bound on a typical passage therefore requires additional tail control for that interpretation.

The usual four-wave rate argument would be circular if it started from a presumed order-one passage of the kinetic threshold. I instead used the resonant geometry to fill the initial vacuum, the entropy production to extract limiting profiles, and a linear bound in two spectral moments that survives the time average. The collisional-invariant theorem is used only after establishing integrability of the limiting reciprocal occupation near zero. A negative coefficient of the dispersion in that invariant cannot be discarded a priori. The last-percent hypothesis excludes the most concentrated high-frequency profiles. The two nonconcentration conditions remain hypotheses.

The on-shell identity is checked on 510 regular scattering configurations. The upper-band inequalities are verified by integer rectangle bounds after a tangent substitution. Independent Gaussian quadrature removes the three low Hermite components of the full excess force. The static proxy gives a slope near 1.99744 over the indicated energy endpoints for the benchmark. This is not a fit to simulated thermalization times. A [recent pure quartic kinetic derivation](https://arxiv.org/abs/2605.19308) and a [Toda-integral study of a different equilibration observable](https://arxiv.org/abs/2511.08149) should not be used as the missing mixed-chain convergence result.

The original source list and same-problem search are in the batch research records. Only internal verification is claimed.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
