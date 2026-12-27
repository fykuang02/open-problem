# PC-91077 verification record

I read [the critical curvature proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9551) and compared the finite determinant formula with its growing-end approximation. A direct estimate on individual interpolating minors loses too much. I kept the exchanged indices paired through a common angular integral. I checked the finite row correction, the signed Pfaffian shifts and the small angular difference regime at the endpoint. The log-derivative estimate is needed there because the real cotangent weights have singular denominators.

The independent controls enumerate the fourth-power measure for two sizes, compare with the spin numbers reported in the proposal, and integrate the two angular identities and diagonal mean on six configurations. This addresses one of the two random quadratic terms. I have no bound proving uniform square integrability of the remaining radial tail.

In the first run the finite spin comparison exposed a factor of two in the angle argument of my diagnostic. I restored the argument pi times (k + 1/2) divided by N from Section 4 of the proposal and reproduced both values.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
