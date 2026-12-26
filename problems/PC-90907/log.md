# PC-90907 research record

Read Betz et al., the weighted criterion of Hinrichs and Polzer, the discrete half-line comparison, the modified Simon inequality and the continuous correlation bound. First derivation uses a finite cut, retaining the two endpoint terms. Averaging failed tests gives weighted divergence for power laws. The gluing derivative has the needed sign because the internal halves gain correlations. Both power laws and the marginal logarithm have been checked.

Then generalized to nonincreasing kernels by varying the telegraph rate and interaction along a common path. A direct inverse-temperature change would rescale the strong nearest-neighbor mesh coupling. Applied the two switching claims of Duminil-Copin and Tassion before completing the cut, including the exterior with bounded weights. Checked the slope, arbitrary-set test, GHS boundary strip, two endpoint errors, pressure argument and time rescaling independently. Finite-grid enumeration checks factors of two, shared-site normalization and all small-box cuts. The boundary subtraction can make the lower bound negative in very small boxes, so the recorded example uses parameters at which the estimate is informative.

The centered free full-line conclusion closes the susceptibility to ground-state gap for the spin-boson kernels of the question. For the endpoint step I returned to Section 2.2 of Berger, Johansson and Öberg v2. I kept the fixed buffer, replaced the infinite-cluster density input with a second moment of physical masses in the central interval and used a separate family of independent shells from both ends. Cross-checked the conditional closure probabilities, scale ordering, buffer independence of the choice of starting scale, the product of success bounds and both unit end segments. This proves endpoint order with an additional power lower bound strictly heavier than inverse square. The inverse-square endpoint and general nonmonotone kernels remain open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
