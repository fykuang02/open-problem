# Research record, PC-10191, 28 Dec 2026 UTC

- 16:41–16:42. Read the card and [Chen's #7559](https://github.com/OpenRSI-Foundation/physics-commons/issues/7559), including the limitation on sharp preparations. Compared the proposed Fourier diagnostic with [the hard-rod setting](https://arxiv.org/abs/2307.05379). Checked the [diffusive kernel](https://arxiv.org/pdf/2007.04861#page=3) and the [edge formulation](https://arxiv.org/abs/1704.04151).
- 16:42–16:44. Developed the weak-trap expansion at the first outer transit. Derived the quadratic forcing on the edge and the double-stationarity test. Tested integral-equation quadrature, velocity derivatives and the oscillatory integral at a cubic point.
- 16:44–16:47. Recorded the projected singularity, the detuning and rounding scales and the diffusion residual. Extended the large-coupling argument by continuation to all positive coupling outside a possible discrete set.
- 16:47. Added finite-coupling examples down to 0.2 and compared two Gauss rules on each sea. Ran the [check](check.py) with Python standard library and saved its output. The terminal values of the Fourier test are for a rescaled local model. They do not certify a microscopic correlation or a GHD accuracy estimate.
- 16:56–16:58. Evaluated the transit harmonic analytically and used its strictly positive cosine part at every finite coupling to classify the alternative at a possible zero of the sine coefficient. Compared the analytic expression to 1536-panel midpoint integration, with largest absolute discrepancy below 0.0000001 in the sampled cases. The program checks agreement at this quadrature precision.

The estimates are mathematical consequences of the adopted hydrodynamic equations. No claim of exhaustive priority or experimental realism is made.
