# PC-91095 verification record

I read the [original problem and the reset-clock proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621). I checked the loss identity and looked at how its Cauchy matrix derivative argument loses powers of the exponent. I used a transform with zeros at the trial rates to avoid recovering derivatives of a fitted curve. In the area bound the boundary Fourier norm contributes an additional term which is included in (4).

For the construction I compared the [quadratic phase method](https://arxiv.org/abs/2612.31705) with the proposal. Shifting the exponential parameter by one allows the negative half of the phase mesh to be compressed by matching moments. The shifted Mellin multiplier and geometric overlap of the lower tests are where the logarithmic coefficient enters. I checked the nonlinear denominator separately beyond the cutoff.

I verified signs, the integral of the logarithmic kernel, the shifted Mellin identity and the uncompressed positive quadrature on a sample observable. The samples are diagnostics. The result rests on the estimates in the manuscript and awaits external review.

In the final comparison I read [Soga's separate submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10165). It resolves the same two-stage asymptotic. I kept my original derivation and added an arbitrary-order theorem and an inverse statement on the distribution of all near-optimal nodes. I checked the beta inverse, the higher cosine loss, the polynomial transfer factor and the uniform interval estimate separately.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
