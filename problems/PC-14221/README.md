# PC-14221 · A linewidth test and a power budget for the low-power turnover

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014221/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

The two strongest exclusions I obtain are conditional. At 6S, using the quoted inverse linewidth as the width of the actual detected isolated line would force a $1/e$ contrast time **above 36.8 ps** for an entire class of noise models. Separately, under an additive exponential-rate interpretation, an unsaturated term quadratic in pump power can supply **at most about 1.55%** of the required low-power extra rate using nominal times. The first test needs matched spectra, the second needs matched lifetimes. Neither identifies a microscopic scatterer.

## 1. What is measured

[Chakrabarti et al.](https://arxiv.org/pdf/2410.07355) report the turnover in Fig. 4. I use $22.8$ ps, twice the central 5S lifetime in Table I, as an upper benchmark for a shorter 6S contrast time, and 12 ps as the approximate high-power scale. These are **conditional thresholds**, not digitized points or confidence bounds. Table I gives $\hbar/\Gamma$ for 6S through 9S of 19.37, 20.57, 19.37 and 18.81 ps. Crucially those entries have stars denoting external spectroscopy. [Rogers et al.](https://arxiv.org/pdf/2111.13062) fit Lorentzian resonances in high-resolution SHG, with some asymmetries. Such a spectrum need not match pulsed emission at the measured spot, temperature and power.

For a time-integrating linear off-axis interferometer with matched arms, common spatial fringe carrier over the selected bandwidth and no temporal gating, the normalized complex fringe is

$$
g(t)=\frac{\int W(E)S(E)e^{-iEt/\hbar}\,dE}{\int W(E)S(E)\,dE}.
$$

Here $W$ is the pixel response in intensity and $S$ is the ensemble spectral energy density. Indeed each pulse interferes with a delayed copy, and integration over detection time makes the two frequencies equal by Parseval. Average the complex fringe before taking its modulus. This applies to pulses as well as stationary light. In particular the spectral selection in Supplement Fig. S1 matters. A contrast fit with a free amplitude or omitted short delays need not measure the first normalized $1/e$ crossing used below.

## 2. An isolated-line inequality

Remove the carrier. Assume the normalized field correlation $f$ is real, nonnegative, continuous, even, integrable and log-concave, with $f(0)=1$, $f(\tau)=e^{-1}$. This covers exponential and Gaussian decay, their product, and stationary Gaussian frequency noise with nonnegative covariance $K$ and exponential population loss. In the last case $-\log f(t)$ for positive delay equals $t/(2T_1)+\int_0^t(t-u)K(u)\,du$, a convex function. A centered Gaussian spectral window preserves the hypotheses by convolution with a Gaussian in time and renormalization, using [closure of log-concavity](https://arxiv.org/abs/1404.5886). It can only reduce the first spectral half-width since the maximum is central. A general pixel response need not have these properties.

Write $\Gamma$ for energy FWHM between the first half-height crossings. I obtain

$$
\Gamma\tau>1.90\hbar.
$$

This is within 5% of the exponential case $2\hbar$. To prove it, scale $x=t/\tau$. Log-concavity gives $f(\tau x)\ge e^{-x}$ on $[0,1]$ and the opposite inequality above 1. For dimensionless detuning $0\le z\le b=0.95$, set $a=\pi/(3b)>1$, $c=\pi/b$. On $[0,c]$, $\cos(zx)\ge\cos(bx)$. Drop the nonnegative contribution on $[1,a]$, use the exponential upper bound against negative weights on $[a,c]$, and bound the remaining cosine below by $-1$. Thus

$$
\begin{aligned}
\int_0^\infty f(\tau x)(\cos(zx)-1/2)\,dx
&\ge J(0)-J(1)+J(a)-J(c)-1.5e^{-c}>0.0067,\\
J(x)&=e^{-x}\left[\frac{\cos(bx)-b\sin(bx)}{1+b^2}-\frac12\right].
\end{aligned}
$$

The script certifies the last inequality with rational Taylor bounds. This proves the claim by Fourier inversion. Reducing the width by a centered Gaussian window leaves the same lower time bound from the unfiltered width.

For a crossing by 22.8 ps, $\Gamma$ must exceed $54.85$ microelectronvolts, compared to the nominal 6S width of about 34. The conditional lower times for 6S to 9S are 36.80, 39.08, 36.80 and 35.74 ps. In particular it is inconsistent to keep those precise linewidths fixed and explain the turnover solely by adding isolated-line Gaussian spectral diffusion with nonnegative noise covariance, or by adding a Markovian dephasing channel. Matched linewidth broadening would lift this obstruction.

## 3. How much other light would suffice?

Suppose the detected spectrum is a positive mixture of such an S line of weight $1-w$ and arbitrary other light of weight $w$. Allow the other normalized correlation to be any complex number of modulus at most one. At a putative crossing no later than $t_0=22.8$ ps the main component has contrast at least $F=\exp[-t_0\Gamma/(1.9\hbar)]$ by the chord bound. The triangle inequality gives

$$
w\ge \frac{F-e^{-1}}{F+1}.
$$

If the other light has lost all coherence there, replace the denominator by $F$. For 6S these thresholds are **11.1%** and **31.6%** in the selected channel. For a narrow doublet the destructive phase recurs at odd multiples of $\pi\hbar/\Delta E$. As a separate idealized exponential example, the 6S and 6D Table I energies imply 230 microelectronvolts separation, while the major 6S oscillation in Supplement Table S1 is quoted as 390 microelectronvolts. These numbers give different first destructive delays of 8.99 and 5.30 ps. Using the two nominal Lorentzian widths, approximately 30% and 31% D weights respectively give $1/e$ at those delays. The calculation does not assign the oscillation to a particular optical doublet. Time-resolved quantum beats and spectral admixture in an interferometer are different measurements.

If an independently measured prompt fraction is nearly constant in $n$ with negligible coherence at fitted delays, then the late envelope just acquires a nearly constant prefactor. A free-amplitude exponential fit is unchanged by a constant prefactor. This matters because [the later prompt/delayed study, Fig. 4](https://arxiv.org/pdf/2601.05372#page=6) finds a strong quality dependence of the integrated ratio but weak $n$ dependence at a fixed spot. Integrated ratios must be remeasured **after** the spectral selection. Coherent interference between overlapping emission amplitudes can invalidate the positive-component decomposition.

## 4. A separate rate and scaling test

Now assume true isolated exponential rates $r=1/T_2-1/(2T_1)$ with nonnegative additive contributions. For 6S assume the low-power lifetime is 19 ps and the high-power lifetime is no longer, consistent with the heating trend in Fig. S2. At the two thresholds above,

$$
r_L\ge 1/22.8-1/38=0.01754\ {\rm ps}^{-1},
\qquad
r_H\le 1/12-1/38=0.05702\ {\rm ps}^{-1}.
$$

A component increasing at least as $(290/20)^a$ between these measurements accounts for at most $3.25/(14.5)^a$ of $r_L$. This allows at most 22.4% for a linear contribution and 1.55% for a quadratic one. An unsaturated two-photon density proportional to power squared, followed by a collision rate proportional to that density with fixed coefficient, cannot dominate under these assumptions. The bound still gives about 3.1% in the alternative scenario $T_{1,L}=17.5$ ps, $T_{2,L}\le25.2$ ps and $T_{2,H}\ge10$ ps. Saturation, changing densities per pulse, or cancellation by a decreasing channel require separate treatment.

A single law $r_L(n)=A(n-0.56)^p$ is also restrictive. For example, if 5S reaches at least 90% of its lifetime limit while 6S turns down by the benchmark, the central lifetimes imply

$$
p\ge\frac{\log[(1/22.8-1/38)/((1/0.9-1)/22.8)]}{\log(5.44/4.44)}
\simeq6.31.
$$

Continuing even this minimum exponent through 9S gives $T_2(9)\lesssim3.31$ ps, below the stated roughly 4 ps interferometric resolution. A clearly resolved longer time there would call for a crossover or an additional mechanism. The 90% criterion is a sensitivity test.

## 5. Discriminating measurement and check

Measure the complex fringe and the high-resolution emission spectrum at the same spot and power, vary the calibrated spectral window, and compare the measured fringe with its direct spectral prediction. Recovering an S-only trace with a narrow line and long time while the original slice has the predicted complex phase excursion would support admixture. A broadened S-only trace passing the inequality should next be tested against the power budget with simultaneous lifetime measurements, temperature matched independently. This leaves open the relative roles of charge disorder, phonons, heating and saturated interactions.

Run `python -B -I -X utf8 check.py` using the standard library. It verifies the Fourier inequality margin, admixture thresholds, destructive-phase scales, power budgets and the conditional exponent test.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
