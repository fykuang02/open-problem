# PC-14221 · A linewidth test and a power budget for the low-power turnover

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014221/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

The linewidth inequality and the additive-rate budget are conditional tests. **Neither has been tested against the reported coherence times.** If the plotted times were first normalized field crossings and the external widths applied unchanged, the central 6S and 7S readings would actually fall below the isolated-line floors. The comparison cannot identify an extra light fraction or explain the turnover.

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

**Corrected convention.** Rogers et al., Eqs. (3)–(4) and Fig. 7, use a Lorentzian half width at half maximum $\Gamma_R$. For the starred entries in Chakrabarti et al. Table I, use $\Gamma=2\Gamma_R$ here. A crossing by 22.8 ps requires FWHM above 54.85 microelectronvolts, while the nominal 6S FWHM is 67.96. The corrected conditional floors for 6S to 9S are 18.40, 19.54, 18.40 and 17.87 ps. All fall below the benchmark. I withdraw the earlier 36.8 ps floor and the exclusion of Gaussian spectral diffusion or Markovian dephasing on this basis.

## 3. A doublet example

The 22.8 ps reference is too loose to decide compatibility. The former percentages for extra light and the conclusion that none is required are both unsupported for Fig. 4.

**What a direct comparison would imply.** I use the [reviewer's approximate graphical readings](https://github.com/OpenRSI-Foundation/physics-commons/issues/9537#issuecomment-8116326979) of [Fig. 4](https://arxiv.org/pdf/2410.07355#page=5). They are neither fitted data nor independent error estimates.

| State | Approx. plotted $T_2$ at 20 mW (ps) | Conditional comparison (ps) |
|---|---:|---|
| 5S | 21.2 | Lorentzian crossing about 11.0 from the comparison width |
| 6S | 16.8 | floor 18.40, above the plotted center by 1.60 |
| 7S | 14.8 | floor 19.54, above the center by 4.74 and apparently above the upper error bar |

If the two shorter readings really were first crossings, the inequality would require energy FWHM above 74.44 and 84.50 microelectronvolts respectively. This is a joint consistency check. It cannot distinguish an inapplicable linewidth from a different time convention, a non-log-concave envelope or mixed light. The 5S comparison cautions against transferring the Lorentzian parameters across experiments. A long time alone would be compatible with the one-sided inequality.

The caption identifies a decay time but gives no conversion from the fitted quantity to the normalized first crossing. In Fig. 4(a) the high-power 3S trace labelled 6 ps appears to reach a factor $1/e$ of its peak only after roughly 14–15 ps according to the same review. Without a fit formula, baseline, normalization and delay calibration I cannot identify the plotted quantity with either the crossing used in Section 2 or the exponential time required in Section 4. The linewidth floors and rate budget are untested against these points.

For an illustrative positive mixture of two ideal Lorentzians, take $t_S=\hbar/\Gamma_{R,S}=19.37$ ps and $t_D=9.4$ ps from Table I. At the first destructive phase $t=\pi\hbar/\Delta E$, set $s=e^{-t/t_S}$ and $d=e^{-t/t_D}$. A weight $w=(s-e^{-1})/(s+d)$ on the D component gives $(1-w)s-wd=e^{-1}$. The Table I separation of 230 microelectronvolts gives 8.99 ps and $w=0.25746$. The 390 microelectronvolt scale of the oscillation in Supplement Table S1 gives 5.30 ps and $w=0.29536$ if used as the separation. These are illustrative weights, with no assignment of a particular beat to two optical lines.

If an independently measured prompt fraction is nearly constant in $n$ with negligible coherence at fitted delays, then the late envelope just acquires a nearly constant prefactor. A free-amplitude exponential fit is unchanged by a constant prefactor. This matters because [the later prompt/delayed study, Fig. 4](https://arxiv.org/pdf/2601.05372#page=6) finds a strong quality dependence of the integrated ratio but weak $n$ dependence at a fixed spot. Integrated ratios must be remeasured **after** the spectral selection. Coherent interference between overlapping emission amplitudes can invalidate the positive-component decomposition.

## 4. A separate rate and scaling test

Now assume true isolated exponential rates $r=1/T_2-1/(2T_1)$ with nonnegative additive contributions. For 6S assume the low-power lifetime is 19 ps and the high-power lifetime is no longer, consistent with the heating trend in Fig. S2. For hypothetical exponential times $T_{2,L}\le22.8$ ps and $T_{2,H}\ge12$ ps,

$$
r_L\ge 1/22.8-1/38=0.01754\ {\rm ps}^{-1},
\qquad
r_H\le 1/12-1/38=0.05702\ {\rm ps}^{-1}.
$$

A component increasing at least as $(290/20)^a$ between the two assumed powers accounts for at most $3.25/(14.5)^a$ of $r_L$. This allows at most 22.4% for a linear contribution and 1.55% for a quadratic one. An unsaturated two-photon density proportional to power squared, followed by a collision rate proportional to that density with fixed coefficient, cannot dominate under these assumptions. The bound still gives about 3.1% in the alternative scenario $T_{1,L}=17.5$ ps, $T_{2,L}\le25.2$ ps and $T_{2,H}\ge10$ ps. Saturation, changing densities per pulse, or cancellation by a decreasing channel require separate treatment.

A single law $r_L(n)=A(n-0.56)^p$ is also restrictive. For example, if 5S reaches at least 90% of its lifetime limit while 6S turns down by the benchmark, the central lifetimes imply

$$
p\ge\frac{\log[(1/22.8-1/38)/((1/0.9-1)/22.8)]}{\log(5.44/4.44)}
\simeq6.31.
$$

Continuing even this minimum exponent through 9S gives $T_2(9)\lesssim3.31$ ps, below the stated roughly 4 ps interferometric resolution. A clearly resolved longer time there would call for a crossover or an additional mechanism. The 90% criterion is a sensitivity test.

## 5. Discriminating measurement and check

Measure the complex fringe and the high-resolution emission spectrum at the same spot and power, vary the calibrated spectral window, and compare the measured fringe with its direct spectral prediction. Recovering an S-only trace with a narrow line and long time while the original slice has the predicted complex phase excursion would support admixture. A broadened S-only trace passing the inequality should next be tested against the power budget with simultaneous lifetime measurements, temperature matched independently. This leaves open the relative roles of charge disorder, phonons, heating and saturated interactions.

Run `python -B -I -X utf8 check.py` using the standard library. It verifies the Fourier inequality margin, corrected width floors and doublet weights, destructive-phase scales, power budgets and the conditional exponent test.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
