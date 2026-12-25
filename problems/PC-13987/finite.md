# Finite-window spectral test at the reported parameters

**Exploratory computation for [PC-13987](https://openrsi.foundation/openrsi-physics/commons/p/PC-013987/).** The [theorem](README.md) concerns a limit. Here I ask two different questions at finite size. Does the open drain signal project mainly onto the interior band or the two polaritons? How does resolving the interior band further compare with the closed infinite-time plateau in the **same disorder draws**?

I used open ends, hopping $-1$, on-site energies independent uniform on $[-5,5]$, coupling $30/\sqrt N$ to each emitter, zero rotating-frame cavity energy, pump and drain both $0.05$, initial vacuum and a uniform time average from 1000 to 2000. These are the conventions of [Botzung et al., Eqs. (1), (2), (9), (10) and Fig. 4(a)](https://arxiv.org/abs/2003.07179). There are 100 fresh draws at each of three sizes. They are independent of the published data.

## What is resolved

Diagonalize the closed one-excitation matrix $H$ including the cavity. Write $V_{j\alpha}$ for its real normalized eigenvectors. Label the states with $|E_\alpha|\le7$ by D and the others by P. Exactly two are in P. The chain alone has norm at most seven. Interlacing with the chain puts all but the two extremes inside that interval. On the cavity and uniform emitter trial space, the two-dimensional compression has diagonal entries zero and a number of magnitude at most seven, and off-diagonal 30. Its two eigenvalues lie outside the interval on opposite sides. This identifies the exterior polaritons without fitting a spectral threshold.

For a spectral subset $X$ let $\Pi_X$ project onto its closed eigenvectors. Set
$$
 \begin{aligned}
 K_X(s)&=\langle N|\Pi_X e^{sB}|1\rangle,\\
 F_X(s)&=\sum_{\alpha\in X}V_{N\alpha}V_{1\alpha}e^{-\mathrm i E_\alpha s},\qquad
 G_X(s)=\sum_{\alpha\in X}V_{N\alpha}^2 e^{-\mathrm i E_\alpha s},\\
 K_X&=F_X-\tfrac\gamma2 G_X*K,\qquad K=K_D+K_P .
 \end{aligned}
$$
The last line is Duhamel with the drain as a rank-one perturbation. It includes drain-induced mode mixing. For the time-averaging functional write
$$
 \mathcal W(f)=\frac1{1000}\int_{1000}^{2000}((\eta v)*f)(t)\,dt .
$$
Report $p_X=\mathcal W(|K_X|^2)$ and $p_{XY}=2\mathcal W(\operatorname{Re}K_X\bar K_Y)$ for disjoint sets. Thus the full open mean for one draw is $p_D+p_P+p_{DP}$. These terms project the amplitudes immediately before detection. The dynamics and injection weights are identical in every term. There is no extra measurement or evolution with selected modes removed.

For comparison the closed-chain plateau from the initial emitter 1 is $c_X=\sum_{\alpha\in X}(V_{N\alpha}V_{1\alpha})^2$ for the nondegenerate spectra observed. This is an incoherent sum. No such replacement is made in the open calculation.

As a spatial diagnostic define A within D using these simultaneous cuts:
* cavity probability below $0.01$,
* inverse participation ratio $\sum_i w_i^2\ge0.05$,
* each of the leftmost and rightmost quarters of the chain carries at least $0.01$ of the emitter probability.

Here $w_i=|V_{i\alpha}|^2/(1-|V_{c\alpha}|^2)$ on the emitters. Call the remainder of D set B, unrelated to the generator denoted by the same letter. This tests concentration together with weight in far-separated regions. It is one operational filter, not an intrinsic definition of semilocalization. In particular a state may be localized on several separated sites without satisfying the two-end test.

## Results and limitations

The population and plateau columns are disorder means. SE is the sample standard deviation of the open signal divided by ten. It is descriptive given the rare large observations.

| $N$ | Open mean | SE | Open median | Largest draw's share | Closed mean | Rank correlation, open vs closed |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.00093485 | 0.000250 | 0.00023602 | 25.2% | 0.0030473 | 0.889 |
| 300 | 0.00040188 | 0.000145 | 0.00003994 | 25.0% | 0.0019812 | 0.937 |
| 1000 | 0.00026497 | 0.000139 | 0.00000677 | 40.3% | 0.0026961 | 0.972 |

All ratios below divide disorder means. The first six columns after $N$ use the full open mean as denominator. The last two use the closed mean.

| $N$ | D | P | DP | A | B | AB | Closed D | Closed A |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.95859 | 0.04141 | $-5.57\,10^{-8}$ | 0.91526 | 0.04861 | -0.00528 | 0.98325 | 0.95246 |
| 300 | 0.98713 | 0.01287 | $-1.85\,10^{-8}$ | 0.93780 | 0.05291 | -0.00358 | 0.99714 | 0.97265 |
| 1000 | 0.99810 | 0.00190 | $-2.39\,10^{-9}$ | 4.04671 | 3.06992 | -6.11850 | 0.99981 | 0.96850 |

The two signals both emphasize a weakly photonic interior band. The largest cavity weight seen anywhere in D is below 0.0018. Even after deleting the largest open observation separately at each size, D divided by the open mean is 0.947, 0.983 and 0.997 respectively. This comparison gives evidence about the band carrying the signal at those sizes.

**There is no positive accounting by individual closed modes in this calculation.** In particular A plus B plus the signed interference AB gives D. At $N=1000$ strong cancellation makes A alone exceed the full signal. For example draw 73, selected for having the largest closed value, has closed plateau 0.201775 and open signal 0.008740. Its A, B and AB terms are 0.088942, 0.075877 and $-0.156080$. The largest closed endpoint product has magnitude 0.389 on a state with cavity weight $1.23\times10^{-6}$, IPR 0.353 and emitter weights 0.481 and 0.337 in the two distant quarters. In contrast, draw 91, selected for the largest open signal, has A, B and AB terms 0.010733, 0.00000441 and $-0.0000485$. See [the spectral entries](leaders.txt).

The diagnostic supports overlap of the relevant states. It does not establish that precisely the same semilocalized modes account for a fitted exponent. Resolving modes can expose cancellations invisible in the closed plateau. The three open means multiplied by $N$ are 0.0935, 0.1206 and 0.2650, dropping to 0.0706, 0.0914 and 0.1597 after omission of the largest draw. These three noisy means do not determine a power law. No thermodynamic conclusion is based on them.

## Computation and checks

First solve the scalar convolution equation for $K$ by summing the equations for $K_X$. Then put $u(t)=\eta e^{-\eta t}$ and use
$$
 p_0=u*|K|^2,\qquad p=p_0+\gamma p_0*p,\qquad \eta v=u+\gamma u*p .
$$
The last two follow from the vacuum equation. The mean of $p_0$ alone is only 61.8%, 63.8% and 59.5% of the respective full means.

For a grid of spacing $h$, use composite trapezoidal convolution, with zero at time zero. For $y=f+c\,g*y$ this amounts to lower triangular power-series division with denominator $1-ch\sum_{j\ge0}g_j z^j+ch g_0/2$ and numerator $\sum_{j\ge0}(f_j-chg_jf_0/2)z^j$. The code uses Newton doubling with FFT convolutions, truncates to the requested horizon and checks the residual. Matrix multiplication evaluates the closed signals at the original eigenfrequencies by splitting a time index into a block number and within-block offset. No energy binning is used.

The saved rows use $(4p_{1/40}-p_{1/20})/3$ for each open observable. The $1/10$ mesh enters only the coarser extrapolation comparison. Across the 300 draws, the largest absolute change in any open term between the two finer raw meshes was below $9\times10^{-8}$, and between extrapolations below $7\times10^{-10}$. Independent full-density Liouvillian exponentials at $N=5,9$ for draw zero agreed on the window mean within $7\times10^{-12}$. For the observations with largest open value or largest absolute AB at each size, [refining again](crosscheck.txt) to $1/80$ changed the extrapolated terms by less than $2\times10^{-11}$. A direct non-Hermitian matrix exponential at age 1500 agreed with the refined extrapolated amplitude to within $6\times10^{-10}$. These are numerical consistency tests, without rigorous error certification.

Use Python with NumPy 2, SciPy and threadpoolctl. From this directory:

```text
python -I -B -X utf8 summarize.py
python -I -B -X utf8 leaders.py
python -I -B -X utf8 crosscheck.py
python -I -B -X utf8 modes.py --freq 40 --count 100 --rows repeated.txt --verify
python -I -B -X utf8 summarize.py repeated.txt
```

The last simulation uses a fresh output filename. The draw seed is the tuple $(13987,N,j)$ for zero-based draw $j$. [samples.txt](samples.txt) includes all terms, the number of states in A, largest D photon weight and the two mesh diagnostics. [summarize.txt](summarize.txt) contains the summaries. The data were calculated independently of the published disorder realizations.
