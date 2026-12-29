# Four finite-size gap curves do not distinguish logarithmic scaling from alternative shifts

**PC-4463, partial result.** A pure-power control, with its exponent fitted on one window and held fixed, gives lower scatter than either the paired logarithmic shift or the paired algebraic correction in each of the five comparisons below. It changes the finite-size exponent. Its role is to check the discriminatory power of the plots. These four curves do not single out any one of the forms as the physical explanation. I withdraw the earlier large-size gap predictions and the asymptotic interpretation of the algebraic fit.

## What was measured

I used the four vector curves in Fig. 4(a) of [Charbonneau et al., arXiv:2011.10899v3](https://arxiv.org/pdf/2011.10899v3), pp. 5–6 and 10. They concern decompressed soft disks with 20% lognormal polydispersity and $N=256,1024,4096,16384$. Write $F_N$ for their plotted CDF, $a=1-\gamma=0.58731$ and $N_0=2048$, the geometric midpoint of the sizes. Define a horizontal and a vertical factor by

$$
t=\log_{10}h + a^{-1}\log_{10}(N B_N),\qquad
Y_N(t)=\log_{10}[N C_N F_N(h)].
$$

Their Eq. (8) uses $B=C=1$. Eq. (12) with the fitted $\xi=-2.5$ uses $B=C=B_{\log}=(\ln N/\ln N_0)^{-2.5}$ up to fixed changes of axes. Compare it to

$$
B=C=B_{\rm alg}=\frac{1+100/\sqrt N}{1+100/\sqrt{N_0}}.
$$

I chose the amplitude by approximating the end-to-end shift in Eq. (12). In fact $B_{\log}(256)/B_{\log}(16384)=(14/8)^{2.5}$ and $(1+100/16)/(1+100/128)$ is close. The largest absolute difference of the two $\log_{10}B$ values over **all integer sizes** in the interval is 0.009975 dex. This near coincidence involves both axes. $N B_{\rm alg}$ is a scale parameter and need not count physical particles.

## Adding a pure-power control

Set $B=C=(N/2048)^p$. For each window take 61 equally spaced values of $t$ including endpoints. Compute the root mean square of $Y_N(t)-\overline{Y}(t)$ over all sizes and grid points, taking the mean over sizes separately at each $t$. The direct analysis interpolates the original vector paths linearly in log coordinates. Scanning $p=-1,-0.999,\ldots,0$ on $0.5\le t\le 2$ gives $p=-0.367$. This is a grid minimizer. It stays fixed in the remaining four windows.

| $t$ window | Eq. (8) | Eq. (12) | $B_{\log}, C=1$ | algebraic | pure power |
|---|---:|---:|---:|---:|---:|
| 0.5 to 2 | 0.085911 | 0.017274 | 0.218271 | 0.017543 | 0.015650 |
| 0 to 2 | 0.086796 | 0.024120 | 0.219299 | 0.025167 | 0.020467 |
| 0.5 to 3 | 0.078818 | 0.026018 | 0.208494 | 0.025892 | 0.023625 |
| 0 to 3 | 0.079843 | 0.028083 | 0.210999 | 0.028863 | 0.024765 |
| −0.375 to 2 | 0.083270 | 0.025334 | 0.224589 | 0.025618 | 0.022745 |

These rms values are in dex. For comparison, using the original 0.025 dex resampling gives 0.017169, 0.017196 and 0.015515 for the paired logarithmic, algebraic and pure-power columns in the first window. The ordering of these three is the same on the raw and resampled paths in that window. On the other four windows the pure power still scores lowest among the three with either extraction method.

The pure-power substitution gives $NB_N\propto N^{0.633}$ and changes the exponent of the finite-size scale. Its low residual does not justify replacing the theoretical exponent. The five windows overlap, the log-coordinate ordinates are correlated and the fit parameters were selected in different ways. There is no out-of-sample comparison. A common $t$ also corresponds to different raw $h$ intervals across models. At the four observed sizes the added term $100/\sqrt{N}$ is 6.25, 3.125, 1.5625 and 0.78125. Its amplitude was selected to mimic the logarithmic shift. There is no basis here for extrapolating it or attributing an asymptotic gap law to these data.

## Conditional diagnostic for two uses of the logarithmic shift

To distinguish a rescaled CDF feature from an expected-count rank, write the paired relation as $F_N(h)\simeq S(h[NB_N]^{1/a})/(NB_N)$. At fixed positive scaled argument with $S$ nonzero, $NF_N$ is of order $1/B_N$. For the logarithmic shift this count grows with $N$.

Let $h_k$ solve $N F_N(h_k)=k$ with fixed positive $k$. This is an expected-count scale up to the normalization of the number of neighboring pairs per particle. It does not require independent gaps. Under the paired logarithmic fit, $S(u_k)\sim k B_{\log}\to0$. If the scaling relation holds with vanishing **relative** error down to these ranks and $S(u)\sim D u$ with $D>0$ at zero, monotonicity and inversion give

$$
h_k\sim(k/D)N^{-1/a}B_{\log}^{1-1/a}
\ \propto\ N^{-1/a}(\ln N)^{1.756696\ldots}.
$$

The inversion concerns a finite-size CDF. Pointwise convergence at fixed scaled gap alone is insufficient.

In contrast, integrating a bulk density $g(h)\sim A' h^{a-1}[\ln(1/h)]^\xi$ gives $F_\infty(h)\sim (A'/a) h^a[\ln(1/h)]^\xi$ by differentiation of the proposed primitive. Solving $N F_\infty(h)=k$ gives the log exponent $-\xi/a=4.256696\ldots$ at $\xi=-2.5$, as in Eqs. (9)–(11). Identifying this bulk inversion scale with a fixed finite-size rank at crossover requires $N F_N$ of order one there. Eq. (12) gives order $1/B_{\log}$ instead. The horizontal-only column enforces the former normalization with the same proposed horizontal shift. A genuine bulk logarithm could still have additional corrections or a more complicated matching regime.

## Reproduction and limits

Run `python -B -I -X utf8 check.py` with Python 3 and no dependencies. To verify the embedded measurements, pass the [source PDF](https://arxiv.org/pdf/2011.10899) as one additional path. The script checks its digest, decompresses object 445, reads the first four long colored paths (259, 215, 259 and 252 vertices), and calibrates against the $10^{-10},1$ horizontal and $10^{-8},1$ vertical ticks. It interpolates linearly in log coordinates, retaining five decimals on a 0.025 dex grid. The optional PDF argument also runs the direct grid search and produces the second table in [the saved output](check_output.txt). With no PDF, the script tests the fixed exponent on embedded samples. Path simplification and sampling uncertainty remain unquantified. No new packings were simulated. See the [work record](log.md).
