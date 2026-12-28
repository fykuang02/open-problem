# An algebraic correction reproduces the two-dimensional gap collapse

**PC-4463, partial result.** A crossover with a pure power in the bulk fits the published two-dimensional curves to nearly the same precision as the logarithmic rescaling. Its scale approaches a constant times $N^{-1/(1-\gamma)}$ with an algebraic correction. There is also a mismatch between two possible interpretations of the logarithmic fit, which can be tested by measuring a low quantile.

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

For each window take 61 equally spaced values of $t$ including endpoints. Compute the square root of the mean over all sizes and grid points of $(Y_N(t)-\overline{Y}(t))^2$, with the mean over sizes taken separately at each $t$. Scatter in dex is

| $t$ window | Eq. (8) | Eq. (12) | $B_{\log}, C=1$ | algebraic |
|---|---:|---:|---:|---:|
| 0.5 to 2 | 0.08591 | 0.01717 | 0.21824 | 0.01720 |
| 0 to 2 | 0.08641 | 0.02375 | 0.21955 | 0.02435 |
| 0.5 to 3 | 0.07886 | 0.02580 | 0.20853 | 0.02570 |
| 0 to 3 | 0.07984 | 0.02795 | 0.21102 | 0.02824 |
| −0.375 to 2 | 0.08326 | 0.02529 | 0.22455 | 0.02558 |

These are exploratory comparisons of the same plots, with strong correlation among nearby points. The small differences between the two paired corrections do not support a preference. A fixed $t$ compares the same normalized position relative to the proposed crossover in each model. The raw $h$ intervals consequently differ.

## The two scales have different implications

Take the paired ansatz $F_N(h)\simeq S(h[NB_N]^{1/a})/(NB_N)$. Any positive increasing $S$ with $S(u)\sim A u^a$ at large $u$ gives a pure bulk power $A h^a$ if this matching remains valid into the bulk. A concrete admissible example is $S(u)=A u(1+u)^{a-1}$, extended to a CDF by capping at one after rescaling. The score above measures agreement across sizes with a free common shape, without fitting this example. In particular $B_{\rm alg}$ approaches a positive constant and needs no bulk log. At a fixed shape feature such as a unique prescribed logarithmic slope, the gap is proportional to $(N B_N)^{-1/a}$. After matching at $N_0$, the ratio of predicted gaps (logarithmic divided by algebraic) is 1.51 at $2^{18}$ and 2.05 at $2^{20}$. These numbers assume both shifts persist and share the same calibrated feature.

For a second test let $h_k$ solve $N F_N(h_k)=k$ with fixed positive $k$. This is an expected-count scale up to the normalization of the number of neighboring pairs per particle. It does not require independent gaps. Under the paired logarithmic fit, $S(u_k)\sim k B_{\log}\to0$. If the scaling relation holds with vanishing **relative** error down to these ranks and $S(u)\sim D u$ with $D>0$ at zero, monotonicity and inversion give

$$
h_k\sim(k/D)N^{-1/a}B_{\log}^{1-1/a}
\ \propto\ N^{-1/a}(\ln N)^{1.756696\ldots}.
$$

The algebraic model instead has $u_k$ tending to a finite positive constant for continuous strictly increasing $S$, giving $h_k\propto N^{-1/a}$ asymptotically. Both conclusions concern a finite-size CDF. Pointwise convergence at fixed scaled gap alone is insufficient for the first inversion.

In contrast, integrating a bulk density $g(h)\sim A' h^{a-1}[\ln(1/h)]^\xi$ gives $F_\infty(h)\sim (A'/a) h^a[\ln(1/h)]^\xi$ by differentiation of the proposed primitive. Solving $N F_\infty(h)=k$ gives the log exponent $-\xi/a=4.256696\ldots$ at $\xi=-2.5$, as in Eqs. (9)–(11). Identifying this bulk inversion scale with a fixed finite-size rank at crossover requires $N F_N$ of order one there. Eq. (12) gives order $1/B_{\log}$ instead. The horizontal-only column enforces the former normalization with the same proposed horizontal shift. A genuine bulk logarithm could still have additional corrections or a more complicated matching regime.

## Reproduction and limits

Run `python -B -I -X utf8 check.py` with Python 3 and no dependencies. To verify the embedded measurements, pass the [source PDF](https://arxiv.org/pdf/2011.10899) as one additional path. The script checks its digest, decompresses object 445, reads the first four long colored paths (259, 215, 259 and 252 vertices), and calibrates against the $10^{-10},1$ horizontal and $10^{-8},1$ vertical ticks. It interpolates linearly in log coordinates, retaining five decimals on a 0.025 dex grid. Repeating the first comparison directly on unsampled paths gave 0.01727 and 0.01754 dex for the two paired models. Path simplification and simulation uncertainty are unquantified. No new packings were simulated.

The comparison accounts for the observed fit without a multiplicative bulk log. It neither derives the algebraic amplitude from mechanics nor determines the actual asymptotic law. A targeted search for later work on two-dimensional gap logarithms did not identify a theoretical prediction that fixes this parameter.
