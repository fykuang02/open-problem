# Finite-size tail ratios and sampling sensitivity in jammed packings

**PC-4464, partial result.** At three of four matched sizes the plotted data are compatible with a common-count identity at scaled argument 0.1. Sampling uncertainty can account for the remaining discrepancy under a simple counting model. I withdraw the original claim of an obstruction and draw no conclusion about a protocol difference.

## Matched finite-size comparison

I used the three-dimensional monodisperse simulations in Figs. 1–2 of [Charbonneau et al.](https://arxiv.org/pdf/2011.10899v3), pp. 4 and 6–8. UC denotes compression from below and OC denotes decompression from above. Use the authors' plotted units and nominal sizes. For observable $j=h,f$ let $a_h=0.58731$, $a_f=1.42311$ and

$$
G_{jp}(x)=N F_{jp,N}(x N^{-1/a_j}),\quad
R_j(x)=G_{j,\rm UC}(x)/G_{j,\rm OC}(x).
$$

Here $f$ means extended forces. Linear interpolation in log coordinates gives the following ratios, using only sizes appearing in both protocols.

| $j,x$ | 256 | 1024 | 4096 | 16384 |
|---|---:|---:|---:|---:|
| $h,0.05$ | 0.574 | 0.783 | 0.756 | 0.393 |
| $h,0.1$ | 0.691 | 0.777 | 0.784 | 0.578 |
| $h,0.2$ | 0.820 | 0.836 | 0.805 | 0.708 |
| $h,10$ | 1.009 | 0.956 | 0.992 | 0.929 |
| $f,0.05$ | 1.080 | 1.403 | 1.418 | 2.814 |
| $f,0.1$ | 1.013 | 1.259 | 1.198 | 2.818 |
| $f,0.2$ | 0.952 | 1.181 | 1.307 | 2.132 |
| $f,10$ | 0.959 | 0.954 | 0.998 | 0.999 |

The secant exponent $\ln[G(0.2)/G(0.05)]/\ln 4$ would be 1 in a linear regime.

| Observable and protocol | 256 | 1024 | 4096 | 16384 |
|---|---:|---:|---:|---:|
| Gaps UC | 0.951 | 0.945 | 0.939 | 1.231 |
| Gaps OC | 0.693 | 0.898 | 0.894 | 0.806 |
| Forces UC | 1.222 | 1.221 | 1.004 | 1.126 |
| Forces OC | 1.314 | 1.345 | 1.063 | 1.326 |

Even allowing separate slopes, the best uniform multiplicative error factor for $G(x)=Dx$ on the largest-size **plotted vertices** in that interval is 1.204, 1.087, 1.076 and 1.461, respectively. Indeed the least maximum log error is half the range of $\log(G/x)$, attained at the midpoint. These are descriptive values for 5, 15, 6 and 18 plotted points.

## A common-count identity and the four sizes

Suppose a plotted point $(u,v)=(\log_{10}x,\log_{10}G)$ can move by $e$ dex per coordinate. For target $t=\log_{10}0.1$ every monotone curve through such boxes has

$$
\max_{u+e\le t}(v-e)\ \le\ \log_{10}G(0.1)\ \le\ \min_{u-e\ge t}(v+e).
$$

Subtract opposite endpoints across protocols. This test applies to the data coordinates retained by the figure, subject to the stated tolerance. Define $w=(1-1/a_f)/(1/a_h-1)=0.4231149\ldots$.

In a common linear core suppose the scaling count is $M_p=r_p N$ for **both** observables and $M_p F_{jp,N}(s M_p^{-1/a_j})=D_j s$. Evaluating at the original scaled point gives

$$
G_{jp}(x)=D_j x r_p^{1/a_j-1},\qquad R_f R_h^w=1.
$$

Write $P=R_f R_h^w$. With zero coordinate error the monotonicity brackets at $x=0.1$ give the following rounded values. The last column uses log-linear interpolation for comparison.

| $N$ | $R_h$ | $R_f$ | $P$ | interpolated $P$ |
|---:|---:|---:|---:|---:|
| 256 | 0.328314–1.039729 | 0.775122–1.182279 | 0.483844–1.201930 | 0.865693 |
| 1024 | 0.540767–1.057864 | 1.134384–3.225373 | 0.874566–3.303062 | 1.131372 |
| 4096 | 0.629637–0.874239 | 0.682244–2.095125 | 0.560960–1.979305 | 1.080586 |
| 16384 | 0.395075–0.632354 | 2.152237–3.243097 | 1.452912–2.671426 | 2.235246 |

Only the last bracket excludes 1. These data show no consistent finite-size obstruction. Changing coordinates by up to 0.02 dex tests reading error only. The output's residual factor is the lower endpoint of $P$ raised to $1/[2(1+w)]$ at the largest size. It is a descriptive property of a plot.

## A conditional sampling calculation at $N=16384$, $x=0.1$

I could not obtain the original whole packings or the event identifiers. As an explicit sensitivity model take a constant height per event on each curve. The following candidate steps $d$ in $G$ units approximate the small vertical increments. At every embedded point through $x=0.15$, $G/d$ lies within 0.009 of an integer. The plotted vertices can skip events, so the calibration is not unique. Round the two bracketing heights divided by $d$ to obtain possible integer counts. Rounding the interpolated height in the same way gives one representative choice.

| Curve | $d$ | possible counts | representative |
|---|---:|---:|---:|
| gaps UC | 0.0004118 | 16–24 | 22 |
| gaps OC | 0.0010424 | 15–16 | 15 |
| forces UC | 0.0030558 | 22–29 | 28 |
| forces OC | 0.0039045 | 7–8 | 8 |

Assume independent Poisson counts $U,O$ of means $\lambda_U,\lambda_O$ for the two preparations of one observable. Conditional on their sum, $U$ is binomial with success probability $p=\lambda_U/(\lambda_U+\lambda_O)$. Invert the two binomial tails at 0.0125 apiece and map both limits by $(d_U/d_O)p/(1-p)$. This gives at least 97.5% conditional coverage for the ratio of mean heights given exact units and counts. For $P$, multiply the endpoints for forces by the corresponding gap endpoints raised to $w>0$. Bonferroni coverage is at least 95% under the model, even with dependence between observables. The final column takes the outer envelope across all listed integer possibilities. It inherits the model calculation only if the correct counts are included and the units are correct.

| Quantity | representative estimate | independent log SE | count envelope |
|---|---:|---:|---:|
| $R_h$ | 0.5794 | 0.3348 | 0.1669–1.4334 |
| $R_f$ | 2.7392 | 0.4009 | 0.8316–10.1876 |
| $P$ | 2.1744 | 0.4252 | 0.3898–11.8640 |

Rounding the counts explains the difference from the interpolated $P$. The log standard errors use $s_j^2=1/U_j+1/O_j$ and, under independence of all four counts, $s_P^2=s_f^2+w^2s_h^2$. Thus $\ln(P)/s_P=1.83$ approximately. This small-count approximation is only a diagnostic.

### How much could packing membership matter?

At fixed exposures, take $M$ equal-weight packings in one protocol, with gap and force counts $k_i,l_i$ of totals $K,L$. A bootstrap resamples $M$ packings with replacement, using the same index for both observables. Linearizing $\alpha\log K+\beta\log L$ at the observed totals gives conditional bootstrap variance

$$
\sum_i\left(\alpha k_i/K+\beta l_i/L\right)^2-(\alpha+\beta)^2/M.
$$

Indeed, each draw contributes one summand before squaring, with mean $(\alpha+\beta)/M$. For nonnegative weights and $M\ge K+L$, the first term is at least $\alpha^2/K+\beta^2/L$ by integrality and nonnegative cross terms. Placing each event in a separate packing attains it. Concentrating all events in one packing attains the upper bound $(\alpha+\beta)^2$. These are extrema over allocations without mechanical constraints.

Use representative totals and $M=134,336$ for UC and OC respectively, approximating the particle budgets of 2.2 and 5.5 million in Sec. III. Adding the two protocol variances under independent resampling, then taking square roots, gives these possible natural-log errors.

| Weights $(\alpha,\beta)$ | statistic | minimum | maximum |
|---|---|---:|---:|
| $(1,0)$ | $R_h$ | 0.319 | 1.411 |
| $(0,1)$ | $R_f$ | 0.388 | 1.411 |
| $(w,1)$ | $P$ | 0.400 | 2.007 |

These are linearized errors. A resample can have zero counts. Actual uncertainties require event and exposure records by packing, including their normalization. No population-level protocol effect is resolved here.

## Reproduction and scope

Run `python -B -I -X utf8 check.py`. To regenerate and verify the embedded numerical subset, pass the [source PDF](https://arxiv.org/pdf/2011.10899) as an additional argument. The standard-library script verifies its digest, decompresses objects 335 and 347, reads the centers of UC circular markers and the OC polyline vertices in panels (a) and (b), and uses the labeled log ticks. The OC origin is translated by 369.812 drawing units. The script stores only the brackets and vertices needed for these calculations, rounded to five decimals in dex. The coordinate perturbations are sensitivity checks.

The authors used roughly fixed total particle budgets per size (Sec. III), so the number of independent packings falls with $N$. In a linear tail, $O(N)$ opportunities per packing times $F=O(x/N)$ gives only $O(x)$ expected observations per packing. Thus the large-size discrepancies may be dominated by small counts. No calibrated packing-level confidence intervals follow without the underlying packings and dependence information. The tests use plotted size labels, without a sample-wise correction for rattlers.

[The CALiPPSO study, Appendix D and Fig. 10](https://arxiv.org/pdf/2203.05654) separates compression precontacts from genuine gaps. [Folena et al., Fig. 6](https://iris.uniroma1.it/bitstream/11573/1760556/1/Folena_The-geometry_2025.pdf#page=6) test force statistics in the random Lorentz gas. Neither comparison requires a common finite-size linear amplitude here. The original observation of similar bulk critical exponents can coexist with the differences measured above. Whether both protocols have positive finite slopes in the ordered limits $N\to\infty$ and then $x\downarrow0$ remains open.


See the [output](check_output.txt) and [revision record](log.md).
