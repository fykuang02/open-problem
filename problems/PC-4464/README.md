# Opposite protocol differences in the small-force and small-gap tails

**PC-4464, partial result.** The two preparations have similar plotted cumulative distributions at scaled argument 10. At 0.1 in the largest size, the compression curve lies below the decompression curve for gaps and above it for extended forces. This contrast survives an interpolation-free test. The data do not validate a protocol-independent linear regime across that window.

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

## A test independent of interpolation and of one effective count

Suppose a plotted point $(u,v)=(\log_{10}x,\log_{10}G)$ can move by $e$ dex per coordinate. For target $t=\log_{10}0.1$ every monotone curve through such boxes has

$$
\max_{u+e\le t}(v-e)\ \le\ \log_{10}G(0.1)\ \le\ \min_{u-e\ge t}(v+e).
$$

Subtract opposite endpoints across protocols. This test applies to the data coordinates retained by the figure, subject to the stated tolerance. Define $w=(1-1/a_f)/(1/a_h-1)=0.4231149\ldots$.

| $e$ in dex | $R_h$, outward rounded | $R_f$, outward rounded | lower bound on $R_f R_h^w$ |
|---|---:|---:|---:|
| 0 | 0.395 to 0.633 | 2.152 to 3.244 | 1.452 |
| 0.01 | 0.377 to 0.828 | 2.055 to 3.396 | 1.360 |
| 0.02 | 0.360 to 0.867 | 1.744 to 4.660 | 1.132 |

The last column uses unrounded endpoints. It addresses the possibility that counting particles differently in the two protocols could explain the opposite directions. In a common linear core suppose the scaling count is $M_p=r_p N$ for **both** observables and $M_p F_{jp,N}(s M_p^{-1/a_j})=D_j s$. Evaluating at the original scaled point gives

$$
G_{jp}(x)=D_j x r_p^{1/a_j-1},\qquad R_f R_h^w=1.
$$

The two exponents have opposite signs, but the magnitudes must obey this product identity for arbitrary $r_p>0$. If each of the four predictions may miss by a factor up to $K\ge1$ either way, the product is at most $K^{2(1+w)}$. Thus $K$ must reach at least 1.140 for the nominal coordinates at this one argument. At $e=0.02$ the model still requires $K\ge1.044$. This tests the **joint** hypothesis of a linear core here and a shared count correction. Independent force or gap metrics, nonlinear crossover, sampling noise or genuine preparation effects can evade it.

## Reproduction and scope

Run `python -B -I -X utf8 check.py`. To regenerate and verify the embedded numerical subset, pass the [source PDF](https://arxiv.org/pdf/2011.10899) as an additional argument. The standard-library script verifies its digest, decompresses objects 335 and 347, reads the centers of UC circular markers and the OC polyline vertices in panels (a) and (b), and uses the labeled log ticks. The OC origin is translated by 369.812 drawing units. The script stores only the brackets and vertices needed for these calculations, rounded to five decimals in dex. The coordinate perturbations are sensitivity checks.

The authors used roughly fixed total particle budgets per size (Sec. III), so the number of independent packings falls with $N$. In a linear tail, $O(N)$ opportunities per packing times $F=O(x/N)$ gives only $O(x)$ expected observations per packing. Thus the large-size discrepancies may be dominated by small counts. No confidence intervals follow without the underlying packings and dependence information. The tests use plotted size labels, without a sample-wise correction for rattlers.

[The CALiPPSO study, Appendix D and Fig. 10](https://arxiv.org/pdf/2203.05654) separates compression precontacts from genuine gaps. [Folena et al., Fig. 6](https://iris.uniroma1.it/bitstream/11573/1760556/1/Folena_The-geometry_2025.pdf#page=6) test force statistics in the random Lorentz gas. Neither comparison requires a common finite-size linear amplitude here. The original observation of similar bulk critical exponents can coexist with the differences measured above. Whether both protocols have positive finite slopes in the ordered limits $N\to\infty$ and then $x\downarrow0$ remains open.
