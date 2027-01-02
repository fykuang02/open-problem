# A finite-window test of the two Gardner exponents using the plotted simulation data

I reanalyze the two protocols at reduced temperature 0.00385 in [Li, Jin, Jiang and Chen, arXiv:2007.13953v2](https://arxiv.org/pdf/2007.13953v2), Figs. 1c and S4a. The two leading regimes of their Eqs. (5) and (6) can be checked **without fixing the microscopic time or specifying a crossover function**. This produces a strong loss of identifiability in the isothermal aging data. Over the last six waiting times the static range is approximately $2.1315\le\zeta_s\le2.5570$, while **every** $\kappa>0$ fits the large-box bands if the clock offset is unrestricted. The wider span of times in the main figure comes from changing the compression protocol.

## Observations used and error convention

The observable is the replica-pair caging susceptibility of their Eqs. (8)–(9), averaged over parents. Use the bottom and top size groups below, excluding the middle from asymptotic fits.

* **Quench.** Fig. 1c, all four compression durations at each size, followed by a short wait of one unit. Use $N=125,250,500$ as small and $4000,8000$ as large. There are five replicas per parent and 480 samples in this figure. The durations differ slightly by size. I retain each plotted abscissa.
* **Waiting.** Fig. S4a, filled symbols only, after rapid compression at rate 0.01. Use $125,500$ as small and $8000$ as large. The times are approximately 2.1, 3.1, 5.1, 9.1, 17.1, 33.1, 65.1 and 129.1. The open symbols are excluded. I do not use the rescaled data in panel b.

Take the plotted center $y$ and upper error length $e$ with bands $[y-2e,y+2e]$. The article identifies errors as standard errors. This is a **deterministic compatibility test**, with no claim of simultaneous confidence, Gaussianity or independence. If finite-size or time corrections can multiply the leading prediction by any factor in $[1-\epsilon,1+\epsilon]$, replace the prediction bands by
$$
 [a,b]=[(y-2e)/(1+\epsilon),(y+2e)/(1-\epsilon)].
$$
Corrections at distinct points are allowed to vary independently. The sizes and two-error convention are analysis choices. All estimates use displayed ordinates, with no correction for finite-replica bias. Scanning cutoffs is exploratory.

## A complete profile over positive exponents

For the small boxes impose $\chi=C N^{\zeta_s/3}$. Set $x=(\log N)/3$ and take log bands. At a proposed slope the allowed intercepts are intervals. A common intercept exists iff every pair intersects. Equal abscissae require intersecting bands. For $x_i<x_j$ the allowed slopes are
$$
 \frac{\log a_j-\log b_i}{x_j-x_i}\le\zeta_s\le
 \frac{\log b_j-\log a_i}{x_j-x_i}.
$$
Intersect with the positive axis.

For the large boxes impose $\chi=A[\log(t/\tau)]^\kappa$ with $\tau<\min t$. For fixed $r=1/\kappa>0$ the transformed bands $[a_i^r,b_i^r]$ must admit a straight line of positive slope against $\log t$. This takes care of both $A$ and $\tau$ because any such line has a zero strictly before all measured times and thus defines a valid clock. For an unrestricted line the conditions are particularly simple. For every triple with $x_i<x_j<x_k$, here $x=\log t$, let $w=(x_k-x_j)/(x_k-x_i)$. Write $M_r(u,v)=(wu^r+(1-w)v^r)^{1/r}$. The conditions are
$$
 M_r(a_i,a_k)\le b_j,\qquad M_r(b_i,b_k)\ge a_j .
$$
Necessity and sufficiency for three points follow by interpolation. The line parameters live in a plane, each band imposes a convex strip, and Helly's theorem in dimension two gives global sufficiency. All dynamic abscissae in each test are distinct. In the reported cases either an ordered pair forces a strictly positive slope or all raw bands overlap with positive width and a slight positive tilt works for any $r$. The generalized means increase with $r$ by Jensen, starting at the geometric mean. Their two inequalities give an interval found by scalar bisection with no exponent grid. The check also uses direct pairwise slope tests at six exponents. For a fixed $\tau$, ordinary log-band slope constraints on $\log\log(t/\tau)$ suffice.

## What changes as early times are removed?

The following approximate endpoints use $\epsilon=0$. A zero endpoint means an open limit. The two protocols are fit separately. The last column illustrates the effect of **imposing** the time parameter 0.0016 from Fig. 1.

| Protocol and time points | Static $\zeta_s$ | Free clock $\kappa$ | Fixed clock $\kappa$ |
|---|---|---|---|
| Quench, all four | empty | 0.2671 to 1.2885 | 0.9972 to 1.0619 |
| Quench, last three | 2.1814 to 2.5346 | 0.0920 to infinity | 0.8287 to 1.0619 |
| Waiting, all eight | empty | 0.0509 to infinity | 0.5354 to 1.8595 |
| Waiting, last seven | empty | all positive | 0.2997 to 1.8595 |
| Waiting, last six | 2.1315 to 2.5570 | all positive | 0 to 1.8595 |

**Correction to the seven-point row.** I thank Xiao Huang (Duke University) for identifying the transcription error and the binding lower pair in [review #19606](https://github.com/OpenRSI-Foundation/physics-commons/issues/19606). The [original table](https://github.com/fykuang02/open-problem/blob/10715b9e40545629da34733220ee68a32b2b2796/problems/PC-3587/README.md#L42) gave the lower endpoint as zero. For the seven retained $N=8000$ points, index the original eight times by $j=0,\ldots,7$ and write $t_j=10^{x_j/46.53165}$ for their plot coordinates $x_j$. Set $L_j=\log(t_j/0.0016)$. The band at $t_1\simeq3.0997$ ends at $74.80743$, below the band at $t_7\simeq129.0982$, which starts at $84.34860$. The maximum lower slope comes from this pair. The minimum upper slope uses $t_2\simeq5.0999$ and $t_7$. Hence the corrected fixed-clock interval, with the same two-error convention, is
$$
 \frac{\log(84.34860/74.80743)}{\log(L_7/L_1)}
 \le \kappa \le
 \frac{\log(109.77260/58.67428)}{\log(L_7/L_2)}
 \quad\text{or approximately}\quad
 0.299664789247 \le \kappa \le 1.859459692288 .
$$

The program checks all 21 pairs again using decimal arithmetic and verifies log-amplitude feasibility at both endpoints to numerical precision. With the clock free, the first constraint weakens as $\tau\uparrow t_1$, and the full profile above allows every positive exponent. The seven-point static fit is still empty. This row's dynamic intervals concern only the large-box data.

The last waiting-time row is especially direct. In unscaled plot units the six $N=8000$ intervals have common intersection $[84.34860,84.48648]$. Raising the endpoints to any positive power preserves a nonempty interior. Thus, under just these two asymptotes with free amplitudes and no lower cutoff on $\tau$, even fixing a feasible $\zeta_s$ leaves $\zeta_d=\zeta_s/\kappa$ unrestricted in $(0,\infty)$. Enforcing a physically plausible clock range or requiring demonstrable scale separation is extra information. Very large $\kappa$ may demand an extremely small clock.

For all four quench durations a common static fit requires at least 3.047 error lengths (rounded), or at least 5.114% multiplicative correction with two errors. Already the $N=125$ first lower endpoint exceeds the third upper endpoint. For all eight waiting times the corresponding requirements are 3.303 error lengths or 7.033% correction, driven by $N=500$. These values are obtained by bisection over nested bands. The quench free-clock dynamic upper endpoint moves from 1.2885 to 3.2063 at 1% correction, and is unbounded at 2%. The distinction between a fixed and a fitted clock matters even with small corrections.

These are constraints on specific asymptotic windows of published plots. They do not reject all scaling functions or fit a joint crossover, and they do not establish that no accessible window works. In particular the finite data here do not decide equality of the physical exponents. Raw parent-level observations, more sizes in the waiting-time protocol, independent clock constraints and a dynamical length measurement would help separate the two powers.

## Separate exponent ranges with an uncertain clock

Take $\tau\in[\tau_-,\tau_+]=[0.00016,0.016]$, an illustrative decade on either side of the published value. The interval is a sensitivity choice. For every ordered pair $t_i<t_j$ define $D_{ij}(\tau)=\log[\log(t_j/\tau)/\log(t_i/\tau)]$. Feasibility for a fixed $\tau$ is equivalent to
$$
 \log(a_j/b_i)\le\kappa D_{ij}(\tau)\le\log(b_j/a_i)
$$
for all pairs by the common-intercept test. The functions $D_{ij}$ are increasing. For any $\kappa$ in the free-clock profile the allowed $\tau$ intervals for these inequalities already share a common point in $(0,\min_i t_i)$. They share a point in the restricted range precisely if each intersects it, by interval intersection in one dimension. Thus intersect the free profile with all pairwise bounds
$$
 \log(a_j/b_i)/D_{ij}(\tau_+)\le\kappa\le
 \log(b_j/a_i)/D_{ij}(\tau_-).
$$
This retains one common clock for all large boxes. The independent leading amplitudes allow every feasible $\zeta_s$ to pair with every feasible $\kappa$ within a protocol. Taking their ratio gives the following rounded endpoints for $\zeta_d$.

| Window | Correction | Static $\zeta_s$ | Bounded-clock $\kappa$ | Dynamic $\zeta_d$ |
|---|---|---|---|---|
| Quench, last three | 0 | 2.1814 to 2.5346 | 0.6378 to 1.2610 | 1.7298 to 3.9740 |
| Quench, last three | 2% | 2.0948 to 2.6212 | 0.4985 to 1.4953 | 1.4009 to 5.2577 |
| Waiting, last six | 0 | 2.1315 to 2.5570 | 0 to 2.3092 | 0.9230 to infinity |
| Waiting, last six | 2% | 2.0449 to 2.6436 | 0 to 2.4567 | 0.8324 to infinity |

Even the bounded clock leaves the isothermal upper endpoint for $\zeta_d$ infinite. All four comparisons allow $\kappa=1$. They also admit substantial inequality of the exponents.

## Coordinate audit

The script stores measurements in internal PDF units. For the [v2 PDF](https://arxiv.org/pdf/2007.13953v2) used here (SHA-256 `6e3523cbe94bb283b81eac70d7619445b6d17fd59299bee7a0c7997771f23a3f`), the horizontal axis is $46.53165\log_{10} t$ and zero ordinate is zero susceptibility. The vertical scales are 38.39716 units per 20 in Fig. 1c and 56.93065 per 50 in Fig. S4a. Multipliers cancel in all reported intervals. I used the paired vertical error segments in the two vector forms, grouping by series in legend order. The positive and negative half-bar lengths agree within 0.0001 plot units. The displayed precision describes the digitization.

The optional function `extract(raw)` accepts PDF bytes and verifies the coordinates against both forms using only deflate decompression and parsing. With the matching PDF saved as `paper.pdf` in the study directory, run `python -B -c "from check import extract; print(extract(open('paper.pdf','rb').read()))"`. The main calculation needs only the embedded coordinate table.

## Research record

[PC-3587](https://openrsi.foundation/openrsi-physics/commons/p/PC-003587/) · Partial result · Revised after review of [#19328](https://github.com/OpenRSI-Foundation/physics-commons/issues/19328)

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script computes the static and aging intervals, tests six direct slope constraints, profiles correction sizes and checks the late waiting-time band intersection and bounded-clock profiles. No simulation rerun is implied.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
