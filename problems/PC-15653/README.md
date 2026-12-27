# PC-15653 · Fixed-energy compactness and two independent translation symmetries at critical bandwidth

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015653/). For the **real** periodic block model of the question at $N/W^2\to\tau\in(0,\infty)$, all fixed bulk energies admit subsequential limiting point processes. Every such limit is stationary, simple and of unit intensity. Counts in compact intervals have uniformly bounded exponential moments of every fixed positive order.

For two distinct bulk energies, every joint subsequential limit is invariant under **separate translations** of the two processes. If either limiting marginal is ergodic, the joint limit is the product. The translation theorem remains valid with compact marks assigned by eigenprojectors, including block-mass probability measures on the unit circle. A quantitative version below transfers a two-energy window average to the prescribed centers. I do not prove marginal uniqueness, ergodicity or a formula for the crossover.

## 1. Intensity without the localized-regime hypothesis

I use [Fan and Zou](https://arxiv.org/abs/2609.23389), hereafter FZ, for the exact ensemble and normalization. The block diagonal variances include no factor of two. Their Lemma 2.1 applies without their small-bandwidth assumption and yields the interval factorial moment bound $(CN|I|)^k$ of (2.2). The following extraction from their density proof is useful because their finite versus infinite volume bound (2.39) by itself does not give an error tending to zero at criticality.

Write $p_N=\rho_{W,N}$ for the expected probability density of the empirical measure. Put $\eta=W^{-7/4}$ and $M_0=W\lceil W^{15/16}\rceil$. The critical sequence satisfies $N\ge2M_0$ eventually. Thus FZ Lemma 2.8, (2.66), compares the Cauchy smoothing $P_\eta*p_N$ with $P_\eta*p_{M_0}$ to error $O(W^{-D})$ on compact bulk subsets for arbitrarily large fixed $D$. By (2.65) the latter smoothing differs from $\pi^{-1}\operatorname{Im}m_{sc}(E+i\eta)$ by $O(W^{-1/32})$. Finally, FZ Lemma 2.2 gives
$$
 \|p_N\|_\infty\le C,\qquad \|p_N'\|_\infty\le C\sqrt{NW}.
$$
Splitting the smoothing integral at distance 1 bounds its difference from $p_N$ by $C\eta(1+\sqrt{NW}\log(1/\eta))=O_\tau(W^{-1/4}\log W)$. Consequently $p_N\to\rho_{sc}$ uniformly on compact bulk sets. FZ (2.40) supplies the same limit for the infinite-volume normalization $\rho_W$.

Now at centers $E_i$ (also allowed to move inside a compact bulk set) write $d_i=\rho_W(E_i)$. The mean density at unfolded coordinate $x$ is $p_N(E_i+x/(Nd_i))/d_i\to1$ locally uniformly. For an unfolded interval of length $s$, the count $Y$ satisfies
$$
 \mathbb E(1+u)^Y\le \exp(Csu),\qquad u\ge0 ,
$$
by the factorial series. This gives tightness on all compact windows by exhaustion and uniform integrability of every fixed count moment. The limit has Lebesgue intensity by testing continuous compactly supported functions. It charges no fixed endpoint almost surely. The second factorial bound then passes to intervals. Covering a compact interval by $O(1/s)$ cells of length $s$ gives probability $O(s)$ of a multiple point there, proving simplicity.

## 2. Two prescribed centers

Set $g=|E_1-E_2|>0$. The statement also works for moving centers when $g\sqrt{N/W}\to\infty$. Let $b_i$ be two desired translations, $B=\max_i|b_i|$. Choose $\alpha,\beta$ by
$$
 \alpha E_i+\beta=b_i/(Nd_i),\qquad
 |\alpha|+|\beta|\le C B/(Ng).
$$
For $B=o(g\sqrt{N/W})$, replace $H$ by $H'=(1+\alpha)H+\beta I$. There are $D=(3NW+N)/2$ independent Gaussian coordinates of variance $1/(3W)$ once there are at least three blocks. The relative entropy of the new law with respect to the old equals
$$
 \tfrac12 D[(1+\alpha)^2-1-2\log(1+\alpha)]+\tfrac32 NW\beta^2 .
$$
Pinsker's inequality bounds their total variation distance by $C(B/g)\sqrt{W/N}$. Thus any bounded statistic of the two configurations is insensitive to this common affine perturbation up to this error. The individual coordinate maps are
$$
 x\longmapsto (1+\alpha)x+b_i.
$$
Eigenprojectors stay unchanged because the order is preserved and the spectrum is simple almost surely by the discriminant polynomial and independent diagonal entries.

Take the joint Laplace functional with nonnegative compactly supported continuous tests, Lipschitz in the spatial coordinate uniformly in any marks. The dilation can be dropped at cost $O(|\alpha|(1+B))$. Indeed at center $i$ only points with $x$ in the union of two bounded-length intervals about $-b_i$ and $-b_i/(1+\alpha)$ can contribute. The expected count there is uniformly bounded by FZ (2.2), and the test displacement is $O(|\alpha|(1+B))$ there. Consequently the difference between translated and untranslated expectations is at most
$$
 C_{\rm tests}\left[\frac{B}{g}\sqrt{\frac WN}+\frac{B(1+B)}{Ng}\right]=o(1).
$$
For fixed translations this proves the asserted invariance of any joint limit by the determining class of Laplace tests. Compact marks preserve tightness by projection. For two fixed distinct centers, the estimate also allows independent averaging over translations of size $o(\sqrt{N/W})$, which can contain a diverging number of mean spacings. The averaged convergence problem and the fixed-center one are equivalent at this resolution. The averaging here is of observation positions with the original unfolding factors held fixed.

For a single center use just $\beta=b/(N\rho_W(E))$, giving a total variation error $O(|b|\sqrt{W/N})$. Finally, under separate translation invariance, weighting the first marginal by a bounded positive test of the second gives an invariant finite measure absolutely continuous relative to the first. If the first marginal is ergodic its Radon–Nikodym derivative is constant. This proves independence in that case, and one can exchange the marginals.

The comparison concerns the real model. The [characteristic polynomial results](https://arxiv.org/abs/2011.13457) and [complex critical crossover](https://arxiv.org/abs/2611.15085) motivate the question. Neither is used to deduce convergence of this real process.

## Check

Run `python -I -B -X utf8 check.py`. See the [output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
