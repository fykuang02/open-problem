# PC-90795 · Height-weighted joining and a Poisson criterion for the polygon amplitude

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090795/). **Partial result.** For even perimeter $n$, let $D(P)$ be the larger coordinate span of a square-lattice polygon, and $u_n=\mu^{-n}\sum_{|P|=n}D(P)$ with the translation convention of the problem. I obtain
$$
 \sum_{M\le n<2M} u_n=O(\log M),\qquad
 u_n=O(n^{-1/2}\log n).
$$
In particular **at every even length**
$$
 p_n\mu^{-n}\le C\frac{\log n}{n},\qquad
 S_n\le C n^{3/2}\log n .
$$
I also show that convergence to the proposed value is equivalent to the same limit after Poisson averaging in the half-perimeter. I cannot prove that smoothed limit.

The starting points are [Hammond on joining, §4](https://arxiv.org/abs/1808.09032) and [Hammond on pattern fluctuation, §4.2](https://arxiv.org/abs/1808.09597). I retain both physical heights in the arrow count, shift the dyadic intervals to include the cost of surgery, and smooth across lengths within marked shells. The target comes from [Cardy and Guttmann](https://arxiv.org/abs/cond-mat/9303035) as specified in [#5822](https://github.com/OpenRSI-Foundation/physics-commons/issues/5822).

## 1. A dyadic recursion with actual spans

Set $I_M=\{n:M\le n+16<2M\}$ and $W_M=\sum_{n\in I_M}u_n$, using only even lengths throughout. It suffices to consider large dyadic $M$. In a pair of polygons of lengths $j,k\in I_M$, rotate each to have height $D_i$ at least its width, and reflect the first vertically if needed so its lowest easternmost vertex ES has ordinate at most $-D_1/2$ when the top is zero. Each normalization has bounded multiplicity and preserves the weight. Also $D_i\ge\sqrt{|P_i|}-1$ by counting sites.

Use the Madras operation of the joining paper, §§4.1 and 4.3. There are at least $c\min(D_1,D_2)$ vertical placements of the second polygon giving a **global** joining plaquette after horizontal alignment. Here is the height refinement of its Lemma 4.11. Put the second top at
$$
 y(\mathrm{ES}_1)+l,\qquad
 0\le l\le\lfloor\min(D_1/4,D_2/2)\rfloor .
$$
Thus its vertical range contains the row of the first eastern extreme, and its top is at least $D_1/4$ below the first top. These are the two geometric tests in that lemma. The first-contact horizontal slide from the right is possible by vertical overlap. For clarity, let $X$ be the first polygon's maximal abscissa. At first contact a vertex of the second polygon on the shared ES row has abscissa at least $X$. Otherwise contact would have occurred earlier as it passed through $X$. The local modification removes at most two old edges per polygon and hence at most one old vertex. Each original extreme vertical line contains at least two vertices (an extreme vertex must have a vertical neighbor). Thus the second polygon still reaches at least $X$ before the final right shift by five, six or seven. The first polygon's new arcs use at most ten edges in total between distinct original vertices. Reaching $X+5$ would require all ten steps to go horizontally out and back to the same vertex, impossible. The first polygon therefore stays at or left of $X+4$. The final plaquette switch keeps the vertex set. This proves the strict eastern separation. The bounded surgery near contact is well below the first top for large $M$, so the northeast vertex stays on the left. The output span is at least $\max(D_1,D_2)-O(1)$ by locality, and its length is $j+k+16$, belonging to $I_{2M}$. Hence the sum of output spans over these arrows is at least $c' D_1D_2$ per pair.

For a given output the number of arrows is at most a constant times its number of global join plaquettes, by the inverse count in the proof of Lemma 4.12, in particular (4.9). This count does not require knowing the individual lengths. Cutting at the indicated plaquette identifies the two modified components. The bounded surgery has only boundedly many local inverses and bounded final shifts, so the lengths and relative placement have bounded ambiguity.

By Proposition 4.5 of the same paper the number of length-$n$ polygons with at least $h$ global join plaquettes is at most $C\mu^n\exp(-c h)$, **without** a high-count hypothesis. At $h=C_0\log M$ with $C_0$ large, the exceptional contribution after multiplying by $\mu^{-n}$, span and incoming multiplicity and summing over the block is $O(M^{-3})$: each of span and multiplicity is $O(M)$. For all other outputs use the logarithmic multiplicity bound. Since the cost $\mu^{-16}$ in the joining weights is constant, we have
$$
 W_M^2\le C\log M\,W_{2M}+C M^{-3}.
$$
Here the shift by 16 avoids boundary corrections under iteration. Also $p_n\le\mu^n$ by planar supermultiplicativity, (3.3) of the joining paper, so $W_M=O(M^2)$. Put $X_M=W_M/\log M$. If $X_M$ exceeds a sufficiently large fixed constant then $X_{2M}\ge X_M^2/C'$ with $X_M/C'>2$. Iteration contradicts polynomial growth. This proves the first bound by covering an unshifted interval by a bounded number of blocks.

## 2. Smoothing positive marked weights

Root and orient a polygon by starting at the origin and deleting its final closing edge. Each unrooted translation class gives $2n$ walks from zero ending at a neighbor of zero. Use the two interchangeable patterns of Definition 4.3 in the pattern paper. Each fills the boundary of its translated box and the lengths differ by two. We use the disjoint, switch-invariant slots of §4.2 on this **open walk**, keeping the closing edge fixed. Changing a slot preserves both endpoints, closure and both coordinate spans. This also follows directly from the boundary coverage and the unchanged attachment points.

Consider two weights on these walks, including the common factor $\mu^{-n}$.

* Weight by $D(P)$, giving total $a_n=2n u_n$.
* Additionally mark a vertex $v$ of the original polygon and use weight $|v|^2$ instead of span. The total is $a_n=4n S_n$ since the ordered pair sum of squared distances is $2n^2R^2$ and there are two directions. Freeze any slot containing the mark, leaving the vertex at the same spatial coordinate.

The shells under the remaining switches have constant non-fugacity weight. Indeed the slot family is unchanged and, for the second weight, the marked slot if present is unchanged. Each free slot has exactly two states. For $k$ free slots and shortest perimeter $n_0$ a shell's contribution at $n=n_0+2j$ is therefore a constant times
$$
 b_j=\binom{k}{j}p^j(1-p)^{k-j},\qquad p=\frac1{1+\mu^2}.
$$
By Kesten's pattern theorem as applied in §4.2 of the pattern paper, the number of length $n-1$ walks with fewer than $\delta n$ slots is at most $\mu^n\exp(-cn)$ for some $\delta,c>0$. We only need the bound on walks before imposing closure. Polynomial weights and at most one frozen slot leave an exponentially small error. For estimates at $n,n+2$, discard shells with $k<\delta n/2$ in both coefficients, and retain shells meeting either length. Thus $k\asymp n$.

For fixed $0<p<1$, extending $b$ by zero, one has
$$
 b_j+\sqrt k\,|b_{j+1}-b_j|
 \le \frac C{\sqrt k}\sum_{|i-j|\le 3\sqrt k} b_i .
$$
When $|j-kp|\le 2\sqrt k$, the adjacent ratio gives a relative difference $O(k^{-1/2})$ and at least a constant times $\sqrt k$ comparable terms. Otherwise let $d=|j-kp|$ and start at the larger of the adjacent masses. The difference is at most $C(d/k)$ times that mass by the adjacent ratios (use the ratio toward the smaller mass). In the first $\lfloor\sqrt k/2\rfloor$ steps toward the mean each ratio is at least $1+c_p d/k$ by $b_{i+1}/b_i=(k-i)p/((i+1)(1-p))$ or its reciprocal. The last half of these steps thus give at least $c\sqrt k\exp(c_p' d/\sqrt k)$ times the starting mass in sum. This proves the estimate, including the endpoint cases, after adjusting constants.

Summing shells gives for either choice
$$
 a_n+\sqrt n\,|a_{n+2}-a_n|
 \le \frac C{\sqrt n}\sum_{|l-n|\le C\sqrt n}a_l+C\exp(-cn).
$$
For the first choice the sum is $O(n\log n)$ by Section 1. This gives the claimed $u_n$ bound. Now $D\ge\sqrt n-1$, and $R^2\le 2D^2\le2nD$, giving both consequences.

## 3. A single smoothing kernel suffices

Set $s_m=S_{2m}$, zero for $m<2$. Suppose $\mathbb E s_{P_x}\to L$ for a Poisson variable of mean $x\to\infty$. On any fixed window $|k-m|\le A\sqrt m$, Poisson probabilities at mean $m$ are at least $c_A/\sqrt m$ by Stirling. Thus $\sum_{|k-m|\le A\sqrt m}s_k=O_A(\sqrt m)$ by positivity. Applying Section 2 to the second weight yields bounded $s_m$ and $|s_{m+1}-s_m|\le C/\sqrt m$.

Along any divergent subsequence, pass to a further subsequence on which the linearly interpolated functions $s_{m+t\sqrt m}$ converge locally uniformly to a bounded continuous $f(t)$, by these difference bounds. At Poisson mean $m+y\sqrt m$ the central limit theorem and boundedness imply
$$
 \int_{\mathbb R} f(t)\exp(-(t-y)^2/2)\,dt=\sqrt{2\pi}L
$$
for every fixed real $y$. This forces $f=L$: the bilateral Laplace transform of $(f-L)\exp(-t^2/2)$ is entire and vanishes on the real axis, so its Fourier transform vanishes too. Thus every subsequence has a further one tending at its center to $L$. The converse follows by bounded convergence in probability. The criterion requires Poisson-scale information, stronger than a single real-axis Abelian limit.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
