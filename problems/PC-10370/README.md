# PC-10370 · A sharp torus transition and a comparison with percolation of toppled sites

**Partial answer to [the Poisson sandpile question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010370/).** Let $D_L=M_L/L^2$ be the random first nonstabilizable density on the square torus. For Poisson input on the plane call a site fired if it topples at least once in some finite wired box. Define $\rho_{\rm perc}$ by the onset of an infinite nearest-neighbor cluster of fired sites. Write $u_m(r)$ for the probability the origin **does not** fire in the wired box $[-m,m]^2$ at density $r$. I obtain
$$
 D_L-\mathbb E D_L\longrightarrow0\quad\text{in probability},\qquad
 \rho_{\rm perc}\le\liminf_L\mathbb E D_L
 \le\limsup_L\mathbb E D_L
 \le\inf\{r:\ m^2 u_m(r)\longrightarrow0\}. \tag{1}
$$
In particular a subsequential threshold strictly below the lattice threshold would require an interval of **stabilizable** Poisson inputs with an infinite cluster of fired sites. A subsequential threshold strictly above it would require failure of the indicated finite-volume persistence decay above the lattice threshold.

I do not identify either bound with $\zeta_c(\mathbb Z^2)$. The lower comparison uses a localized percolation process and a sharp-threshold argument with small spatial shifts. It does not require an exponential decay hypothesis below $\rho_{\rm perc}$.

See [Fey, Levine and Wilson](https://arxiv.org/pdf/1001.3401), [Hoffman et al., Sec. 1.1](https://arxiv.org/pdf/2501.17938#page=4) for the convergence question and [the recent toppled-site percolation paper](https://arxiv.org/pdf/2603.29420) on uniqueness of an infinite cluster. I use the usual abelian least action principle. If nonnegative integer firing counts would leave heights at most three, every legal sequence is bounded by those counts. Indeed at a first excess firing all neighbors have sent no more than the proposed amounts. This also proves monotonicity of firing in the initial heights and the wired domain.

## 1. Finite graphs

A nonstabilizable torus configuration admits an infinite legal sequence. Some site therefore fires infinitely often and so must each neighbor in an exhaustive schedule. Conversely a stabilizing sequence cannot have fired every site. Subtracting one firing everywhere would give nonnegative counts with the same final state, violating least action. Thus one can stop once every site has fired or the configuration has stabilized.

Let $p_L(r)$ denote the nonstabilization probability on the torus with independent Poisson heights of mean $r$. By abelianness and the independent uniform labels of Poisson arrivals,
$$
 p_L(r)=\mathbb P(M_L\le N),\qquad N\sim\operatorname{Pois}(rL^2)
$$
with $N$ independent of the sequence of addition sites. If the torus stabilizes, some site never fires, hence neither does that site in its embedded wired box of radius $m=\lfloor L/4\rfloor$. Thus $1-p_L(r)\le L^2u_m(r)$, proving the upper comparison by Poisson concentration and $M_L\le3L^2+1$.

## 2. Two sharp-threshold facts

Here are details allowing unbounded Poisson inputs. Consider increasing events depending on at most $C n^2$ Poisson sites, with the parameter $r$ in a fixed compact subinterval of $(0,\infty)$. Write $P$ for their probability. Encode each site by the increasing Poisson quantile of a uniform number formed from independent fair bits. Use the [Boolean Talagrand influence inequality](https://arxiv.org/abs/1909.12067)
$$
 P(1-P)\le C\sum_b\frac{I_b}{1+\log(1/I_b)}
 \le \frac{C\sum_b I_b}{1+\log(1/\sup_b I_b)}, \tag{2}
$$
where $I_b$ is the probability that flipping bit $b$ changes the event. For the countable version, take deterministic lower dyadic approximations to all uniforms and pass to the limit. For each fixed finite set of sites the resulting indicators converge almost surely. For bit $j$ of a given site the conditional test is a threshold in its uniform, so influence is bounded by $2^{1-j}$, a summable majorant. This justifies (2) by the latter approximation directly.

Uniformly over these events one has
$$
 \sum_b I_b \le C \log\log n\,P'(r)+o(1). \tag{3}
$$
To see this, fix all other counts. The conditional test requires at least $j$ particles or is constant. For $j\ge1$ put $p_j=\mathbb P(\operatorname{Pois}(r)\ge j)$ and $a_j=\min(p_j,1-p_j)$. The influence at binary position $l$ is bounded by $2\min(a_j,2^{-l})$, since a flip moves the uniform by $2^{-l}$. Thus the site costs at most $C a_j(1+\log(1/a_j))$. Its contribution to the derivative is $p'_j=\mathbb P(\operatorname{Pois}(r)=j-1)$, by differentiation in that site's mean. For large $j$, $p_j\le C p'_j/j$ by the Poisson ratios and $\log(1/p_j)\le C j\log(j+2)$ using the first tail mass. Hence the cost is at most $C\log(j+2)p'_j$, adjusting the constant for bounded $j$. For $j\le(\log n)^2$ this gives (3) after averaging and summing. Larger thresholds contribute $o(1)$ even after summing over all sites by the factorial tail. The derivative formula follows from differentiating the finite product of the site laws in total variation.

For $p_L$, translation invariance gives $\sup I_b\le L^{-2}\sum I_b$ since any particular binary position has equal influence at every site. On the range $\epsilon\le p_L\le1-\epsilon$, either the total influence exceeds $L$ or (2) requires it to be at least $c_\epsilon\log L$. Thus the transition interval between those probabilities has length $O_\epsilon(\log\log L/\log L)$ on any fixed compact parameter interval.

This proves concentration of $D_L$. In detail, along any subsequence with a weak limit of $D_L$, two distinct support points would give two positive continuity points of the limiting distribution strictly between them, with distribution function bounded away from zero and one. Poisson concentration would give the same bounds on $p_L$ at both parameters, a contradiction. Boundedness then gives concentration about the mean along every subsequence.

For the second fact let $A$ be an increasing planar event supported on a box of side $O(n)$ and $A_j$ its union over integer translations of sup norm at most $j$. Suppose along a sequence $P_r(A)\ge c>0$ for fixed $r>0$. For any fixed $\delta,\eta>0$,
$$
 P_{r+\delta}(A_{\lfloor\eta n\rfloor})\longrightarrow1 . \tag{4}
$$
Otherwise all these translated unions on $[r,r+\delta]$ have probabilities bounded away from both endpoints along a subsequence. Put $l=\lfloor\sqrt n\rfloor$ and choose $j$ among multiples of $l$ with $j+l\le\lfloor\eta n\rfloor$. There is a choice of $j$ and parameter where the derivatives of the two probabilities at $j,j+l$ are both $O(1)$ and their difference in probabilities is $O(n^{-1/2})$. Indeed average their nonnegative derivatives over the parameter interval and then the indices. The average probability difference is $O(n^{-1/2})$ by telescoping. Apply these bounds to the sum of the two derivatives plus $\sqrt n$ times the probability difference.

For each bit of $A_j$ and each shift of norm at most $l$, the translated event is a subset of $A_{j+l}$. The corresponding shifted bit influence differs from its influence in the larger event by at most twice the probability difference, since the two functions must disagree before or after a flip. The $(2l+1)^2$ shifted bits are distinct. By (3) applied to the larger event, every influence of $A_j$ is therefore $O(n^{-1/2}+\log\log n/n)$. But (2) now forces total influence at least $c'\log n$ for $A_j$, contradicting (3). This proves (4).

## 3. From a torus avalanche to a local crossing

Suppose $p_L(r)\ge c>0$ along an unbounded sequence. Set $n=\lfloor L/1000\rfloor$. On the plane at density $r$ mark a vertex if it fires in its own centered wired box of radius $100n$. Declare a bond open if both endpoints are marked. This localized process is invariant under the square lattice symmetries, positively associated by monotonicity in independent heights, and has dependence range at most $202n$ in sup norm.

Run legal firings on the torus. At the first time a connected component of fired sites reaches torus sup diameter $20n$, it has diameter at most $40n+2$, since a single newly fired site joins at most four neighboring components of smaller diameter. This time exists on nonstabilization. The component lifts without wrapping to a planar box of side at most $82n$, by lifting around one member. Every member is marked in the analogous localized process on the torus. Indeed the history of firings in that component up to this time runs legally in the member's own wired box. No earlier outside firing could have sent a grain into the component without belonging to it.

The lifted component supplies a crossing in the short direction of some deterministic candidate rectangle of sides $2n,200n$. To see this, use a grid of centers on the torus with successive coordinate gaps at most $n$ and $O((L/n)^2)$ centers. Choose a pair of sites realizing the diameter and a path between them. In a coordinate with separation at least $20n$, place the short slab about a grid value within $n$ of their midpoint. Center the other coordinate within $n$ of the first site. The path fits the long extent, and trimming gives the crossing. Either orientation is allowed. Each candidate uses only a patch of side at most $402n$ in the original heights, so has exactly its planar probability. The bounded number of candidates implies a positive lower bound independent of the scale on the planar short crossing probability.

By [Köhler-Schindler and Tassion, Theorem 1](https://arxiv.org/pdf/2011.04618#page=2) for invariant positively associated bond processes, the planar long crossing of the $200n$ by $2n$ rectangle also has probability bounded below uniformly along this sequence. Apply (4) to this increasing local event with $\eta=1$. Every successful translate yields a long crossing of the fixed rectangle $[-99n,99n]\times[-2n,2n]$ by trimming. Thus its crossing probability at $r+\delta$ tends to one.

At one sufficiently large scale, on the grid $20n\mathbb Z^2$, call a center good if both the horizontal and rotated long crossings just obtained occur about it. The good process has a fixed dependence range in grid units and arbitrarily small bad probability. It percolates by the elementary contour argument. A surrounding star-connected bad circuit of length $m$ has at least $c_1m$ mutually independent sites by greedy spacing, and the number of such circuits is at most $C m^2 8^m$. The resulting sum plus the probability of a bad origin is less than one at sufficiently small bad probability. Here one uses the exterior vertex boundary of a finite nearest-neighbor good component, which contains a surrounding star circuit by tracing its outside square edges.

The two crossing paths at a center intersect, and for adjacent good centers the long path along their common direction intersects the transverse path at the other center by planarity. Hence the fired sites percolate at $r+\delta$, since marks are genuine wired firings. As $\delta>0$ is arbitrary, $\rho_{\rm perc}\le r$. For every $r>\liminf_L\mathbb E D_L$ the initial subsequence hypothesis holds by concentration or Markov's inequality and Poissonization. This proves (1).

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The checks concern the stopping rule and the Poisson influence estimate. They do not extrapolate threshold values.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
