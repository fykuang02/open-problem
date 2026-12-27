# PC-12914 · A separation of typical fluctuation scales within the linear regime

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012914/) · [Chatterjee and Dey, Theorem 1.7 and question (e) on p. 12](https://arxiv.org/pdf/1309.5757) · [One-dimensional comparison](https://arxiv.org/abs/2610.37180)

**Partial answer.** For $d\ge2$, $0\ne v\in\mathbb Z^d$, let $T=T_\alpha(0,nv)$ and $\delta=\alpha-2d-1>0$. The order of typical fluctuations **does depend on** $\alpha$. More precisely:

* If $0<\delta<1/(2d-1)$ and $\beta=(1-(d-1)\delta)/(1+\delta)>1/2$, then for every nonnegative $w_n=o(n^\beta)$,
$$
 \sup_{a\in\mathbb R}\Pr(T\in[a,a+w_n])\longrightarrow0.
 \tag{1}
$$
* If $\delta>d$, then $\operatorname{Var}T\le C n$.

Thus even interquantile widths cannot have a common order up to parameter-dependent constants across the linear regime. In particular centering by the mean does not remove the separation. I do not determine exact exponents, sharp transition locations, or the shapes of normalized limiting laws. The argument for (1) does not assume such laws exist.

Throughout, distances and edge lengths are in $\ell_1$. Write $\tau_e$ for the independent exponential times. Geodesics exist, are simple, and are almost surely unique. Indeed the expected number of simple paths of time at most $t$ starting at any fixed site is at most $\exp(\Lambda t)$, with $\Lambda=\sum_{z\ne0}|z|^{-\alpha}$. For paths of $j$ edges bound the joint density by the product of rates and use the time simplex volume $t^j/j!$. Sum over paths, then use continuity for ties. These facts remain true when all edges of length at least an integer $R\ge2$ are deleted. Write $T_R$ for the resulting time. We use $T\le T_R\le D_n$, where $D_n$ is the cost of a fixed shortest nearest-neighbor path. Its gamma law gives exponentially small tails beyond $C n$, including the truncated second moment there. Theorem 1.7 in the source gives $T\ge c n$ with probability tending to one.

## 1. Sparse marks along selectable paths

For independent vertex marks of probabilities at most $q$, let $N(M)$ be the maximum number of distinct marked vertices on any path of total geometric length at most $M$ from zero. The paths may use arbitrary jumps. For integers $M\ge1$ and $1\le j\le M+1$,
$$
 \Pr(N(M)\ge j)\le [C_d q(M/j)^d]^j .
 \tag{2}
$$
In fact, order the first visits to $j$ different marks. Their successive displacement lengths from zero sum to at most $M$. Weight the list by $\exp[-(j/M)\sum |\Delta x|]$, paying at most $e^j$ to remove this weight. Sum freely over displacements and use $\sum_{z\in\mathbb Z^d} e^{-s|z|}\le C_d s^{-d}$ for $0<s\le2$. The probability factor $q^j$ is taken before dropping distinctness. Larger $j$ are impossible. Consequently
$$
 \mathbb E N(M)\le C_d\min(Mq^{1/d},M^d q).
 \tag{3}
$$
For $M q^{1/d}\ge1$, sum (2) above a sufficiently large multiple of $M q^{1/d}$ by a geometric series. Otherwise count all marks in the ball. Both estimates also apply to marks restricted to a fixed color class by setting the others to zero.

Assign each unordered edge to its lexicographically smaller endpoint. Fix a small $a>0$ and for dyadic $r=1,2,4,\ldots$ mark a vertex if it owns an edge of length in $[r,2r)$ with $\tau_e\le a|e|$. Same-scale marks are independent, of probabilities at most
$$
 q_r=C_d a r^{d+1-\alpha}=C_d a r^{-d-\delta},
$$
by summing over displacements. Take $a$ small enough that $q_1\le1$. For a simple path of total length in $(M/2,M]$, the total length spent on these fast edges is at most
$$
 4\sum_{r\le M} r N_r(M),
$$
since a vertex on the path owns at most two used edges. Here and below sums in $r$ are dyadic.

With probability at least $1-C M^{-\delta}$ this bound is at most $M/4$, simultaneously for all such paths. To verify it impose
$$
 N_r(M)\le K M q_r^{1/d}+\epsilon(M/r)^{1/2}
$$
at each scale. First choose $K$ so that $C_d/K^d\le1/2$ in (2). Choose $a$ and $\epsilon$ sufficiently small since $\sum r q_r^{1/d}=O(a^{1/d})$ and $\sum_{r\le M} r(M/r)^{1/2}=O(M)$. At failure take $j$ the smallest integer strictly above the threshold. Save the first factor in (2) and bound the others by $1/2$. This gives failure probability at scale $r$ at most
$$
 C q_r M^d 2^{-\epsilon(M/r)^{1/2}}
 \le C M^{-\delta}(M/r)^{d+\delta}2^{-\epsilon(M/r)^{1/2}} .
$$
Summation proves the assertion.

Outside this exception every such path costs at least $aM/4$. Summing over $M=2K_0n,4K_0n,\ldots$ for sufficiently large integer $K_0$, and using $D_n$, gives
$$
 \Pr(\text{some simple path from zero of time }\le D_n
      \text{ has length }>K_0 n)\le C n^{-\delta}.
 \tag{4}
$$
This applies to the original and all the deleted-edge geodesics at once.

## 2. An interval bound from deleting possible shortcuts

Take $R\to\infty$ with $R\gg\log n$, $R=o(n)$. For a deterministic interval $I$ of width $w$, first bound the case that $T\in I$ and its geodesic uses an edge of length at least $R$. On the good event of (4) the edge has an endpoint within $K_0 n$ of zero. For a fixed edge condition on all other times. The infimum among simple paths using the edge is $\tau_e$ plus an offset independent of $\tau_e$. Hence the interval costs at most $w|e|^{-\alpha}$ when this edge is used. Summing gives
$$
 \Pr(T\in I,\ \text{some geodesic edge has length }\ge R)
 \le C n^{-\delta}+C w n^d R^{-d-1-\delta}.
 \tag{5}
$$

Now reveal only the edges of length less than $R$. With probability $1-o(1)$ their geodesic has geometric length at most $K_0n$ and time at least $cn$. Also for every pair in the ball of radius $2K_0 n$, a prescribed shortest nearest-neighbor route of length $l$ has cost at most $C(l+R)$. The last statement follows by a gamma tail and a union bound over polynomially many pairs. Increase $C\ge1$ once and for all. These three conditions are measurable using the revealed edges alone, even though (4) and the lower bound for $T$ were used to estimate their probability.

On that event sample vertices of the truncated geodesic starting at zero, each next vertex the first where the elapsed cost since the preceding sample reaches $A R$, with $A=20C+10$. Every individual edge costs at most $2CR$, by the route bound and geodesicity. Thus there are at least $c_1 n/R$ completed sample segments for all large $n$. Any two sample vertices are farther apart than $10R$, since the geodesic between them costs at least $A R$ but the route costs at most $C(l+R)$. At least half the segments have geometric length at most $C_1 R$ by (4)'s length bound and the number of segments. Select at least a constant fraction of these with no shared endpoint by taking alternate index parity.

Around the two sample endpoints of each selected segment take balls of radius $R$. They are pairwise disjoint. Every edge from one ball of a pair to the other is unrevealed, with length between $R$ and $(C_1+2)R$. If any has cost at most $R$, two of the prescribed nearest-neighbor routes and that edge replace the segment at cost at most $(4C+1)R$, saving at least $R$. A walk with repetitions is sufficient since cycles may be erased. Conditional on the revealed times the candidates are independent and the rate sum per segment is at least $c_2 R^{2d-\alpha}$. Therefore
$$
 \Pr(T=T_R)\le o(1)+\exp(-c_3 n/R^{1+\delta}).
 \tag{6}
$$
If the original geodesic uses no deleted edge, equality necessarily holds. Combining (5)–(6) bounds the concentration probability uniformly in $I$.

For (1) take $R=\lfloor n^{1/(1+\delta)}/b_n\rfloor$ with $b_n\to\infty$ sufficiently slowly that $R\gg\log n$ and
$$
 w_n n^{-\beta} b_n^{d+1+\delta}\to0.
$$
The last quantity has the order of the second term of (5), and (6) tends to zero. This proves typical anti-concentration without inferring it from a large variance.

## 3. A variance upper bound at fast decay

For the original geodesic $\gamma$,
$$
 \operatorname{Var}T\le 6e\,\mathbb E\sum_{e\in\gamma}\tau_e^2 ,
 \tag{7}
$$
where the constant uses Euler's number. Apply independent-coordinate variance tensorization. With all other times fixed, $T$ is constant or a constant plus $\min(\tau_e,b)$ for a positive threshold $b$, the edge used just when $\tau_e<b$ apart from null events. In mean-one exponential units let $X$ be the rescaled time and $z$ the threshold. For $z\le1$, $\operatorname{Var}\min(X,z)\le\mathbb E(z-X)_+^2\le z^3$ while $\mathbb E[X^2;X<z]\ge e^{-1}z^3/3$. For $z\ge1$ use $\mathbb E X^2=2$ and the same lower bound at one. This proves the single-coordinate bound. For the countable product, apply the finite tensorization inequality to conditional expectations on initial coordinates of an enumeration and use Jensen for each independent resampling, then $L^2$ convergence since $T\le D_n$.

On the exceptional event in (4) use $\sum_{e\in\gamma}\tau_e^2\le D_n^2$. Its contribution to the mean is at most $C n^{2-\delta}+O(e^{-c n})$ by splitting at $D_n=C n$. Otherwise take $M=K_0 n$ in (3). Costs at most one contribute at most $M$. For dyadic $r\ge1$ group the costs in $(r,2r]$.

* For edges of length at least $r/8$, mark their owners whenever such an edge costs at most $2r$. The marks are independent with probability at most $\min(1,C r^{d+1-\alpha})$, by summing over all lengths. By (3) and at most two uses per owner the expected contribution at this scale is at most $C r^2 M r^{-1-\delta/d}=CM r^{1-\delta/d}$.
* For shorter edges the prescribed nearest-neighbor alternative must cost more than $r$ for the edge to be used. Mark a vertex whenever any such alternative from it of length below $r/8$ costs more than $r$. A gamma bound at exponential parameter $1/2$ and a union bound give probability at most $C e^{-c r}$. These marks use only nearest-neighbor edges within distance $r$ of the vertex. Color by coordinate residues modulo $2r+3$ to obtain independence within each of at most $C r^d$ classes. Applying (3) separately gives scale cost at most $C M r^{d+2}e^{-c' r}$.

Both dyadic series converge for $\delta>d$. This proves the stated variance bound by (7). For example, taking $\delta=1/(4d)$ in (1) and comparing with $\delta=d+1$ separates the two regimes in every dimension in the question.

Run `python -I -B -X utf8 check.py` for checks of the exponent separation, the conditional edge identity and the shortcut geometry. The proof makes no fit to sampled passage times.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
