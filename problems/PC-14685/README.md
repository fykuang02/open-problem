# Dimension-independent noise tolerance for cubic fermion mode recovery

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14685](https://openrsi.foundation/openrsi-physics/commons/p/PC-014685/). Related threads include [#6575](https://github.com/OpenRSI-Foundation/physics-commons/issues/6575).

I use the periodic simple cubic model and the normalized two-particle matrix convention in [Qingyun Qian, #6575](https://github.com/QingyunQian/OpenProblemHunter/blob/92452292933359d053827dc1d7c38fca424f8976/problems/PC-014685-result/proof.md), following [Piazza](https://arxiv.org/abs/hep-th/0506124). Qian recovered the sites exactly from a commutant. That commutant can change discontinuously under small errors. Here both the entanglement criterion and reconstruction admit quantitative versions. Write $N=L^3$, $L\ge3$. In the unknown site basis $e_i$ the ideal interaction on the exterior square is $W=gP$, $g\ne0$, with $P$ the orthogonal projection onto the wedge pairs joined by bonds.

## Entropy curvature controls distance to a site basis

For any orthonormal basis $U=(u_l)$ and two-particle generator $V$, put
$$
 C_V(U)=\tfrac14\sum_{I,l} S_l''(0;I),\qquad
 A_l=d\Gamma_2(|u_l\rangle\langle u_l|).
$$
The sum is over unordered occupied pairs $I$ from $U$ and all modes $l$. Here $S$ is the single-mode linear entropy in the interaction picture. The flip formula of #6575 gives
$$
 C_V(U)=\sum_l\|[V,A_l]\|_{\rm HS}^2\le4\|V\|_{\rm HS}^2
$$
since a transition between wedge pairs changes at most four occupations. In particular square roots of these sums are subadditive in $V$.

Let $p_{il}=|\langle e_i,u_l\rangle|^2$, and $N(i)$ denote graph neighbors. In the site basis $A_l$ only connects wedge pairs sharing a spectator. Hence
$$
 C_W(U)=g^2\sum_{l,i\ne j} p_{il}p_{jl}
      |(N(i)\triangle N(j))\setminus\{i,j\}|
 \ \ge\ 8g^2\left(N-\sum_{il}p_{il}^2\right).
$$
Indeed distinct vertices have at most two common neighbors and adjacent ones at most one. A two-step displacement with two nonzero coordinates has two possible orders, while a displacement in one coordinate allows two equal-sign directions only for the period-four half turn. Adjacent vertices share a neighbor only for period three.

Let $d_F(U)$ be the least Frobenius distance to a relabeled and rephased site basis. Decompose the doubly stochastic matrix $p$ into a convex combination of permutation matrices. Some permutation has sum of selected $p$ entries at least $\sum p_{il}^2$, and the sum of their square roots is no smaller. Thus
$$
 d_F(U)^2\le2\left(N-\sum_{il}p_{il}^2\right)
 \le C_W(U)/(4g^2).
$$
For instance, if $\widetilde W=W+E$ and $C_{\widetilde W}(U)$ is within $\eta$ of its infimum, comparison with the true site basis gives
$$
 d_F(U)\le(4\|E\|_{\rm HS}+\sqrt\eta)/(2|g|).
$$

## Recovering every site under operator norm noise

Suppose we have a Hermitian matrix $H$ with $\|H-P\|\le\delta\le1/32$ in operator norm. For known $g$ take $H=\widetilde W/g$. With unknown $g$ and $\|E\|\le\epsilon |g|$, $\epsilon<1/2$, use the signed eigenvalue of $\widetilde W$ of greatest modulus as the divisor. By the eigenvalue perturbation bound this gives $\delta=2\epsilon/(1-\epsilon)$ as an upper bound, so $\epsilon\le1/65$ suffices.

Select unit rays $x$ admitting six orthonormal vectors $y_j\in x^\perp$ such that
$$
 \|(I-H)(x\wedge y_j)\|\le\delta,\qquad 1\le j\le6.
$$
All true sites qualify by choosing their neighbors. I show that every qualifying ray has squared overlap at least $1-12\delta^2$ with one site.

Write $T_x y=x\wedge y$ and $L_x=T_x^\dagger P T_x$. Then $0\le L_x\le I$. With $p_i=|\langle e_i,x\rangle|^2$ the diagonal at $i$ is $\sum_{j\sim i}p_j$ and the off-diagonal entries on bonds have squared modulus $p_i p_j$, all others zero. Consequently
$$
 \operatorname{Tr} L_x=6,\qquad
 \operatorname{Tr} L_x^2=\sum_{i,j} p_i p_j
   (|N(i)\cap N(j)|+\mathbf1_{i\sim j})
 \le 2+4\sum_i p_i^2 .
$$
For each witness $y_j$ the squared ideal residual is at most $4\delta^2$ since the error changes its norm by at most $\delta$. Thus $\langle y_j,L_x y_j\rangle\ge1-4\delta^2$. The six diagonal entries alone in this witness frame yield
$$
 6(1-4\delta^2)^2\le \operatorname{Tr}L_x^2.
$$
This proves $\max_i p_i\ge\sum_i p_i^2\ge1-12\delta^2$.

The classification is intrinsic. With best phase each selected vector is within $b=\sqrt{24}\,\delta$ of its nearest site. Absolute inner products of two selected vectors differ from the corresponding absolute site inner products by at most $2b<1/2$. Group by absolute inner product exceeding $1/2$. There are exactly $N$ groups, one per site, with no accumulation of errors as $N$ grows.

Choose any unit representative from each group. For two distinct groups with representatives $x,z$, use the **unnormalized** wedge $w=x\wedge z$. Compare $\langle w,H w\rangle$ with $1/2$. In fact for the corresponding phased site wedge $w_0$ we have $\|w-w_0\|\le2b$, $\|w\|\le1$. Therefore
$$
 |\langle w,H w\rangle-\langle w_0,Pw_0\rangle|
 \le\delta+4b.
$$
For the full advertised tolerance use the projection property to improve this last bound. For a nonedge $\langle w,Pw\rangle\le4b^2$. For an edge $\|(I-P)w\|^2\le4b^2$ and $\|w\|^2=1-|\langle x,z\rangle|^2\ge1-4b^2$. The total error is at most $\delta+8b^2<1/2$ in either case. The threshold thus recovers every bond, and degree six identifies dimension three within the equal-period nearest-neighbor promise.

One can select representatives by asking simultaneously for $N$ witnesses of the ray test with pairwise absolute inner products at most $1/2$. This is real semialgebraic feasibility for algebraic input data. Existence follows from the true sites. The construction gives no polynomial runtime guarantee.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with the Python 3 standard library. See the [program](check.py), [actual output](check_output.txt) and [redacted research summary](log.md). The check covers specified steps only.
