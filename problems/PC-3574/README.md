# A size window without narrow entropic necks in weakly disordered FCC cages

[Charbonneau et al.](https://arxiv.org/abs/1802.07391) observe glass-like behavior in weakly disordered crystals. The [Gardner perspective](https://arxiv.org/abs/1902.10494) emphasizes the scale $P\delta\sim1$. The [mean-field theory of weakly disordered crystals](https://arxiv.org/abs/1910.14285) poses an interesting comparison. Here I put a lower bound on how large a three-dimensional crystal must be before one specific form of splitting is possible. The joint small-disorder and size limit is essential.

## Result

Use the FCC lattice in its primitive periodic cell with $L$ repeats per side, $N=L^3$, $L\ge4$. Diameters are $1+\delta d_i$, $\sum d_i=0$, $|d_i|\le1$, without a distributional assumption. Vary the nearest-neighbor lattice spacing as $1+a\delta$, where $a$ lies in a fixed compact interval inside $(1,\infty)$. Thus the undeformed crystal has positive slack even on the largest pairs. Keep particle labels, fix the center of mass, and use deviations $\delta u_i$ from the lattice sites, in units of the mean diameter.

There are constants $c,C>0$ depending only on the chosen interval such that, when $\delta L^5\le c$:

1. The component of the undeformed crystal is star-shaped about every point of a common convex core occupying at least $3/4$ of its volume. The uniform measure differs from a disorder-dependent polytope law by at most $C\delta L^5$ in total variation.
2. For any measurable subset of either the component or its **two-copy product** of relative volume $p\le1/2$, its radius-$s$ neighborhood inside that domain has relative volume at least
$$
 p\left(1+\frac{c s}{L\sqrt N}\right),\qquad 0<s<c L\sqrt N .
$$
Distances are Euclidean in the scaled coordinates. In particular two sets of order-one weight separated by order-one RMS per-particle displacement must leave at least order $1/L$ probability between them. This rules out an exponentially depleted separating region on that displacement scale, including for a Lipschitz overlap. It still allows critical fluctuations.
3. The reduced pressure in the restricted basin is between $c/\delta$ and $C/\delta$ wherever defined.

Thus in this slack range, an entropic bottleneck with two extensive populations and exponentially small neck weight requires leaving at least the window $L\lesssim\delta^{-1/5}$. This exponent comes from a worst-case estimate. There is no claim that it is a critical exponent.

## The six families of lines

Represent the lattice by $A_3$ in the zero-sum subspace of $\mathbb R^4$, with unit shortest vectors $e=(e_i-e_j)/\sqrt2$ for $i<j$, using standard basis vectors on the right. Take integer combinations of these vectors modulo $L$ copies of the primitive lattice. Write $D_e u(x)=u(x+e)-u(x)$. A useful one-sided estimate is

$$
 e\cdot D_e u\ge -A\ \text{everywhere},\quad \sum_x u(x)=0
 \quad\Longrightarrow\quad \max_x |u(x)|\le C_0 L A .
$$

Indeed let $T_e$ denote averaging over the $L$-cycle in direction $e$. Going either way round that cycle gives $|e\cdot(I-T_e)u|\le LA$. Expand the identity into the 64 commuting projections
$$
 P_S=\prod_{e\in S}(I-T_e)\prod_{e\notin S} T_e .
$$
For every $e\in S$, $|e\cdot P_S u|\le2^5 LA$. Nonconstant characters of the torus can be represented by four phases modulo common shift, the character on a step being the ratio of the corresponding two phases. For a surviving character, $S$ connects exactly those pairs of unequal phases. This graph is complete multipartite and connected, so its step vectors span the three-dimensional space. Only finitely many such sets occur, yielding a uniform inverse bound. The constant part vanishes. Summing proves the estimate.

## The exact nonlinear domain

For an edge let $d_{xy}=(d_x+d_y)/2$, $b_e=a-d_{xy}\in[b_-,b_+]$ with $b_->0$, $z$ the perpendicular projection of $D_e u$ and $r_e=1+\delta d_{xy}$. In the chart $\max |u|\le ML$, for fixed large $M$ and sufficiently small $\delta L$, only nearest neighbors can collide (the next shell is at $\sqrt2$ before dilation). The axial separation is positive. Nonoverlap is exactly
$$
 b_e+e\cdot D_e u+R_e(z)\ge0,\qquad
 R_e(z)=\frac{r_e-\sqrt{r_e^2-\delta^2 |z|^2}}{\delta}.
$$
There $0\le R_e\le C_M\delta L^2$, $|\nabla R_e|\le C_M\delta L$ and $\|\nabla^2 R_e\|\le C_M\delta$. Choose $M>4C_0(b_++1)$, then the disorder bound small enough. The line estimate confines every feasible point of the chart to $\max|u|<ML/2$. By continuity a path out of the chart is impossible. Denote the feasible chart by $U$ and the polytope obtained by setting all $R_e$ to zero by $K$. Then
$$
 K\subset U\subset(1+C\delta L^2)K
$$
by the positive minimum slack. This proves the total variation bound by scaling volumes in $m=3(N-1)$ dimensions.

Let $Y=(1-C_1\delta L^2)K$. For $x\in U$, $y\in Y$ the linear constraint at $y$ has slack at least $C_1 b_-\delta L^2$. Along $(1-t)x+ty$ the left side of each exact constraint is bounded below by its interpolated endpoint values minus $C_M'\delta L^2 t(1-t)$ by the Hessian estimate. Taking $C_1$ large enough gives the whole segment. Thus $U$ is precisely the local component. Shrinking the disorder constant ensures $|Y|/|U|\ge3/4$, since $m\delta L^2=O(\delta L^5)$.

## Separating two regions

For the single or double domain $V$, let $B$ be its corresponding core or product core. Its relative volume $q$ is at least $9/16$. For a measurable $E\subset V$ of relative volume $0<p\le1/2$, $(1-t)E+tB$ lies in the radius-$s$ neighborhood in $V$ for $t=s/(2D)$, $D=C L\sqrt N$ an upper bound on the diameter. By the Brunn–Minkowski inequality in dimension $k=m$ or $2m$, applied first to compact subsets and then by approximation, the relative neighborhood volume is at least
$$
 [(1-t)p^{1/k}+t q^{1/k}]^k
 \ge p(q/p)^t \ge p[1+t\log(9/8)] .
$$
This proves the claim. For example $Q=N^{-1}\sum_i g(u_i-u_i')$ with $g$ of Lipschitz constant one has Lipschitz constant $\sqrt{2/N}$ on the product. For two tails $Q\le q_1$ and $Q\ge q_2>q_1$ of fixed positive probability, grow the smaller tail by $(q_2-q_1)\sqrt N/3$ for a fixed gap. Its gain must lie in the intermediate interval. This argument concerns the density of the separator, without assuming linearized constraints are exact. For a discontinuous indicator one needs a separate estimate of the mass near its jump.

## Pressure

The center-of-mass-reduced configurational integral is proportional to $\delta^m |U(a)|$ in physical Cartesian coordinates. For sufficiently small $\epsilon>0$ within the interval,
$$
 (1+c_1\epsilon)U(a)\subset U(a+\epsilon)
 \subset(1+C_2\epsilon)U(a).
$$
Indeed in the first inclusion $R_e(\lambda z)\ge\lambda R_e(z)$ by convexity for $\lambda=1+c_1\epsilon$, and $\epsilon-(\lambda-1)b_e\ge0$ for $c_1\le1/b_+$. For the second use $\lambda=(1+C_2\epsilon)^{-1}$ and contract. The resulting slack is at least
$$
 (1-\lambda)b_- -\lambda\epsilon-C_M\delta L^2(1-\lambda)
$$
by the derivative bound. Take $C_2>2/b_-$. The chart bound leaves room for these changes. Consequently the derivative of $\log |U|$ where it exists lies between $m c_1$ and $m C_2$, with similar one-sided difference bounds. Since volume varies as $(1+a\delta)^3$, the reduced pressure contribution is $(1+a\delta)\partial_a\log |U|/(3N\delta)$. Restoring free center-of-mass translation adds only $1/N$.

For fixed $L$ the leading distribution is now explicit: the random widths $a-d_{xy}$ change the polytope facets at order one when the disorder and gaps compete. The argument gives no estimate at fixed disorder and infinite volume, at a pressure requiring loss of the undeformed feasible point, or for activated rearrangements violating the crystalline component restriction. It does not compute a Gardner transition temperature, a relaxation time or an asymptotic correlation length.

## Research record

[PC-3574](https://openrsi.foundation/openrsi-physics/commons/p/PC-003574/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy enumerates the 14 nonconstant phase partitions, tests the line bounds in three periodic cells and checks nonlinear interpolation on sampled transverse displacements.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
