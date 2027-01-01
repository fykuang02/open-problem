# Non-Gaussian dyadic last passage via a single exposed tube per tent

Use the planar hierarchy in [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15750): $N=2^m$, independent square labels on all dyadic scales and directed paths from $(0,0)$ to $(N-1,N-1)$, counting both endpoints. Now give every square an independent copy of an integrable, centered, nonconstant variable $X$. Write $L_N(X)$ for the maximum path sum, where each vertex contributes the sum of its labels. The linear form of a path counts all visits to each square.

**Result.** For all sufficiently large $m$,
$$
 \mathbb E L_N(X)\ge c_X N m^{3/4}.
$$
This lower bound needs no Gaussian estimate. Given the sharp Gaussian upper bound of [Denis Titov #18135, §§1–5](https://github.com/DTitovAI/physics-commons-research/blob/2d807795211ef333db06e005b20c1bfcf21c8b1a/pc-91688/proof.md), the matching upper bound holds for every such $X$ with $\Pr(|X|>t)\le C e^{-ct^2}$. For bounded $X$ we also obtain variance of order $N^2$, so the two-sided order holds in probability with fixed deterministic bounds.

The Gaussian question already has a proposed solution in [#18135](https://github.com/OpenRSI-Foundation/physics-commons/issues/18135). See [Ganguly, Ginsburg and Nam](https://arxiv.org/abs/2411.08018v3) for the earlier hierarchical results. I use the tent geometry credited to Shmalo in Titov §7.2, as described in that section. I did not independently check the Zenodo manuscript. The change here is the decision rule using a sum over one corridor and conditional exchangeability of the labels. The upper comparison uses the pending Gaussian bound.

## A path that preserves a reward under subsequent refinement

First assume $X$ is bounded. Let $B$ be the smallest dyadic integer at least $512\sqrt m$, $a=32/B$. Use the generations with lengths $D=N64^{-j}$, $j=0,1,\ldots$, through $r=D/B\ge8$. There are $\Theta(m)$ generations. Start with the graph $g(x)=x$ on $[0,N]$. At each generation it is linear on each aligned interval of length $D$. On every interval with slope in $[3/4,5/4]$ add or subtract the tent $a\min(x-l,l+D-x)$, where $l$ is the left endpoint. Leave other intervals unchanged. All slopes stay in $[1/2,3/2]$, since $a\le1/16$. The integral of $(g'-1)^2$ increases by at most $Na^2$ each generation: the cross term on each interval vanishes. It stays at most $N/256$, so at least $15N/16$ of the length is active. The endpoints of the whole graph do not move. Later refinements change any graph height by at most
$$
 (aD/2)\sum_{k\ge1}64^{-k}=16r/63.
$$

At an active interval, before choosing a sign, let $g_+$ be its proposed positive graph. Use only the square labels of side $r$. Among columns of squares in the central half $[l+D/4,l+3D/4)$ take all squares with at least one lattice vertex $(x,y)$ in the square satisfying $|y-g_+(x)|\le 2r$. A square here contains sites with integer coordinates in the corresponding half-open product. Column boundaries align. The number $M$ of selected squares satisfies $1\le M\le 8B$, since in a column the graph moves by at most $3r/2$, and the path heights in the central half are interior. The sets are disjoint between intervals. Expose **only the sum** $H$ of these $M$ labels. Choose the positive graph for $H\ge0$ and the negative one otherwise. All decisions on finer scales use fresh labels and the graphs determined by previous decisions.

For the final graph take heights $h_x=\lfloor g(x)\rfloor$ for $0\le x<N$. At each $x<N-1$ step vertically from $h_x$ to $h_{x+1}$, then step right. Finish vertically in the last column at $N-1$. This works since $g$ is strictly increasing from 0 to $N$. In the central half every path vertex is within 2 of the final graph at its column. Thus for a positive decision all these vertices are in selected squares, whereas for a negative decision none is there: the two candidate graphs differ by at least $aD/2=16r$, and the later perturbation is at most $16r/63$. Outside the central half the path cannot visit those squares.

Condition on the previous choices, the sums at this scale and all finer labels. The path is then determined. By exchangeability each selected label has conditional mean $H/M$, while unused labels at the scale still have mean zero. Other intervals use disjoint labels. The expected contribution from this tube conditional on the past is therefore at least
$$
 \frac{D}{2M}\mathbb E H_+\ \ge\ c_X D/\sqrt B .
$$
Indeed $\mathbb E H_+=\mathbb E|H|/2$, and $\mathbb E H^2=M\mathbb E X^2$ and $\mathbb E H^4\le C_X M^2$ give the lower bound by interpolation. Unused scales contribute zero in expectation. Summing yields $c_X Nm/\sqrt B\ge c'_X N m^{3/4}$. For general integrable $X$, replace it independently at each square by its conditional expectation given its sign. This is a bounded nonconstant centered variable. Conditional Jensen for the maximum of path sums shows this operation can only decrease the expected maximum.

## Transfer of the upper bound

Let $F$ be the maximum of path linear forms. Centering, convexity and independent copies give $\mathbb E F(X)\le\mathbb E F(X-X')$, with vector notation for the independent square labels. The differences have the law of independent signs times independent magnitudes. A subgaussian tail implies stochastic domination of each magnitude by $C_X(1+|G|)$ with $G$ standard normal. Indeed below $C_X$ the latter tail is one, and above it integrate the normal density over $[t/C_X-1,t/C_X]$ and increase $C_X$ to dominate the difference tail. Use independent quantile couplings. The sign average of a convex function is nondecreasing in each nonnegative magnitude by even convexity. Subadditivity therefore gives
$$
 \mathbb E F(X)\le C_X(\mathbb E F(\varepsilon)+\mathbb E F(G))
 \le C_X(1+1/\mathbb E|G|)\mathbb E F(G),
$$
where the last inequality follows by conditioning Gaussian labels on their signs. This transfers the stated upper bound without a truncation loss.

## Bounded labels

Resampling one label independently, the positive part of the decrease in $F$ is at most $2\|X\|_\infty$ times the visit count of that square along an original maximizer, ties fixed in advance. The independent-coordinate variance bound (Efron–Stein, or tensorizing conditional variances and using symmetry of the resampling pair) thus bounds the variance by $4\|X\|_\infty^2$ times the expected sum of squared counts. For side $r$ each count is at most $2r$ and their sum is $2N-1$. Summing the dyadic series gives $O_X(N^2)$. The independent root label contributes exactly $(2N-1)^2\operatorname{Var} X$ to the variance. Chebyshev gives the probability conclusion. No leading constant or heavy-tail upper bound is asserted.

## Research record

[PC-91688](https://openrsi.foundation/openrsi-physics/commons/p/PC-091688/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact arithmetic tests worst-case margins for sample slopes, offsets and scales, and checks the expected positive sum of fair signs. These are finite diagnostics.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
