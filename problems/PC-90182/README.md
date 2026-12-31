# A one-hole connectivity and Laplacian-minor criterion for the assignment-tree clock

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90182](https://openrsi.foundation/openrsi-physics/commons/p/PC-090182/). Related threads include [#1945](https://github.com/OpenRSI-Foundation/physics-commons/issues/1945) · [#3663](https://github.com/OpenRSI-Foundation/physics-commons/issues/3663) · [#13298](https://github.com/OpenRSI-Foundation/physics-commons/issues/13298).

**Claim.** An equivalent form of the full timed conjecture uses probabilities that two terminals are connected after independently deleting tree edges, with or without one random circular hole. The criterion below requires no moments of discrete branch length and no multipoint branch statistics. The normalization must be common to all pairs. I do not prove the limiting inequality on the assignment networks.

The inputs are the network representation in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1945), the spatial convergence and array reduction in [the prior proof, Sections 1, 4–6, 10](https://github.com/hmyuuu/OP/blob/3e476a37c0404fee4615c364b3d91e87cddcf8be/problems/PC-090182-quadratic-assignment-ust-branches/proof.md), and the content facts in [Yue Ma, Section 1](https://github.com/yuema137/physics-commons-tasks/blob/e8c2b601feedec52dccb05342259592188d1efe4/results/pc-090182-one-branch-clock/proof.txt). Ma's test uses a logarithmic average of a quadratic energy on pairs of edge midpoints of one branch. The following uses the total duration with **one** location probe, converting the test to connected-component probabilities. The proof goes through identification of all duration arrays, without estimating the local density of any proposed discrete clock.

## 1. Tests

For one fixed pair of distinct interior marks write $A$ for their limiting free UST arc, and $M$ for its $5/4$-dimensional Minkowski content in the convention
$$
 M=\lim_{r\downarrow0}r^{-3/4}|\{z:\operatorname{dist}(z,A)<r\}|.
$$
Area is planar area. Write $b>0$ for the common constant such that the limiting grid duration is $M/b$ in the question. Use the lattice theorem [Benoist, Dumaz and Werner, Appendix A, Proposition 14](https://arxiv.org/pdf/1503.08093v4#page=26), with the content convention as in Ma. The tests do not need the numerical value of $b$.

Choose a candidate $c>0$ in content units, so $a=c/b$ would be the required clock. For $j=2,3,\ldots$ sample a radius $R$ uniformly in $[1-1/j,1-1/(2j)]$ independently. The following quantities refer to this pair and this $j$, averaging the network, its weighted tree, the radius, and any auxiliary randomness. On coincident terminal representatives set the connectivity contributions to zero. This event has probability tending to zero by positive separation and the nearest-site rule.

* For $t\ge0$, retain tree edges independently with probabilities $\exp(-tc n^{-5/8})$ for segments inside the disk of radius $R$ about zero, and zero otherwise. Write $C_n(t)$ for the probability the terminals remain connected.
* For $0<r<1$, take $Z$ uniform in the disk of radius two, independently. Use the same probabilities but set them to zero also for every segment meeting the open disk $B(Z,r)$. Write $H_n(r)$ for this connectivity probability at $t=1$.

Set $\chi_j(A)=P_R(A\subset B(0,R))$ and define
$$
 B_j=E[\chi_j(A)(1-e^{-M})],\quad
 S_n(r)=C_n(0)-C_n(1)+C'_n(1)+4\pi r^{-3/4}(C_n(1)-H_n(r)).
$$
Then the conjecture holds **if and only if** there is a common $c>0$ such that for every pair and $j$,
$$
 \liminf_{r\downarrow0}\limsup_{n\to\infty}S_n(r)\ \le\ B_j. \tag{1}
$$
The reverse inequality always holds. The outer benchmark is a bounded observable of the unclocked limit. Equivalently it is obtained from the known grid clock in content units. Only one $j$ at a time occurs, removing any need for a boundary moment estimate.

## 2. A finite expression with no path enumeration

Given the sites and normalized heights, the graph $G$ in [Section 1 of the prior proof](https://github.com/hmyuuu/OP/blob/3e476a37c0404fee4615c364b3d91e87cddcf8be/problems/PC-090182-quadratic-assignment-ust-branches/proof.md) has edge conductances $g_e$ equal to dual lengths divided by primal lengths. Conditional on this graph the unthinned tree has weight proportional to the product of its edge conductances. This is the representation of the assignment model in the question, see also [Caracciolo, Sicuro and Sportiello](https://arxiv.org/abs/2608.22308). Write $\tau$ for the weighted spanning-tree sum, computed by any Laplacian cofactor, with value one for a single vertex.

For arbitrary retention probabilities $p_e$ and distinct terminals $u,v$, conditional also on the chosen masking disks, the connection probability is
$$
 \frac1{\tau(G,g)}
 \sum_{S\supseteq\{u,v\}}
 \tau(G[S],gp)\,
 \tau(G/S,\tilde g^{\,S}),\qquad
 \tilde g_e^{\,S}=
 \begin{cases}
 g_e(1-p_e)& e\text{ crosses the cut of }S,\\
 g_e& e\text{ lies outside }S .
 \end{cases} \tag{2}
$$
Retain parallel edges in the contraction and discard loops. Indeed take $S$ to be exactly the surviving component of $u$. Its induced original tree must be a spanning tree on $S$, all of whose edges survive. The original edges elsewhere form a tree after contraction. Each edge leaving $S$ must fail and every edge outside is unrestricted. Conversely those conditions suffice. This proves (2) including masks with probabilities zero or one. The derivative in (1) can be taken termwise in these finite polynomials. At fixed $n$ the underlying tree has $n$ edges so differentiation under the other averages near $t=1$ is justified by boundedness. The sum may be exponential in size.

## 3. Limit of the one-hole term

Let $A_n$ be the unthinned embedded branch and $X_n=c n^{-5/8}$ times its edge count. Let $Y_r(F)=r^{-3/4}|\{z:\operatorname{dist}(z,F)<r\}|$ for compact nonempty $F$ in the closed unit disk. Connectivity means survival of all edges on the unique branch. The radius-two disk contains its entire $r$-tube. Consequently up to the omission of coincident representatives
$$
 S_n(r)=E\left[\chi_j(A_n)
 \left(1-(1+X_n)e^{-X_n}+e^{-X_n} Y_r(A_n)\right)\right]. \tag{3}
$$
For fixed $r$ this is bounded and continuous in the Hausdorff trace and the duration in $[0,\infty]$ with $x e^{-x}=0$ at infinity. Indeed the positive distance level $r$ has zero area because the distance function has gradient of norm one almost everywhere off the compact set and a Lipschitz function has zero gradient almost everywhere on a fixed level set. Thus Hausdorff convergence gives tube area convergence by squeezing. The randomized radius makes $\chi_j$ continuous as well.

For clarity the content input needed is
$$
 E[\chi_j(A)|Y_r(A)-M|]\longrightarrow0. \tag{4}
$$
Here are details of localization. On this compact containment the free law has bounded change of measure from a wired construction on a larger interior disk by Sections 4–6 of the prior proof. The branch comprises parts of at most two wired radial paths. On compact interior sets their normalized tube areas have bounded second moments, uniformly for small $r$. Indeed the two-point disk-hitting estimate of [Mackey and Zhan, Theorem 1](https://arxiv.org/abs/1710.04261), in its compact interior form used by Ma, bounds the simultaneous hit probability after division by $r^{3/2}$ by a constant times
$$
 \min(1,|x-z|)^{-3/4}
 \min(1,|y-z|,|y-x|)^{-3/4}
$$
for radial target $z$. For overlapping test disks or a disk near the target one may instead use a single-hit estimate or one, giving this same upper bound up to constants by ordering the near-target disk first. The bound is integrable by integrating in $y$ first. For the single-hit bound near an exceptional point use $C\min(1,(r/|x-z|)^{3/4})$ on the compact set. The argument only needs the individual radial marginals. Squaring the sum bounds the contribution from their union.

The subarc content formula on compact pieces away from endpoints and joints is the one used in Ma's Section 1, based on [Lawler and Rezaei](https://arxiv.org/abs/1211.4146) and local transfer. One can exhaust the pieces to obtain (4). In detail, small neighborhoods of any finitely many random exceptional points have negligible tube mass in mean as their radii shrink. On the compact set the expected product of the normalized tube measures of a radial path gives vanishing mass to $|x-y|\le 2\delta$ uniformly in $r$, by the integrable bound just given. This bounds the expected **square** of the largest mass of any radius-$\delta$ ball. Thus discarded pieces inside such balls do not contribute, even with random centers. Use a slightly larger compact set for the tube and let $r<\delta$. For separated retained subarcs tube volumes add eventually, and the uniform second moments give convergence in mean there. Exhaust and use nonatomicity of the limiting content at the finitely many exceptional points, with integrability from Fatou. This proves (4).

## 4. Saturation and quantitative mismatch

Pass along any subsequence to a further joint limit $(A,X)$ of $(A_n,X_n)$, using spatial convergence and the compactified duration space. The spatial marginal is the prescribed one. By (3) and then (4), taking $n$ to infinity first along this subsequence and next $r$ to zero gives
$$
 B_j+E[\chi_j(A)\,e^{-M}\{1-(1+X-M)e^{-(X-M)}\}]. \tag{5}
$$
The expression in braces is nonnegative, zero only at $X=M$, and equals one at infinity. The difference from $B_j$ in (5) is at most the left side of (1) minus $B_j$, denoted by $\Delta_j$. Indeed each fixed-$r$ limsup dominates every cluster law's score. In particular
$$
 E[\chi_j(A)\mathbf1_{\{M\le K,\ |X-M|\ge\delta\}}]
 \le \frac{e^K\Delta_j}{1-(1+\delta)e^{-\delta}},\qquad K,\delta>0,
$$
since the expression in braces is minimized on this complement at $X-M=\delta$. This rules out microscopic time inflation as well as escaping durations if (1) holds. Let $j$ increase through the integers and use boundary avoidance to obtain $X=M$ almost surely in every cluster law.

Adjoin the finitely many branches and durations in any fixed marked list. Every pair's limiting duration in content units is now a measurable function of its own trace. Joint spatial convergence from issue 3663 therefore gives convergence of the duration array in grid units after division by $b$. Section 10 there gives full timed convergence in the metric of the question. Conversely if timing holds, (3) converges for each fixed $r$ to its value with $X=M$ and (4) then gives equality in (1).

This uses the prior spatial theorem and its duration-array reduction as mathematical inputs. It remains to estimate the thinning probabilities in (2) to the precision required by (1).

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
