# A moving transverse origin

We use the notation and estimates of [the one-period argument](README.md), including (2) and the [finite contact lemma](contacts.md). The stationary formulation is inspired by Appendix B of [Ma](https://doi.org/10.5281/zenodo.25677718). Here there is only **one** parameter of stationarity. Its random displacement is *tangential*, within the plane of a localized interface.

## 1. Statement

Write $\xi$ for a possibly random Gibbs state. A uniform vertical bound means that for some signs $s_k$ and deterministic nonnegative sequence $a\in\ell^1(\mathbb Z)$,
$$
 m-s_k\xi(\sigma_{iu+jv+kw})\le a_k
 \quad\text{for all }i,j,k,\quad\text{almost surely}.             \tag{8}
$$
The parameter space consists of pairs $(\xi,y)$ with $y:\mathbb Z\to\mathbb Z$, $y(0)=0$. Give it a probability law invariant under
$$
 (\xi,y)\longmapsto
 \left(\theta_{u+y(1)v}\xi,\ i\mapsto y(i+1)-y(1)\right).           \tag{9}
$$
No independence of the path and the state is assumed.

**Theorem.** Assume (8), (9), and $E|y(1)|<\infty$. Then for almost every pair, almost every pure component of $\xi$ is invariant under every translation in $T$. In particular $\xi$ itself has both periods.

**Consequence for deterministic paths.** Let $\xi$ be any Gibbs state satisfying (8), with no assumed period. For a fixed cylinder function $f$, fixed $g\in T$ and fixed finite $C$, uniformly over integer paths $y_0,\ldots,y_{N-1}$ with $\sum_{i=0}^{N-2}|y_{i+1}-y_i|\le CN$,
$$
 \frac1N\sum_{i=0}^{N-1}
 \left|(\theta_{iu+y_i v}\xi)(f)-(\theta_{iu+y_i v+g}\xi)(f)\right|
 \ \longrightarrow\ 0 .                                         \tag{10}
$$
The convergence is uniform also over the starting location in the plane and all such laws with the same $a,s_k$. Hence even a wandering graph of uniformly bounded *average* variation cannot carry a positive density of fixed tangential discrepancies. This does not imply pointwise invariance of every deterministic state.

To deduce (10), extend each finite path by constants at the ends. Take the empirical law of the state viewed from the successive sites and the correspondingly recentered doubly infinite path. The state space subject to (8) is compact. Each fixed increment coordinate of the paths has empirical first absolute moment at most $C$. Markov's inequality and a summable allocation of error over countably many coordinates imply tightness in the product topology. Any limit is invariant by the telescoping endpoint bound for (9), which is continuous. The first absolute moment of the increment stays finite by truncation. Apply the theorem to the bounded continuous discrepancy at the origin. This contradicts any failure of uniform convergence.

## 2. A joint limit seen from a side

For offsets $j=1,\dots,M$ take the average of the laws of $(\theta_{jv}\xi,y)$. Take a weak subsequential limit $P^+$. It has the same path marginal and is invariant both under (9) and under translating the state alone by $v$. The maps commute and are continuous. The state marginal is also invariant under $u$. Indeed condition on $y(1)=b$, use invariance under $bv$ on each such event to remove $b$ in (9), and sum. All state marginals continue to satisfy (8). Consequently the barycentre $\lambda^+$ has the two-period properties of §2 of the main note, including (3). Use negative offsets on the left and the same subsequence, passing to a further subsequence if necessary.

Here and below, if the path is fixed the roots of our columns are $(i,y(i))$. Independently of the environment, choose right and left widths $M^+,M^-$ uniformly from $1,\dots,M$. One may instead use $\lfloor\sqrt M\rfloor,\ldots,M$, which changes the preceding averages by $o(1)$. We do so to guarantee exhaustion. Use the same two independent uniforms in $(0,1)$ for all choices of $M$ via inverse distribution functions, so the full initial label law can be held fixed.

Sample a pure label $\rho$ from the decomposition of $\xi$ and an initial sample from $\rho$. Fix $g=u$ or $v$. Define the infinite region
$$
 S=\{(i,j,k):y(i)-M^-\le j\le y(i)+M^+\}.
$$
Enlarge by a fixed graph distance $D_0$ greater than $3+|g|_1$. About each site of the enlargement take a graph ball of radius $4r+\lfloor |k|/(4J)\rfloor$ and let $O$ be their union. Resample $X,B$ independently conditional on the label and on the common initial spins off $O$. Put $Y=\theta_g B$. The conditional single marginals given the environment, widths and pure label are $\rho,\theta_g\rho$. The pair has product specification on $O\cap(O-g)$ given this information. The use of balls ensures a buffer of order $r+|k|$ even near jumps of $y$.

Look from the right wall at $i=0$, in other words translate by $M^+v$. At a fixed $r$ take a limit as $M\to\infty$ along the chosen subsequence, retaining $y$ in the joint law. The marginals of $X,B$ are $\lambda^+$. In these coordinates the samples agree outside the union of the same balls based on the right half-constraint $j\le y(i)$, enlarged by $D_0$. For a given path this assertion only uses equality at sites outside that union.

The slope in the choice of radii is important. It guarantees that a site at height $k'$ can be covered only from heights $|k|\le C_J(1+r+|k'|)$. Then only finitely many nearby path coordinates can affect membership, so equality outside the union passes to weak limits. The buffers still grow linearly with $r+|k|$. In the estimates below take $r$ larger than all fixed geometric constants.

For almost every path, the ergodic theorem on increments gives $|y(i)|\le C_y(1+|i|)$ with a finite random constant, in both directions. For every fixed finite support $F$, there is an integer $b>0$ such that $F+t(u+bv)$ is entirely in the agreement region for all sufficiently large positive $t$. Indeed its heights are fixed, the relevant paths are at bounded distance in $i$ from $t$, and the needed buffer width is bounded at these heights. The two samples therefore give identical limiting spatial averages along this direction. For the marginal $\lambda^+$ the ergodic theorem applies simultaneously to every integer $b>0$ and a countable determining family of functions. Each expectation read this way is the expectation in the pure component, by full tangential invariance and mixing of that component. Thus even with the choice depending on the path, the labels agree. On the left use $u-bv$.

Now send $r$ to infinity. The common-label relation passes to the limit by the fixed-marginal approximation of §4 of the main note. The pair has the full product specification in the limit since the recentered buffer contains every fixed neighbourhood eventually. Conditioning on the label and using purity as there gives a mixture of independent identical pure pairs for $X,Y$. By (3) the probability of an arm of length tending to infinity from any fixed offset from the wall goes to zero in this order of limits, averaged over all parameters. This holds on either side. No assertion is made that a particular quenched wall law is pure.

## 3. Entropy per unit length

For each realization take
$$
 \Lambda_N=S\cap\{|i|\le N,\ |k|\le H\}.
$$
Construct $\Delta_N$ from its one-step enlargement as in the main proof with $L_k=\lfloor(r+|k|)/(4J+4)\rfloor$. The region lies inside $O\cap(O-g)$ by the buffer choice. Apply (C1) **conditional on the environment and widths**, leaving the pure labels averaged. This is allowed by the product specification. Use the sign $s_k$ for (2) and bound every arm probability at level $k$ by
$$
 b_k=\min(1,a_k+C e^{-c(1+|k|)}),
$$
after adjusting constants. This is valid conditionally on the environment and widths. The sequence is summable and independent of all lengths. At any fixed offset from either recentered wall and at fixed height, its averaged probability tends to zero as in §2.

Here are explicit controls of the boundary sites. An edge changes each coordinate by at most $J$. In a column of index $i$ put
$$
 B_i=2J+2+\max_{|t|\le J}|y(i+t)-y(i)|.
$$
The $B_i$ have the same distribution and finite mean. Crossing endpoints away from the end strips $||i|-N|\le J$ and the top and bottom strips $||k|-H|\le J$ must lie within $B_i$ columns of one of the two walls at index $i$. For a crossing with one of those protected coordinates, its $j$ coordinate lies in the original interval extended by $B_i$ on each side. Hence the two end strips cost $O_{M,H}(1)$ in expectation before division by length. The expected top and bottom cost per unit length is bounded by
$$
 C(M+E B_0)\sum_{||k|-H|\le J+1} b_k .
$$
For the lateral strips use invariance under (9) to count each column at $i=0$. The resampling construction, including the law of the pure label, commutes with the corresponding recentering. On $B_0>L$ the expected cost per unit length is bounded by $C E[B_0 1_{B_0>L}]\sum_k b_k$. This tends to zero uniformly. On $B_0\le L$ the sum over large heights is small at fixed $L$ by summability. At the remaining finitely many offsets and heights use the averaged vanishing from §2. In particular the lateral cost per unit length vanishes by taking $r$ large and $M$ sufficiently large on the selected subsequence.

For the lower bound, keep one fixed physical edge in coordinates relative to the root at $i=0$. In the limit $N\to\infty$ its contact probability, conditional on the environment and widths, is defined by the same decreasing-mark rule as in §5 of the main proof. At the other roots use its translate by $iu+y(i)v$. For a root whose edge is inside $\Lambda_N$, the finite probability dominates this limiting probability. Distinct translates are distinct edges. For roots farther from the two ends than $J$ plus the largest absolute $i$ coordinate of the fixed edge, the expected squared limiting probabilities times the indicator of inclusion in the infinite tube are equal by stationarity. An edge at the origin may have its other endpoint outside the tube owing to a jump of $y$. At any fixed edge the probability of exclusion goes to zero as the minimum width and $H$ go to infinity, since only finitely many path coordinates are involved.

Divide by $2N+1$ and pass first to the long-direction limit as in (5). The bounds just proved allow us to take $r$ large, then $M$ sufficiently large, then $H$ large depending on $M$. Jensen and the exclusion estimate give vanishing averaged limiting contact probabilities at every fixed edge. Choose finite $N$ last by bounded convergence. The marking regions contain every fixed box eventually in probability. For the order lemma one may discard environments where its fixed testing cube and an extra layer are missing, since this probability tends to zero. All conditional marginals given the labels remain unchanged. Thus $\rho$ is almost surely comparable to both $\theta_u\rho$ and $\theta_v\rho$.

## 4. Eliminating an ordered displacement

Here it is useful to separate two facts about (8). The estimates on $\xi$ give expected deficits for a random pure component at each *fixed* point. They do not by themselves supply a uniform bound on that component over all points. We use the two orders instead.

For almost every $\rho$ the profile of the one-spin means is monotone in both $i$ and $j$ separately, with each direction chosen by the component. At level $k$ its supremum and infimum are attained as limits along two of the four diagonal rays $(\pm t,\pm t,k)$, by coordinatewise monotonicity. At every deterministic point its expected deficit from $s_km$ is at most $a_k$. The supremum deficit is bounded by the liminf of the sum of deficits over those four rays at distance parameter $t$. Fatou bounds its expectation by $4a_k$. The two other rays need not have limits. The sum over $k$ of these suprema is finite almost surely.

To eliminate the displacement $v$, fix such a component. At any fixed $i$, the sum over $j,k$ of the absolute one-step differences in the $v$ direction is bounded by that finite sum of suprema, uniformly in $i$, by telescoping. Use (7) on $|i|\le N$, $|j|,|k|\le M$. The end strips have uniformly bounded cost. At fixed $N$ only finitely many $i$ occur, so take $M$ large enough that the other strips have cost at most one. As in the main proof finite relative entropy forces equality. Interchanging $i,j$ eliminates $u$. This proves the theorem.
