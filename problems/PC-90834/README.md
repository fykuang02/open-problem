# No order below the pure critical temperature with a positive density of reciprocal bonds

Partial result for [PC-90834](https://github.com/OpenRSI-Foundation/physics-commons/issues/6880). The directed bond probability is $p$. The remaining bonds have both couplings $+1$.

**Theorem.** There is $q_*>0$ in each row such that for $1-q_*<p\le 1$ and all temperatures in that row the quenched dynamics has almost surely a unique stationary distribution and forgets its initial configuration locally in total variation, uniformly over starts. Every law in the question has zero spatial magnetization almost surely.

| dimension | temperature |
|---|---|
| 2 | $T\ge 1000/513$ |
| 3 | $T\ge 67/20$ |

Thus in two dimensions the disordered region with **both bond types present** goes strictly below $2/\log(1+\sqrt2)$. For every fixed $b>0$, the annealed local forgetting error is $O_b((\log t)^{-b})$ and the annealed absolute quenched two-point function at distance $r$ is $O_b((\log r)^{-b})$ as the arguments grow. The same threshold $q_*$ works for every $b$. There is no estimate here that $q_*$ is numerically substantial.

[The simulations of Grodzinski, Jack and Loos](https://arxiv.org/abs/2606.21582) motivate the order question. [Bai, #7324](https://github.com/OpenRSI-Foundation/physics-commons/issues/7324), [fixed proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/279e3506795c179323d814e3435cab74a9913240/pc-90834/PROOF.md), obtains the table for $p=1$, and the two-dimensional mixed case near $p=1$ for $T\ge 2.95$. The proof below uses Bai's local quadratic estimates, including their computer-assisted part, and adapts Bai's bad-region argument. The new link is a coupling of whole time-slab **endpoints**. Pairwise semigroup estimates for one initial discrepancy suffice. We need neither a contracting graphical representation nor simultaneous coalescence from all starts. We give the extinction argument since the arrows now come from couplings of endpoint laws and may be highly dependent.

## 1. Damping for one discrepant input

Write $K_0$ for sites incident to reciprocal bonds. For any two initial states differing only at $x$, any $s>0$, and every fixed environment,
$$
 \|P_s(\sigma,\cdot)-P_s(\eta,\cdot)\|_{\rm TV}
 \le C\left(e^{-\gamma s}+e^{-c\,{\rm dist}_1(x,K_0)}\right). \tag{1}
$$
This is TV on the **entire output**. Constants are uniform over each row.

Here are details of the input from #7324. Use a finite box with frozen boundary, $a_y=e^{-2\varepsilon |y-x|_1}$, and $D_y$ the half spin difference. For $0\le f\le 1$ set
$$
 G(u)=P_{s-u}\sum_y a_y\psi_y (D_y P_u f)^2 .
$$
Use Bai's Lemmas 1.2–1.3, with the weights of the first row for $d=2$ and $\psi=1$ for $d=3$, and $(\varepsilon,\gamma)=(1/50,3/100),(1/100,1/100)$ respectively. Their edge calculation gives
$$
 G'(u)\le -2\gamma G(u)+C\sum_{y\in K_0} a_y .
$$
Indeed, on one-way edges the quadratic inequality is local, allowing every signed field from the other edges. Frozen boundary terms have at least the required damping. For reciprocal edges in dimension two this is the estimate of Theorem 1(c), since $|D_y P_u f|\le1/2$. In dimension three use the unoptimized edge expression of Lemma 1.2: flip rates and their differences are bounded, the weights on adjacent sites are comparable and first and mixed differences of a function in $[0,1]$ are bounded. Thus even after adding back the target damping each exceptional edge contributes at most $C(a_i+a_j)$. This also follows directly by expanding the commutator of one heat bath with the derivative at its neighbor. Non-neighbor terms have nonpositive sign. This use of the uniform bound on the evolved test function avoids any growth factor on the defect error.

Integrate, use $G(0)\le C$, $\inf\psi>0$ and sum the spatial tail. Taking square roots gives (1), first on finite boxes, then on cylinder events by the finite-time Poisson construction, then on all events by approximation for the sum of the two laws.

There is a second bound. Restricted to sites at sup distance at least $D\ge1$ from $x$, the TV distance is at most
$$
 (2de s/D)^D. \tag{2}
$$
A common-clock discrepancy there needs a chronologically ordered path of at least $D$ moves starting at $x$. Count its first $D$ steps and use $s^D/D!$ for each. We need (1) and (2) in the **same** coupling.

## 2. Constructing arrows

Two probability laws on spin fields admit a coupling maximal on every exterior $\{y:|y-x|_\infty\ge j\}$, including $j=0$. On finite boxes, match all common mass of identical strings, then all still-matchable mass on strings after dropping the center, then after dropping the next shell, and so on. Every matched pair at an earlier stage already agrees at the current stage. Thus the total matched at each stage equals the sum of minimum marginal masses for that projection. The infinite version follows by exhausting boxes and taking a weak limit of couplings extended by conditional sampling. For each finite subset of an exterior the disagreement probability is at most that exterior's full TV, and we may increase the subset. One may choose these couplings measurably: the finite matching algorithms with fixed tie order have Borel probabilities on cylinders (extend using ordinary conditioning on finite strings). Choose a cluster point by repeatedly selecting the first closed cell of a fixed finite refining cover containing infinitely many terms of the retained subsequence, with diameters tending to zero in the compact space of couplings. These tests are Borel.

Fix an integer slab length $L$ sufficiently large and a block side $M=1000L$. Couple two arbitrary inputs as follows.

* Enumerate lattice sites and replace the first input by the second one site at a time. Couple successive output laws at time $s=L-1$ by the preceding construction for a changed site, or identically otherwise. Glue the couplings in this order by conditional sampling. This uses ordinary disintegration on compact metrizable configuration spaces, also with the initial configurations as parameters (conditional probabilities can be obtained by limits on finite cylinder partitions).
* For any finite target, only finitely many successive outputs differ there almost surely, by (2) and summability. The local limit has the second output law by finite-time continuity in the initial configuration. Evolve all these outputs through one final time unit with fresh common clocks and marks. Local convergence still holds by the finite backward cones. The first and limiting configurations now couple the two time-$L$ transitions. Iterate with fresh randomness conditional on the past.

Use coarse blocks $B_v=Mv+[0,M)^d$. Mark $v$ black if a reciprocal bond touches its enlargement $Mv+[-M,2M)^d$, white otherwise. A block is active when the two states differ in it at a slab boundary. Draw an arrow from $u$ to $v$ on this slab if a replacement in $B_u$ changes the output on $B_v$ at the end of the slab. Every active target has an active predecessor. With $\delta=10^{-4}$, conditional on the full past including the environment, each arrow has probability at most
$$
 w_v(u-v)=
 \begin{cases}
 \delta & |u-v|_\infty\le1,\ v\text{ white},\\
 1 & |u-v|_\infty\le1,\ v\text{ black},\\
 e^{-(r-1)M}&r=|u-v|_\infty\ge2 .
 \end{cases} \tag{3}
$$

Indeed for a white target and changed site at distance less than $M/2$ from it, (1) bounds the chance of any change by $C e^{-cL}$. For changed sites at distance $D\ge M/2$ from the target, use (2) with $\lfloor D/2\rfloor$ and then the backward path bound in the last unit from the $M^d$ target spins with the same length. These give at most
$$
 (1+M^d)(2de L/\lfloor D/2\rfloor)^{\lfloor D/2\rfloor}.
$$
Here $2de L/\lfloor D/2\rfloor<0.08$ for large $L$, so even summing over $M^d$ source sites gives at most $e^{-D_{\min}}$ if all their distances are at least $D_{\min}\ge M/2$. This gives (3). Finally any prescribed finite set $U$ of coarse blocks can be cleared in a single slab with conditional probability at least $e^{-C_M|U|}$. Require that every spin in them rings during the last unit and its last mark forces plus regardless of the field. This has a positive product lower bound uniform in the table. No independence between different arrows is assumed.

## 3. Extinction with endpoint arrows

We include details of the multiscale estimate adapted from #7324, Section 3. All distances here are coarse sup distances. Write $k=d+1$, $\alpha=1-1/(2k)$. Choose an integer $R_0$ sufficiently large, then set
$$
 R_{n+1}=R_n^k,\qquad H_n=\lceil\exp(R_n^\alpha)\rceil .
$$
A center is level-zero good if its radius-$R_0$ ball contains no black site. A center is level-$(n+1)$ good if its radius-$R_{n+1}$ ball contains no $k+1$ level-$n$ bad centers at pairwise distances greater than $4R_n$. Thus the bad centers in that ball are covered by at most $k$ islands of radius $4R_n$. Level-$n$ tests use only bonds within $2+\sum_{j\le n}R_j<1.5R_n$ blocks. Bad probabilities satisfy
$$
 p_0\le C(MR_0)^d (1-p),\qquad
 p_{n+1}\le (3R_{n+1})^{d(k+1)}p_n^{k+1}
$$
by independence for separated tests. For sufficiently small $1-p$ this gives $p_n\le e^{-(k+1)^n}$, since $\sum_j(k+1)^{-j}\log R_j<\infty$.

Set $c_0=1$, $c_{n+1}=c_n-R_n^{-1/4}$, so $c_n>1/2$. From any level-$n$ good center, at any deterministic start time, consider all active paths stopped at first exit from its radius-$R_n$ ball or after $H_n$ steps, whichever comes first. We claim that the sum over distinct terminal (time, site) pairs of their conditional reach probabilities weighted by
$$
 \exp(c_n\max(R_n,\text{displacement}))
$$
is at most one. The assertion is uniform in the past. For $n=0$ every step up to the last goes to a white site. By (3) the sum over targets of the white bound times $e^{2r}$ is below $1/4$, while allowing black targets it is bounded by a constant. For an exit use $e^{2r}$ step weights, saving a factor $e^{-R_0}$ and summing the geometric series over lengths. For survival use $e^{R_0}4^{-H_0}$. These bounds give the base.

For the induction write $R=R_n$, $S=R^k$, $H=H_{n+1}$ and $b=c_n-R^{-1/4}/2$. First consider a path from the new good center to outside the radius-$S$ ball by time $H$. Compress it as follows up to reaching distance at least $S-R$.

1. At a level-$n$ good center, advance until its stopped time at level $n$. This occurs by the ultimate exit because the current radius-$R$ ball is contained in the large ball. The sum of conditional costs with exponential displacement weight of parameter $b$ is at most $e^{-R^{3/4}/2}$.
2. At a bad center, choose a covering island containing it and skip to the step just after the **last visit** to that island before the ultimate exit. If the exit itself is in the island, stop there. Each island is used at most once. Sum over the last site, time, island and the next arrow, bounding the skipped part by one. Including a possible stop in the island, the cost with weight $b$ is bounded by
$$
 B=C k (H+1)(9R)^d e^{8R}.
$$
This uses the unconditional target-color version of (3) for the arrow. The skipped displacement within the island is at most $8R$.

These are union bounds over deterministic lists of sites and times. No conditioning at a last visit is used. For each list retain only the specified good stopped events and the specified single arrows, in disjoint time intervals. Their bounds multiply by successive conditioning. Summing all type lists with at most $k$ island steps and arbitrary good steps thus costs at most $C_k B^k$ for large $R$, by at most $k+1$ geometric series. In particular the summed probability with the displacement tilt for all such prefixes is bounded by this quantity.

If the prefix is the whole exit, changing the tilt to $c_{n+1}$ saves $e^{-S R^{-1/4}/2}$. Otherwise the final exit displacement is at most $S$ plus its final step length. Bound this step separately by summing over its time, starting point inside and tilted arrow, at cost $C H(3S)^d$. The prefix already gave displacement at least $S-R$. The total spatial exit contribution is therefore bounded by
$$
 C_k B^k(1+C H(3S)^d)\exp[-S R^{-1/4}/2+R]=o(1),
$$
since $\log H=O(S^\alpha)=O(R^{k-1/2})$.

For survival anywhere inside the large ball through $H$ steps, partition time into intervals of $1+H_n$ steps. In the first step clear all islands, costing probability at least $e^{-C' R^d}$. Then all possible surviving starts inside the ball are good at level $n$. The chance that any such start supports a path for $H_n$ further steps is at most $(3S)^d e^{-R/2}$ by the induction hypothesis applied after the clearing step. Thus each interval kills every path confined to the ball with conditional probability at least $e^{-C' R^d}/2$. As $\log H\sim R^{d+1/2}$, survival is bounded by $e^{-3S}$ for large $R$, even allowing every starting site. This beats the endpoint count $(3S)^d$ and the weight $e^S$, closing the induction.

Finally fix the target at the large good center, after at least $H$ steps. Follow an active path back for $H$ steps. Confinement has just been bounded. Otherwise take the last entrance from outside the radius-$S$ ball. An entrance landing within radius $S/2$ costs $O(e^{-c S})$ by (3), summing over times, landing sites and distant sources. From a more distant landing site use the same compression until within $8R$ of the target. Before stopping, no current small ball or selected island contains the target, so all advances are possible. Summing over starts costs at most
$$
 H(3S)^d C_k B^k e^{-b(S/2-8R)}=O(e^{-c S}).
$$
This proves local forgetting for almost every environment by summability of $p_n$, and in expectation with an extra error $p_{n+1}$. Choosing the largest level with $H_{n+1}$ below the number of steps yields the stated rate for every $b>0$, since $\log\log H_{n+2}=O(k^{n+2})$. Fractional initial slabs can be run first. All small-error requirements hold by choosing $R_0$ large before choosing the defect probability.

## 4. Consequences and limits

Compactness and the Feller property give stationary laws. The forgetting bound gives uniqueness and spin-flip symmetry for almost every fixed environment. Start from independent symmetric spins and run for time $r/(100d)$. Two spins at distance $r$ have correlation $O(e^{-cr})$ by truncation to disjoint radius-$r/3$ balls and the chronological path bound. Comparing their joint law to stationarity by the two-block forgetting bound gives the claimed annealed estimate. In any stationary joint law, conditioning on the frozen environment gives a stationary spin law almost surely (first use countably many rational times and cylinder functions). The averaged two-point bound forces the second moment of the spatial mean to vanish. The proof does not give order or disorder at small $p$ below the pure critical temperature.

Run `python -B -I -X utf8 check.py` using the standard library. The [checks](check.py) verify simultaneous maximality on finite nested projections and conservative bounds on the one-step sums and scale exponents. See [output](check_output.txt) and [work log](log.md). They do not rerun the quadratic certificates from #7324.
