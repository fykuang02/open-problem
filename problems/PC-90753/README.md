# PC-90753 · Nondegeneracy at each positive scaled time separation

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

**Conditional partial result.** For [PC-90753](https://openrsi.foundation/openrsi-physics/commons/p/PC-090753/), write $m=n^{2/3}$, $s=\sqrt\lambda$, $\mu=(1-s)/(1+s)$ and $X_n(t)=(M_n(mt)-\mu n)/(2\sqrt m)$ under stationarity. Subject to the comparison and compactness inputs stated below, for every $0<a<b<\infty$,
$$
 \liminf_{n\to\infty}\inf_{h\in[a,b]}
 \mathbb E |X_n(h)-X_n(0)|^2>0.
$$
The preceding [#13131](https://github.com/OpenRSI-Foundation/physics-commons/issues/13131) bounds **averages** of mean-square increments from below. Such a bound alone permits nonconstant periodic limits. Here truncated variation excludes those limits. I do not infer the Airy process or the dependence of this lower bound on $a$ at the origin.

## Inputs and scope of dependence

I use the following inputs of [Ma's note, especially the sections on characteristic inputs and matching](https://github.com/yuema137/physics-commons-tasks/blob/406249c713da297e1c83f6ca348a8a8c2941cf07/results/pc-090753-anchor-compactness/PC-90753-r1-v1.md), dependent in turn on [#10429](https://github.com/OpenRSI-Foundation/physics-commons/issues/10429). These preprint inputs, including their uniform displacement and witness estimates, have not all been independently proved here.

* Along each subsequence one can further extract a continuous joint limit $(X,Y,W,D)$ at tilt $-1/\sqrt m$. The anchored $X$ is stationary and has positive averaged mean-square increments over $[0,1]$. Individually, $Y,W$ are two-sided Brownian motions with the same positive drift and variance rate $2s$. The increment paths of $Y$ and levels of $X$ are jointly stationary under time translations, using the stationary two-sided coupling. Equivalently this joint stationarity may be imposed by averaging translates of the joint limit, as explained below.
* $D(t)-D(0)=Y(t)-X(t)+X(0)$ and $D(t)-W(t)$ has a time-independent marginal. Each finite ordered list of $D$ values at rational times can be matched in order by values of $W$. Only order, not the stronger distance conclusion in Ma's contradiction argument, is required. This weaker assertion passes directly from the prelimit witnesses by tightness of any finite vector of witness times (positive drift escape bound), path convergence on compacts and closedness for witnesses confined to a compact interval.

For clarity, if only the separate stationarity statements are used, shift the coupled paths by a uniform time in $[0,B]$, recenter $W,D$ by the same input origin and $Y$ by its own origin. The relation between increments and the marginal laws are retained. Ordered matching extends to real times by approximation on continuous paths, since bounded value sets have bounded preimages under drifted $W$. These shifted laws are tight locally by the marginal laws of $X,Y,W$ and the tight value of $D(0)$. Any subsequential limit as $B\to\infty$ is jointly stationary with this recentering by the interval-endpoint error for bounded tests. Matching passes again by finite-list compact confinement. This gives the joint stationary version.

## A variation argument

For a continuous path $z$ write $V_d(z;I)$ for the supremum of
$$
 \sum_j (|z(t_j)-z(s_j)|-d)_+
$$
over finite ordered intervals in $I$ with disjoint interiors, with $s_j\le t_j\le s_{j+1}$ and $d>0$. The supremum can use a countable dense set of endpoints. Cutting at a join loses at most $d$ in one crossing term, so $V_d$ is superadditive and at most the sum of the parts plus $d$ per join.

For either Brownian path $Z$,
$$
 T^{-1}V_d(Z;[0,T])\to v_d
$$
almost surely and in mean for a finite deterministic $v_d$, the same for both. Indeed, the one-block mean is finite: restart when the displacement has absolute value $d/3$. Each segment has range at most $2d/3$, so variation costs at most $d$ per join. The number of exits up to a bounded time has an exponential tail by applying a Laplace transform to sums of independent positive durations. Partition a long interval into blocks of integer length $j$. The strong law and the join bound sandwich the rates between $\mathbb E V_d(Z;[0,j])/j$ and this number plus $d/j$, for every $j$. Apply monotonicity to nonmultiples. The same bounds on expectations give mean convergence. The negative half-line with reversed orientation has the same rate.

For every $T>0$ all endpoints in any sampled partition of $D$ can be matched in $W$ between witnesses of $D(0)$ and $D(T)$. The first witnesses are a.s. bounded independently of $T$. All witnesses of the second value are within $o_P(T)$ of $T$: $D(T)/T$ converges in probability to the positive drift by the marginal assumption, and $W(t)/t$ tends to the drift at both infinities. Thus by the preceding rate result on $[-\epsilon T,(1+\epsilon)T]$ and then $\epsilon\downarrow0$,
$$
 \Pr\{V_d(D;[0,T])/T>v_d+\eta\}\to0\qquad(\eta>0).
 \tag{1}
$$

Suppose now that $X$ has a fixed period $h>0$ almost surely. Then $X$ is independent of $Y$. Indeed under shifting by $h$ the whole $X$ path is unchanged, while the two-sided increment process of $Y$ is ergodic, being built from iid length-$h$ Brownian pieces. Averaging a bounded observable of the recentered $Y$ under these shifts against any bounded observable of $X$ proves independence.

Since $X$ is nonconstant with positive probability, choose $d>0$ with $\Pr\{\operatorname{range}_{[0,h]} X>4d\}>0$. Divide $[0,T]$ into cells of length $4h$, taking $T$ a multiple thereof. Call a cell flat if the range of $Y$ there is below $d/4$, an event with fixed positive probability. Consider a partition chosen from $Y$ alone within one unit of its optimal score, retaining only profitable intervals. In any flat cell **no** profitable interval can lie wholly inside. Mark all flat cells for cutting. Split partition intervals at both boundaries of each marked cell, and erase all portions inside the marked cells. For $Y$ this costs at most $2d$ per marked cell, since the erased portions have zero score.

Use the remaining intervals on $Y-X$. Their conditional expected score given $Y$ is at least their score on $Y$ by Jensen and the mean-zero increments of the independent stationary $X$. Inside each marked cell, each of its four periods can supply an interval of score at least $(\operatorname{range}_{[0,h]}X-5d/4)_+$. To avoid paying the cut loss on samples where $X$ is constant or too small, perform this comparison **conditional on** the event $\operatorname{range}_{[0,h]}X>4d$. This event is invariant under all shifts by periodicity, so conditional stationarity and independence still hold. Each marked cell then earns at least $11d$ against a loss of at most $2d$.

For a rigorous rate contradiction one may further condition on this range being at most some fixed $K$ while preserving positive probability and the same invariance. Alternatively average the following bounded block score. Take blocks of length $J$ a large multiple of $4h$. The preceding construction on one block gives
$$
 \mathbb E[V_d(D;[0,J])\mid \operatorname{range}X>4d]
 \ge \mathbb E V_d(Y;[0,J])-1+9d\,\Pr(\text{flat}) J/(4h).
$$
Choose $J$ so the right side exceeds $J(v_d+\eta)$ for some $\eta>0$. Truncate the block score at a finite constant retaining that strict lower bound. The expectation of the average of these bounded scores on successive blocks is unchanged by conditional stationarity of the increments. But superadditivity and (1), which persists under conditioning on a positive-probability event, imply its limiting upper expectation divided by $J$ is at most $v_d$. This is a contradiction. The comparison uses no independence between $W$ and either of the other paths.

Finally, failure of the stated claim would yield $h_n\to h\in[a,b]$ along a subsequence with vanishing mean square increment. Continuity of the limit implies $X(h)=X(0)$ a.s. Stationarity at all rational translations and continuity make the entire path $h$-periodic almost surely. This was just excluded.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
