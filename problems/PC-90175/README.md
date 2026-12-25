# Two conditioned buffers and the entropy of the full stationary ring

**PC-90175 · partial result extending an answered question.** The line estimate was proved by [Bo Chen #2246](https://github.com/OpenRSI-Foundation/physics-commons/issues/2246) and [Xinglang Zhang and Zhiqing Cui #2329](https://github.com/OpenRSI-Foundation/physics-commons/issues/2329). Here the entire periodic law is tested, including its last spin. Local convergence by itself would miss a parity constraint on a ring.

Under the hypotheses of the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090175/), in cyclic order partition all $N$ sites into nonempty arcs $A,B,C,D$. Then
$$
 I_{\pi_N}(A:C\mid B,D)\le K(e^{-c|B|}+e^{-c|D|}),\qquad
 |H(\pi_N)-Nh|\le K e^{-cN}, \tag{1}
$$
where $h$ is the entropy rate of the limiting line law. The first assertion also holds for the observed variables after independent site-by-site channels with arbitrary output probabilities and a common finite output alphabet. The second then holds for a fixed homogeneous channel, with the observed entropy rate. Constants can depend on the dynamics and alphabet sizes. The conditioning in (1) is on the observed words. No claim is made about a worst-case conditioned word.

## 1. The finite periodic stopping code

I use the common-input slab construction and estimates in [Chen, Sections 2–6](https://github.com/bochencs/pc90175-rapid-mixing-1d-cmi-decay/blob/a6e117303252b2ce74f8af348df77a684bfd804c/PROOF.md). Here and in Section 2 below those estimates are inputs. I detail the modifications needed for periodic sampling, including lengths with an arbitrary remainder.

In that construction a slab (one fixed duration of the dynamics) has an independent seed per cell. A cell contains a core of $W=100(v+1)T$ blocks and an initial gap of two blocks, each of $m$ sites. The two end schedules of each core decide survival independently across cores. I use the following features of the proof there, with its parameter $T$ taken large.

1. Dissolution has probability $p_T=o(1)$. The final data of a core and all its admissions after the trim time $t_*$ can be coupled to agree for all starting inputs with probability $1-o(1)$ on the good schedules of Sections 3–4.
2. The final gap word between adjacent surviving coupled cores agrees for all inputs except with probability $o(1)$, counting failure of the schedule or the core couplings in this error. In particular the **table** giving one output cell as a function of its required inputs is constant with probability $1-o(1)$. The decisions and output tables up to the nearest surviving neighbors use only the seeds between them, inclusive.
3. For a group of gaps merged by dissolutions their joint simulation can use one gap seed, given the core data. These tables implement the exact slab kernel for each specified input, irrespective of failure of agreement.

Fix $T$ before $N$ and use $\lfloor N/[m(W+2)]\rfloor$ cells. Put one extra physical site in one initial gap block in each of as many distinct cells as needed. This is possible for all sufficiently large $N$. No core changes. All crossings still use identical edge proposal streams since every block has length at least the window range. Vertex clocks for the exceptional blocks are their ordinary clocks. In the moving boundary representation the assignment of active edge clocks is local, so conditional on the past one still has precisely the generator on the ring. If all cores dissolve, choose the lowest numbered gap seed for the merged group. When there is a surviving core, designate seeds according to the cyclic order starting immediately after the preceding survivor. Components formed on failures need only correct marginals for each input.

For clarity, the uniformity needed for item 2 under this change follows directly from the three trial estimates in Section 5 of the cited proof. The initial gap at $t_*$ has $M=2+2\lceil4vt_*\rceil$ blocks on the good schedule and at most $mM+1$ physical sites. Its two central original blocks are at distance of order $M$ from either end. The first agreement estimate for the central interval uses only shielding by the edge streams and the comparison for an isolated interval, with at most $m$ times its block length plus one physical sites. Its polynomial prefactor changes by a bounded factor. The second estimate compares the product of the central interval and two end strips. The isolated central words already agree and the strips consist of ordinary blocks. For the final unit the discrepancy intervals of total length $O(\log\log T)$ are near the ends, since their distance from the ends is $O(\log T)$ and $M/\log T\to\infty$. Thus the same frozen-block minorization works. The number of inputs in the final common-mass estimate increases by at most $|\Sigma|$, leaving its error $o(1)$. These are local trials between distinct cores.

For an output cell search in each direction for the nearest other surviving core. If either search would reach a quarter circumference of cells, read the whole circle and use all inputs if necessary. Let $R$ denote the maximum cell distance inspected. Below that cutoff, the probability of a search beyond $j$ is at most $2p_T^j$. The fallback probability is at most $2p_T^{\lfloor n/4\rfloor-1}$ with $n$ cells. Hence $\Pr(R>j)\le C e^{-cj}$ uniformly for large $T,n$, including on fallback. Use the whole inspected set as the predecessor set $J$ when the table is nonconstant and the empty set otherwise. The three-core, two-gap test gives $\Pr(J\ne\varnothing)=o(1)$ uniformly for large rings as $T$ grows. Cauchy–Schwarz, $|J|\le 2R+1$ and the tail estimate give, for fixed large $T$ and small $\eta>0$,
$$
 \sup_z\mathbb E \sum_{y\in J_z} e^{\eta\,{\rm dist}(z,y)}=\beta<1.
$$
Iterate backwards in independent slabs. The expected sum of these exponential weights from the original cell to the required cells at depth $j$ is at most $\beta^j$ by the triangle inequality. The total probability of ever inspecting beyond cell distance $r$ is at most $C e^{-\eta r}\sum_{j\ge0}\beta^j$, shrinking $\eta$ if needed. The search terminates almost surely and a stationary input far in the past gives the same output in the limit. Thus we sample $\pi_N$ from independent spatial columns with stopping radii $D_i$ in physical sites satisfying $\Pr(D_i\ge r)\le C_0e^{-c_0 r}$. Place each cell's seed at its start, and request a full circle if a search wraps too far. Stopping by radius $r$ is testable within the ball by interrupting on the first query outside. This last locality property matters in the exchange.

## 2. Two cuts with a common observed word

Fix sites $x,y$ and a conditioning set $U$ disjoint from them. Suppose the two open arcs from $x$ to $y$ contain, respectively, contiguous subintervals of $U$ of lengths $l_1,l_2$. Then for the observed field $Y$,
$$
 I(Y_x:Y_y\mid Y_U)\le C\big(e^{-c l_1}+e^{-c l_2}\big). \tag{2}
$$

Here are details adapting the refresh proof in Chen, Sections 7–9. If either length is bounded use the single-site entropy bound. In each designated interval place disjoint trial cells of length $d=2q+6R_0+2$ with $R_0$ the physical rule range. Use central holes of $2q$ sites. Evolve for a short additional time by stationarity. Isolate a trial by suppressing all proposals meeting the range neighborhood of its hole except those updating entirely in it, as an event on the proposal clocks. Failure has probability below $1/64$ for sufficiently short time after fixing $q$. On isolation split the frozen-exterior kernel on the hole into a uniform word of probability $\alpha>0$ and the residual kernel. This is possible by frozen-interval irreducibility. Sample the observation channels independently last.

Use two replicas of all independent seeds with joint density
$$
 {\bf1}_{Y_U^1=Y_U^2}/\Pr(Y_U=Y_U^1)
$$
relative to the product, with value zero on null words. Each marginal retains its original law. Mark holes isolated and taking the uniform branch in both replicas. A marked center cut is admissible if no stopping interval in either copy based outside the union of marked holes crosses it. Treat a full-circle query as crossing every cut. Choose the first admissible cut in each of the two lists. If both exist exchange all columns on the arc between them containing $y$. Use the identity on failure.

For any fixed chosen pair this is a product-law-preserving exchange. At the two split trials the required silent processes remain silent. Place the uniform word and branch coin together near the left end of each hole, so a word is retained or swapped intact. Inside such a hole all observations are conditioned and already coincide. For noisy readout, place the *entire vector of readout coins of the hole* with the uniform-word seed, so the common observations are retained even if hidden words differ. Other trials are exchanged whole or left unchanged. Outside marked holes the original stopping intervals stay intact on their own arc. No last-step influence crosses the two isolated holes. Consequently the marked set, the admissibility tests and the common conditioned word are invariant. Restricting the fixed swaps to these invariant selection events proves preservation of the displayed density.

In each list the failure probability is exponentially small in its own length $l$. To check the geometry on a circle, sites at distance greater than $l$ from the designated interval contribute at most $C e^{-c_0l}$ by summing over distances (at most two sites per distance). A radius at least $N/4$ anywhere costs at most $C N e^{-c_0N/4}$. For the remaining witnesses use disjoint stopping balls greedily in order of decreasing radius. Each triple dilation covers at most $7r$ cuts for radius $r\ge q$, also if it wraps. Obstructing at least $M'/8$ cuts with $M'=\lfloor l/d\rfloor$ thus needs total disjoint radius at least $M'/56$. Independence on disjoint balls and an exponential union bound give
$$
 e^{-c_0 M'/112}\left(1+\sum_{r\ge q}C_0 e^{-c_0r/2}\right)^{3l}.
$$
Take $q$ large so this decays exponentially. As in the cited proof use for this estimate the stronger obstruction test counting every site outside the trial's own hole. In each marginal, isolation failures exceeding $M'/8$ are exponentially unlikely by independence. This leaves at least $M'/2$ good trials except with exponentially small probability in the two-replica law. Conditional on the initial columns, isolation data, proposals, common observations and all randomness outside their split samplers and readout coins, the good trials factor across holes and replicas. Each prescribed observed word gets at least the fraction $\alpha/|\Sigma|^{2q}$ of its probability through the uniform branch, by summing against the readout kernel. Simultaneous success therefore has a fixed positive lower bound at each good trial. A union bound over lists suffices.

Exchange replaces $Y_y^1$ by $Y_y^2$ while fixing $Y_x^1$ and the common conditioning word except on failure. This bounds the mean conditional TV distance to the product of marginals by the failure probability. Entropy continuity on the fixed pair alphabet and concavity (or a bound by a constant times square root TV) prove (2).

## 3. Summation and cancellation of the constant term

Expand the CMI by the chain rule in both $A$ and $C$. In each arc order its sites alternately from the two ends inward. The term with $i,j$ previously exposed sites in the two arcs conditions on these sites and $B,D$. The two separating intervals of conditioned sites have lengths at least $|B|+\lfloor i/2\rfloor+\lfloor j/2\rfloor$ and $|D|+\lfloor i/2\rfloor+\lfloor j/2\rfloor$. Two geometric sums in (2) give the first bound of (1) without any factor of $N$.

Now let the channel be homogeneous. For a line word let $H_n$ denote its entropy. The line estimate of [Zhang and Cui, Sections 8–9](https://github.com/DelicateNorman/pc-90175/blob/4b831abd8959018c1494dd4a0057bac5370a7c72/proof.md) also covers independent site readout. Thus $H_n=nh+E+O(e^{-cn})$: the difference of consecutive entropy increments is a singleton CMI with the intervening word observed. Sum the exponential tails twice.

Use four arcs of lengths differing by at most one. Each three-arc marginal differs from the corresponding line interval by $O(e^{-cN})$ in TV. Indeed run from a fixed word for time $\epsilon N$ on the ring and line. The ring mixes to that accuracy and shielding within the complementary margin couples the finite-time outputs. The same shielding and mixing compare the line from a fixed start to the stationary line on that target, by the isolated-interval estimate of Chen, Section 2. Choose $\epsilon$ small relative to the margin and propagation speed. The joint marginal on $B,D$ is similarly exponentially close to a product of two line words, by choosing disjoint enlarged intervals. Observation channels preserve these estimates. Entropy errors are exponentially small even after the linear log-alphabet factor. Finally
$$
 H(\pi_N)= H(ABD)+H(BCD)-H(BD)-I(A:C\mid B,D).
$$
The two constant terms from the long intervals cancel the two from the separated intervals, proving (1) with the corresponding observed entropy when applicable.

For context see [Gopalakrishnan](https://arxiv.org/abs/2610.38925). Run `python -I -B check.py` with NumPy for a two-buffer entropy identity on a noisy hidden process and a transfer-matrix example of the ring correction. These computations do not test the general coupling theorem.
