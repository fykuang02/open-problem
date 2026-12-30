# Contact estimates with two finite regions

This note supplies the ordering argument for [the one-period theorem](README.md). We adapt Qianli Ma's boundary entropy estimate in [Gibbs States with Two Independent Periods in the Three-Dimensional Ising Model, §3](https://doi.org/10.5281/zenodo.25677718). We need a finite version with *correlated* exteriors, and an implication from vanishing contacts to order when the marks themselves need not converge to infinite-cluster indicators.

## 1. Disagreement bonds

Let $X,Y$ be Ising samples at the same $\beta>0$. In a region $D$, possibly infinite, require the product Gibbs specification on every finite subset. In other words, given both exteriors of a finite $F\subset D$, the two interiors are independent finite-volume Ising samples with their respective boundary spins. The same condition may be imposed given additional information such as an initial pure-state label.

Put $U=(X+Y)/2$, $W=(X-Y)/2$. Independently given both spin samples and any additional initial label, put an open bond with probability $p=1-e^{-4\beta}$ on each edge $e=xy$ with $W_x=W_y\ne0$, and leave all other bonds closed. Call the eligibility event $A_e$ and the open indicator $I_e$. Only sites with $W\ne0$ enter these clusters. For such a pair of sites the spin weight on the edge is $\exp(2\beta W_xW_y)$. Combining with the bond kernel gives $e^{-2\beta}$ for a closed edge regardless of the signs, and $e^{2\beta}-e^{-2\beta}$ for an open edge, which requires equality. The agreement term on general edges is $\exp(2\beta U_xU_y)$.

In a finite marking region $\Delta\subset D$ use only its internal bonds. Mark a cluster if it reaches $\partial_{\rm in}\Delta$, the sites with a neighbour outside. Marks have the sign of $W$ on the cluster. Unmarked clusters can be flipped separately or together without changing the conditional law. For an edge define $d_e$ to be the probability of opposite marks at its two endpoints. Write $r_x$ for the probability of a negative mark and $q_x$ for the probability of either mark.

## 2. A smaller region for the entropy cost

Let $\Lambda\subset\Delta$ with no site of $\Lambda$ on $\partial_{\rm in}\Delta$. Denote both ends of the crossing edges of $\Lambda$ by $\partial_2\Lambda$. We have
$$
 2p^2\sum_{e\subset\Lambda} d_e^2
 \ \le\ (24\beta+6\log 2)\sum_{x\in\partial_2\Lambda} r_x .       \tag{C1}
$$
The bound holds after mixing over initial labels as well. The use of *both* sides of the boundary lets us dispense with an entropy of the locations of the marked sites.

Change $W$ from minus to plus on the negative marked sites in $\Lambda$. Close every crossing bond incident to a changed inner endpoint. Leave every internal bond and the entire exterior unchanged. Call the image law $Q$ and the original law $P$. Condition on the exterior spins and the wholly exterior bonds. Use relative entropy of the finite conditional laws, averaged over this common exterior.

The joint weights on internal edges are unchanged. Every resulting edge state is legal. For a crossing edge at a changed endpoint a closed-to-closed change costs zero. The ratio of old to new weight for an open-to-closed edge is $e^{4\beta}-1\le e^{4\beta}$. Thus the mean increase of negative log likelihood costs at most $24\beta\sum_{x\in\partial_{\rm in}\Lambda}r_x$.

To invert the change, start from all negative disagreement sites on $\partial_{\rm in}\Delta$, which are outside $\Lambda$. Explore their original open clusters inside $\Delta$ in a fixed deterministic order. All inner-inner and outer-outer bond bits are known. Every time an unqueried crossing edge is encountered, read its original bit from a record, continuing across it only if it was open. No endpoint signs are needed during this exploration. Every queried edge touches an originally negative marked vertex, so the number of bits used is at most six times the number of negative marks on $\partial_2\Lambda$. At termination the exploration has recovered exactly the original negative marked set, hence all changed spins. It has queried all crossing edges which could have changed. All unqueried bits were unchanged. For each fixed image and exterior the record is a prefix code since the algorithm itself determines when to stop. The conditional Shannon entropy lost under the map is bounded by the conditional expected length times $\log 2$. These estimates prove the upper bound in (C1).

For the lower bound use the chain rule, retaining the cost of the internal bond law given all spins. The reference is a product kernel, so the cost dominates the sum of one-edge conditional entropies. Pinsker's inequality followed by Jensen gives at least $2\sum_{e\subset\Lambda}(E_Q[I_e-p1_{A_e}])^2$. The bond expectations did not change. The eligibility probability increased by $d_e$. Indeed for edges involving an unmarked disagreement cluster the change has mean zero by its fair sign, and for two marked endpoints exactly the opposite signs gain eligibility. This proves (C1). It is important to use the *larger* region for marking, so a mark in the cost on the smaller boundary still requires a long path.

We will also use this finite-energy observation. If a fixed connected finite box $B$ deep inside $\Delta$ meets marks of both signs with probability $\delta$, some internal edge has $d_e\ge c(B,\beta)\delta$. On this event the two marked paths have last exits from $B$ with distinct inner and distinct outer endpoints. Retain the two exterior tails. Inside $B$ assign agreement nowhere, make one exit site negative, and extend a positive path from the positive exit up to a neighbour of the negative one along a simple path. Open the path bonds and the two exits, closing other incident bonds. These are legal assignments of uniformly positive conditional probability given the exterior spins and wholly exterior bonds. There are finitely many exit pairs. The conclusion also holds for an infinite marking rule using paths to infinity.

## 3. Order from finite marks

Consider a sequence of pair laws with product specification in growing regions eventually containing every fixed box. Suppose a random label chooses two pure Gibbs states $\rho,\eta$, with the same label distribution throughout the sequence, and conditionally the single marginals are exactly $\rho,\eta$. Require the product specification given this label as well. Let $\Delta$ exhaust space in the sense of containing every fixed box eventually. If $d_e\to0$ for each fixed edge (under the averaged law), then almost surely $\rho,\eta$ are stochastically comparable.

Here are the details. Otherwise on a positive-measure label set one can fix increasing cylinder functions $0\le f,g\le1$ and a single $a>0$ with
$$
 \rho(f)-\eta(f)>4a,\qquad \rho(g)-\eta(g)<-4a .
$$
Use a countable set of finite upper-set indicators. All probabilities in the next argument are conditional on the label. Swapping all unmarked clusters preserves their law. If no negative mark meets the support of $g$, the new $X$ there dominates the old $Y$. This event is invariant under the swap. Thus the probability of a negative mark meeting the support is at least $4a$.

Choose a fixed large cube $K$ enclosing both supports. Shrink the label set, keeping positive measure, so that for both marginals the mean absolute difference between the conditional mean of $f$ given the outside of $K$ and its unconditional mean is less than $a^2$. This is possible by tail triviality, the backward martingale theorem and the unchanged marginals.

Let $E$ be the event that a negative open path from $\partial_{\rm in}\Delta$ reaches an exterior neighbour of $K$ without entering $K$. Then $P(E)\ge4a$ by the preceding negative mark. The event only uses spins and bonds outside $K$. It is invariant under the unmarked swap, since all paths in question are parts of marked clusters. The product specification therefore gives
$$
 E_P[1_E(f(X)-f(Y))]\ge4a P(E)-2a^2\ge14a^2.
$$
In particular a positive mark meets the support of $f$ on $E$ with probability at least $14a^2$, by the same swap argument with signs reversed. On this event both signs occur within a fixed enlarged cube. Averaging over labels and using finite energy contradicts the vanishing of all its contacts. This proof requires no lower semicontinuity assertion for a connection to infinity.

## 4. Two independent samples of the same pure state

In an infinite product law mark precisely the infinite disagreement clusters. If all opposite contacts have probability zero, both signs cannot coexist by the same finite-energy argument. Existence of an infinite cluster of a specified sign is a tail event of the pair and the independent bond marks: changing finitely many sites or edges cannot remove every infinite piece or assemble one out of finitely many finite pieces. The joint tail is trivial for independent samples of pure states and independent auxiliary randomness, by approximation by products of cylinder functions and conditioning off increasing cubes. For identical marginals the two sign events have equal probability. Both must therefore have probability zero.

In this case for independent samples of a pure state $\alpha$,
$$
 P(x\leftrightarrow y\text{ by disagreement bonds})
  =E[W_x W_y]=\tfrac12\operatorname{Cov}_\alpha(\sigma_x,\sigma_y).       \tag{C2}
$$
Flip a finite cluster to see cancellation when the sites are in distinct clusters. For $\alpha=\pi^+$ or $\pi^-$, the all-zero contact assertion follows directly from (C1) on growing cubes, by translation invariance, the area bound on its right and passage from finite marks to infinite ones. Consequently for $\beta>\beta_c$ in either homogeneous phase an arm to radius $R$ has probability at most $Ce^{-cR}$ by the [exponential decay theorem](https://arxiv.org/abs/1808.00439) and a sum over the cube surface.
