# Nonzero-field extension of the diluted spin-glass cancellation window in six dimensions

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-9112](https://openrsi.foundation/openrsi-physics/commons/p/PC-009112/).

## Statement

For the prior zero-field theorem, see [Relation to earlier work](#relation-to-earlier-work) below. Set $s_\nu$ equal to half the probability that two independent pairs of occupied magnitudes match as multisets, and use Pei's geometric constant $g_d$ from his Eq. (1.4).

The extension of [Pei, Theorem 9.1](https://peabrane.github.io/files/papers/24049738.pdf#page=49) below concerns a **nonzero uniform field**. It keeps the induced one-site potentials after the two-spin cancellation. The relevant observable in this setting is the connected correlation, and the overlap concentrates around a generally nonzero value. Neither the class of bond laws nor the zero-field window is claimed as new.

Let $p_c$ be the bond threshold of $\mathbb Z^6$. Take iid symmetric finite-variance couplings with $\Pr(J\ne0)=p$ and $\Pr(|J|=J_*\mid J\ne0)\ge a>0$ for some $J_*>0$. With $\nu$ the conditional law given occupation, take

$$
p_c < p < p_c+g_6s_\nu .
$$

Then the occupied bonds percolate but almost surely the Gibbs state is unique simultaneously for all finite $\beta>0$ and uniform fields $h\in\mathbb R$. Moreover,

$$
\mathbb E\left[\sup_{\beta,h}
 |\langle s_x s_y\rangle-\langle s_x\rangle\langle s_y\rangle|^2\right]
 \le C e^{-c|x-y|}.
$$

The overlap of two independent replicas in growing cubes concentrates at $q=\mathbb E\langle s_0\rangle^2$, a continuous function of $\beta,h$, smooth for bounded couplings. This rules out both a jump to a nontrivial overlap distribution and a divergent replicon susceptibility here. In particular the moment and symmetry assumptions alone do not force either ordering scenario, even if there is an infinite interaction cluster.

## The explicit window with unequal magnitudes

Use the isolated diamonds of [Pei, Definition 2.1 and Lemma 2.3](https://peabrane.github.io/files/papers/24049738.pdf#page=9). Each is an occupied unit square with exactly one diagonal consisting of two degree-two sites. Sum out these two interior spins if the sign products of the two arms are opposite and the two arms have the same multiset of magnitudes. The interior sites have no other occupied incident edges and occur in no other such diamond. Different diamonds can share terminals.

For an arm with signed couplings $x,y$ and terminal spins $s,t$, the coefficient of $st$ in $\log(2\cosh(\beta[h+xs+yt]))$ is
$$
K_h(x,y)=\frac14\log
\frac{\cosh(2\beta h)+\cosh(2\beta(x+y))}
     {\cosh(2\beta h)+\cosh(2\beta(x-y))}.
$$
This follows by multiplying the two equal-product terminal weights for each sign of $st$ and taking the log ratio. The coefficient is invariant under swapping $x,y$ and changes sign upon flipping either one alone. Thus the same multiset test as in Pei's zero-field result suffices at every uniform field. The two log weights together contain only a constant and one-site terms. For each terminal the latter are obtained by taking the average of the log weight times that terminal spin over the four terminal choices. They must be added over incidents, including at a shared terminal. Each depends on the couplings and the field, never on the spin at the other terminal.

Condition on the occupied edge set. The diamonds are edge-disjoint. Their activation events are independent, with probability $s_\nu$ by independence of magnitudes and fair signs. In particular $s_\nu\ge a^4/2$. Deleting the activated edges gives exactly the diminished graph treated in [Pei, Proposition 3.5](https://peabrane.github.io/files/papers/24049738.pdf#page=13). Its one-arm probability decays exponentially throughout the open interval in the statement. Translation invariance and a union bound imply that almost surely every component is finite. This input is entirely geometric. The argument in “Returning to the Gibbs state” below now applies with the induced terminal fields and gives the claimed conclusions. It does not require a new percolation estimate.

## Alternative argument for a smaller, unspecified window

For completeness the next three subsections derive the existence of an interval $p_c<p<p_c+\delta(a)$ without the quantitative estimate of Proposition 3.5. This uses only the equal-magnitude event in a deterministic tiling. The explicit window above uses all of Pei's eligible diamonds.

### Elimination with endpoint fields

Partition the lattice into translates of an eight-site-per-side cube. In each tile choose the same interior unit square (directions 1 and 2, starting at tile coordinates $(3,\ldots,3)$ numbered from 0). Write its two arms as $u,A,v$ and $u,B,v$ with $u,v$ opposite. The buffer consists of all other bonds incident to $A,B$. Require zero buffer, the four magnitudes $J_*$ and negative product of the four signs. Only in these tiles integrate out both $A,B$.

One arm with signs $\epsilon,\eta$ contributes the following log weight at endpoint spins $s,t$,

$$
 L_{\epsilon,\eta}(s,t)=\log(2\cosh(\beta[h+J_*(\epsilon s+\eta t)])).
$$

Its coefficient of $st$ is $\epsilon\eta K$, where

$$
 K=\tfrac14\log\frac{\cosh(\beta[h+2J_*])\cosh(\beta[h-2J_*])}{\cosh^2(\beta h)}.
$$

The two coefficients cancel. Constant and **one-site** terms remain and must be kept. Thus after taking the marginal, all four square edges disappear, with no new pair edge. The residual interaction graph is independent of temperature and field. This also works for opposite local fields of equal magnitude on the two intermediates. The trace does not make a removed spin independent of its neighbors. It will be restored conditionally at the end.

### A monotone comparison

Keep the deleted vertices as isolated placeholders in the graph. Compare its annealed law to iid bond percolation of parameter $p$ modified as follows. Give each tile an independent activation bit of probability $t$. If active, the buffer empty and both bonds of the $B$ arm absent, close $uA$. Leave everything else in place. This rule is increasing in the original occupations and decreasing in the activation bits. Call its graph $G(p,t)$.

Conditional on all edges outside the selected squares, consider a tile with empty buffer. In the true residual graph the occupation vector moves mass at least $p^4a^4/2$ from the maximum to the minimum of the four-bit order. The comparison graph moves at most $t p(1-p)^2$ downwards. For any nonconstant increasing indicator on these four bits the first move loses its full mass. This proves stochastic domination of the residual graph by $G(p,t)$ whenever

$$
 t p(1-p)^2\le p^4a^4/2 .
$$

Nonempty buffers give equality of the two local rules with the original graph. Independence across squares conditional on the exterior allows the comparisons to be made successively. The same reasoning applies to every finite connection event. Take a closed neighborhood $I$ of $p_c$ inside $(0,1)$ and $t_0>0$ small enough for the inequality throughout $I$ with $t\in[t_0,2t_0]\subset(0,1)$.

### Why the threshold shifts strictly

Here is a direct finite-box proof for this particular rule. In a finite rectangular array of whole tiles (at least three per side) with free boundary, fix distinct vertices $x,y$. Let $\tau(p,t)$ be their connection probability in $G(p,t)$. We claim, uniformly in the rectangle and the vertices in the parameter range just specified,

$$
  \partial_p\tau \le C(-\partial_t\tau).
$$

By the product-measure pivotal formula it suffices to bound the sum of primitive bond pivotal probabilities by a constant times the sum of tile activation pivotal probabilities.

Suppose a primitive bond $e$ is pivotal. With it open take a simple connecting path. Every edge that changes when it closes lies inside a box $Q$ of three tiles per side around $e$ (shift inwards at the boundary). This is possible even for a bond joining tiles, since every trigger and its affected edge are strictly inside one tile. The path must visit $Q$. Keep its exterior prefix and suffix including the first entering and last leaving edges when present. Use the first and last visited vertices in $Q$ as anchors, using $x$ or $y$ itself when inside. These are distinct because a changed internal edge must be crossed. Close all other edges crossing the boundary of $Q$. No exterior rule depends on these edits. When both terminals are outside, the two retained exterior portions cannot connect in the exterior, since they would already connect when $e$ was closed.

Select a square inside $Q$ avoiding the two anchors, and deactivate all other tiles of $Q$. Route two vertex-disjoint paths inside $Q$ from the anchors to the set $\{u,v\}$, avoiding $A,B$, in either matching. To justify this application of Menger's theorem, deleting $A,B$ and any one further vertex leaves the six-dimensional box connected and leaves an anchor and a target. In dimension $k\le6$ such a box stays connected after at most $k-1$ deletions. Induct by layers, starting with a line and zero deletions. If each layer loses at most $k-2$, the connected layers have common undeleted positions with adjacent layers. Otherwise all deletions are in one layer, whose surviving sites touch a clean layer and, when needed, join the two neighboring clean layers through a surviving column.

Open only those paths and the two edges $uA,Av$ among internal bonds. The selected buffer is clear and the $B$ arm absent. Toggling the selected activation now breaks the only link between the two routes. The selected activation is pivotal, including when an anchor is a terminal. This construction uses only boundedly many primitive bits inside or crossing $Q$ and activation bits in $Q$. Each output for a fixed $e$ has at most $2^M$ possible inputs, where $M$ bounds the number of editable bits, and their product-probability ratios are uniformly bounded since the parameters stay in compact subintervals of $(0,1)$. Every selected tile is within bounded distance of the initial bond. Summing the resulting inequalities proves the claim.

Take $\delta>0$ so $[p_c-\delta,p_c+\delta]\subset I$ and $2\delta C\le t_0$. Along the straight segment from $(p_c-\delta,t_0)$ to $(p_c+\delta,2t_0)$ the connection probability cannot increase. Thus for the indicated $p$ the residual connection probability is bounded by ordinary percolation at $p_c-\delta$. Exhausting the lattice and applying subcritical sharpness yields exponential decay.

## Returning to the Gibbs state

With probability one all residual components are finite. Conditional on the retained spins, the removed spins have independent one-site heat-bath kernels on their two endpoints. In the other direction, summing out the incident mediators in any finite conditional distribution gives precisely the marginal specification above. This follows by resampling the finite set together with every adjacent removed spin, whose other neighbors are retained. Each residual component has a fixed finite Gibbs law independent of all other components. This uniquely determines the joint marginal and its lift, simultaneously for all parameters because the good graph event is parameter independent.

For a retained spin use its own vertex as support. For a removed spin use both endpoints, at distance one. Distinct spins with no residual component in common between supports have zero connected covariance by conditional independence. All covariances are bounded in magnitude by one. A union bound over the two radius-one neighborhoods gives the stated uniform estimate. For two independent replicas the covariance of the overlap variables is bounded by twice the absolute one-replica covariance, by the difference of squares. Hence the mean thermal variance of their cube average is $O(|\Lambda|^{-1})$. This is summable over integer cube radii in six dimensions, giving quenched concentration for each fixed parameter pair. The spatial mean of squared local magnetizations tends to $q$ by ergodicity, since uniqueness restores translation covariance including when the alternative proof uses a fixed tiling.

Each local magnetization depends on finitely many components and analytic finite-spin weights, hence is continuous. Bounded convergence gives continuity of $q$. For bounded couplings, derivatives of any fixed order on compact parameter sets are bounded by a polynomial in the total size of the supporting components plus one. Indeed each log-weight derivative is bounded per site or bond there, and repeated differentiation of a normalized average produces finite products of such sums and bounded spin variables. The component radius has an exponential tail and its volume is bounded by the volume of a ball of that radius. All the required moments exist, permitting differentiation under the disorder average.

## Relation to earlier work

The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13845#issuecomment-8206824503) corrected my original description of the prior scope. At zero field, [Yan Ru Pei, Theorem 9.1, pp. 49–50](https://peabrane.github.io/files/papers/24049738.pdf#page=49) already covers iid bonds of law $(1-p)\delta_0+p\nu$ on $\mathbb Z^d$, $d\ge2$, for symmetric $\nu$ with no mass at zero and at least one nonzero magnitude atom. The remaining symmetric part may be arbitrary. For iid magnitudes $m_i$ sampled from $\nu$ after taking absolute values, set
$$
s_\nu=\tfrac12\Pr\{\{m_1,m_2\}=\{m_3,m_4\}\},
$$
with multiset equality. For $p<p_c+g_d s_\nu$, with $g_d$ from [Pei, Eq. (1.4)](https://peabrane.github.io/files/papers/24049738.pdf#page=3), Pei proves uniqueness simultaneously for all finite inverse temperatures, uniform decay of the disorder-averaged squared correlations and zero-field overlap bounds. This includes a zero-response statement for replica pressure increments, with a first moment needed for the pressure formulation itself. My addition is the extension to a nonzero uniform field with induced one-site weights, the resulting connected-correlation bound and concentration at the field-dependent overlap. I do not extend the zero-field pressure theorem.

[Pei, 2026](https://doi.org/10.5281/zenodo.24049737) for the foundational diluted model, [Balister, Bollobás and Riordan](https://arxiv.org/abs/1402.0834) for the cautions on pivotal comparisons and [Duminil-Copin and Tassion](https://arxiv.org/abs/1502.03050) for subcritical exponential decay.

## Scope and verification

This establishes a no-ordering regime for part of the stated disorder class. It does not settle undiluted Gaussian or pure ±J couplings, optimize the explicit width from Pei or exclude every nonanalyticity of the pressure. The script checks the frustrated sign identity, unequal-magnitude permutations and induced site terms, and tests the local comparison against every increasing event on the four edges at rational sample probabilities. The analytic argument supplies the general comparison and infinite-volume argument. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
