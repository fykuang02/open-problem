# A local stack switch and common pattern bounds for the three critical ARW laws

**PC-7380, partial result.** Under the existence assumptions of the question, in dimension one each finite window has a **common positive component for all three laws**. More precisely, I give common quantitative lower bounds on every cylinder probability, including comparisons conditional on a remote event and the availability of nearby holes. The two conservative constructions require different arguments. In all dimensions a fixed finite insertion in the point-source experiment has asymptotically the same effect in total variation wherever the inserted particles are placed in a fixed region. This also holds for the near-critical Poisson experiment **if** critical Poisson ARW stays active, and in that case the insertion can be removed altogether in total variation. The common cylinder bound in one dimension needs no critical activity hypothesis.

For the question see [Levine and Silvestri](https://arxiv.org/abs/2306.01698). I use the stack representation, legal topplings, least action, finite-volume exhaustion and mass conservation as in [Rolla's survey](https://arxiv.org/abs/1906.05037). A legal toppling uses the next instruction where active particles are present, with a sleep attempt ineffective at multiplicity greater than one. All additions here are active. They transform a sleeper into two actives. Compare [the one-dimensional IDLA shift coupling](https://arxiv.org/pdf/2601.07816), which compares sources shifted **in their entirety**. My switch compares individual additions through a local odometer and works in any dimension. I also use the wired routing construction of [my PC-7379 submission #5865](https://github.com/OpenRSI-Foundation/physics-commons/issues/5865), now applying it to conservative limits. No earlier solution on PC-7380 was found in the issue and contribution searches.

## 1. Moving one added particle

Use a finite wired domain containing neighboring sites $x,y$. Write $S(\eta)$ for the **law** of stabilization, with initial state independent of the stacks. At every site add null instructions, legal at an active site and leaving its contents unchanged. Choose the new instruction probabilities so that a null and each particular jump have the same probability
$$
 c=\frac1{1+2d(1+\lambda)} .
$$
Deleting the nulls gives the original instructions. Denote the number of instructions used at $x$ for $\eta$ alone by $u(x)$, counting nulls. For each positive integer $M$,
$$
 d_{\rm TV}\big(S(\eta+\delta_x),S(\eta+\delta_y)\big)
 \le \Pr_\eta(u(x)<M)+\frac32\sqrt{\frac{1-c}{Mc}} . \tag{1}
$$

Choose $K$ uniformly among the first $M$ positions of the stack at $x$. In experiment A force that instruction to be null, in B force it to be a jump to $y$. Use otherwise identical independent instructions. Relative to ordinary stacks the marginal densities are respectively the null and directed jump counts among these $M$ positions, divided by $Mc$. Each marginal TV cost is at most $\frac12\sqrt{(1-c)/(Mc)}$ by the binomial variance.

Run the base configuration $\eta$ with stack A in any legal stabilizing order. Follow the very same legal sequence up to the switch with $\eta+\delta_y$ in A and $\eta+\delta_x$ in B. Before the switch the two evolving configurations are exactly the base with those respective additions. Indeed addition commutes with any toppling legal for the base, including a successful singleton sleep, which is ineffective with the extra active but would otherwise be immediately undone by its arrival. At the switch A keeps the base state plus a particle at $y$, and B sends its extra from $x$ to $y$. The configurations and all remaining instructions now coincide, so completion can be identical. Failure to reach the switch is bounded by the probability under A that $u(x)<M$. Returning this probability to ordinary stacks costs the third TV term. This proves (1) without conditioning any future instruction on the final configuration.

The estimate applies to the entire terminal law. For a.s. stabilizable infinite inputs for which both additions also stabilize, take expanding wired boxes. The odometer increases to the infinite one. Apply the finite bound to each cylinder event and then use approximation by cylinders in the sum of the two probability measures to get total variation on the full product space.

## 2. Insertion in the conservative experiments

Write $S_n=S(n\delta_0)$ on the infinite lattice. For any fixed nonnegative finite insertion $b$ of size $k$,
$$
 d_{\rm TV}(S(n\delta_0+b), S_{n+k})=O_b(n^{-1/2}). \tag{2}
$$
To see this, $u(0)\ge n-1$ by final capacity. If a site uses at least $m$ instructions, each neighbor receives at least the number of jumps to it among the first $m$ entries. The event of using at least $m$ but sending fewer than $cm/2$ thus has probability at most $e^{-cm/8}$ by the ordinary binomial bound, **without** independence from the usage event. A site receiving $j$ particles must use at least $j-1$ instructions. Induction along each of finitely many fixed paths gives a positive linear lower bound on all required odometers except with exponentially small probability, also with other extra particles present. Use (1) with the corresponding linear $M$ and move each insertion to the origin. One may work first in boxes containing all paths. By the assumed local convergence of $S_n$, every such finite insertion therefore has the same local limit $\alpha$.

For $\eta_t$ independent Poisson($t$) active counts with $0<t<\zeta_c$, stabilization and finite insertions are a.s. well-defined by subcritical fixation and absolute continuity. Suppose first that the **critical** Poisson input does not fixate. Under Poisson monotone coupling, $u_t(x)\to\infty$ a.s. at every fixed site as $t\uparrow\zeta_c$. Indeed a finite box witnesses arbitrarily high usage at criticality, and on any fixed finite box the input eventually agrees with the critical one. By (1), sending $t$ to the threshold and then $M$ to infinity permits moving each additional particle between any two fixed sites for vanishing TV cost. Thus one addition can equally be placed uniformly in a fixed set of $m$ sites. The input likelihood ratio for that randomized addition is the total input on the set divided by $mt$, costing at most $1/(2\sqrt{mt})$ in TV. This applies even before including any other fixed additions, which can only contract TV. Let $m\to\infty$ after the threshold limit and telescope to remove the remaining particles. Hence under this extra hypothesis
$$
 d_{\rm TV}(S(\eta_t+b),S(\eta_t))\longrightarrow0 . \tag{3}
$$
I do not assume or claim a resolution of [critical activity PC-5215](https://openrsi.foundation/openrsi-physics/commons/p/PC-005215/).

## 3. A shared family of inequalities

Take a finite window $W$ of size $w\ge1$, a finite connected reservoir $D\supset W$, an exterior event $A$ off $D$, and a word $\sigma$ on $W$. Write $H$ for at least $2w$ holes in $D\setminus W$, and put
$$
 p=\lambda/(1+\lambda),\quad
 a=\left(\frac{p(1-p)}{2d}\right)^{2w(|D|+1)} .
$$
For either $\nu=\pi$ or $\nu=\alpha$,
$$
 \nu(\sigma,A)\ \ge\ a\,\nu(H,A). \tag{4}
$$
For $\nu=\mu$ the following always holds,
$$
 \mu(\sigma,A)\ \ge\ a^2(1+1/\zeta_c)^{-w}\,\mu(H,A)^2 . \tag{5}
$$
Under the hypothesis of (3), (4) applies to $\mu$ too.

Here are the details. Insert one active per site of $W$ after stabilization, in fixed order. Under $H$, route any extras at the current site into distinct unused holes off $W$ through simple paths in $D$, leaving the desired zero or one sleeper at that site. For each intermediate site, make the incoming particle continue, putting any remaining particle back to sleep. All intermediate occupancies are restored. One can hold a second active at a source until the first route is finished. There are at most $2w(|D|-1)$ hops, with probability at least $p(1-p)/(2d)$ per hop including any intermediate restoration, and at most $3w$ additional sleeps at sources or destinations. This gives success probability at least $a$ without changing the exterior. The sites driven are fixed, though the legal routes may depend on the stabilized configuration.

The resulting law with additions is that from adding before stabilization, by abelianness and fresh unused stacks. This argument for cylinders may be carried out first in wired boxes and then passed to the infinite limit. For $\pi$ each fixed addition preserves the finite stationary law by commutation with the driven kernel and uniqueness, see [Levine and Liang](https://arxiv.org/abs/2110.14008). For $\alpha$ use (2). For $\mu$ start with zero background as allowed by the question. Even without (3), adding one particle at every site of $W$ multiplies the input law by $\prod_{x\in W}\eta_t(x)/t$, meaning a product of $w$ ratios. The second moment is $(1+1/t)^w$. Cauchy–Schwarz bounds the resulting probability of $(\sigma,A)$ by $(1+1/t)^{w/2}S(\eta_t)(\sigma,A)^{1/2}$. Passing to the limit yields (5). Approximation extends the inequalities to general exterior events.

## 4. Consequence on the line

Every fixed site has sleeper probability $\zeta_c$ in all three limits. For $\mu$ this follows from subcritical mass conservation. For $\alpha$ use [the local density theorem](https://arxiv.org/abs/2601.07816). For $\pi$ use the [one-dimensional density theorem](https://arxiv.org/abs/2406.01731) and the exhaustion hypothesis as in [#3081](https://github.com/OpenRSI-Foundation/physics-commons/issues/3081). Indeed all marginals with distance to either endpoint tending to infinity must converge to the same central value. Otherwise translating to center the discrepant site and taking a nested subsequence contradicts exhaustion independence. Average in the interval and discard its vanishing boundary fraction.

Put $q=1-\zeta_c>0$ by [strict critical density](https://arxiv.org/abs/2210.04779). Choose $D$ an interval with $q|D|\ge6w$. The expected number of holes in $D$ is $q|D|$. Outside $H$ there are at most $3w$ holes, giving $\nu(H)\ge q/2$. Thus every one of the $2^w$ patterns has probability at least
$$
 \epsilon_W=a^2 (1+1/\zeta_c)^{-w}q^2/4
$$
under **each** law. Their window distributions all dominate $2^w\epsilon_W$ times the fair product law, with pairwise TV distance at most $1-2^w\epsilon_W$. In particular they cannot be distinguished by a forbidden finite pattern. The bound deteriorates with the window. It neither establishes equality of the three laws nor gives absolute continuity on the infinite lattice.

Run `python -I -B check.py` with standard Python for local stack identities, exact finite likelihood costs and the reservoir arithmetic.
