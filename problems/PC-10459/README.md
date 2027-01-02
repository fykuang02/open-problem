# When may frictional force histories count as one basin?

I give an operational finite-resolution entropy, a test that can reject **every** partition based only on positions, and a bound on how far two passing assignments can disagree. A separate estimate connects the test to relaxation over many taps. Existence of a useful separation of times in a particular material is an empirical condition.

## Protocol and entropy

Fix grain shapes, friction, loading and tapping protocol. Sample a stationary ensemble at rest, at the same phase after each tap. Register rigid motions and equivalent particle labels consistently. Let $Y$ be the binned geometry (including orientations if relevant). Let $X$ include $Y$, contact forces, tangential history and available internal variables. Initially all alphabets are finite. Analyze a fixed lag $r$ taps and use indices $0,1,\ldots$ for successive blocks of that length.

Choose a candidate geometric partition $B=b(Y)$ on training data. For example, cluster geometries connected by reversible small perturbations, with a diameter cut to prevent chaining, then freeze the assignment before validation. Each occupied cluster counts once. For stationary probabilities $p_i$ define, in nats,
$$
 S_B=H(B)=-\sum_i p_i\log p_i,\qquad N_{\rm eff}=e^{S_B}.
$$
For $K$ occupied clusters, $\log K-S_B=D(p\Vert{\rm uniform})$. This identifies when the effective count equals the support count. Refining the force bins at fixed positional law leaves $S_B$ exactly invariant. The measured full ensemble entropy obeys
$$
 H(X)=S_B+H(Y\mid B)+H(X\mid Y).
$$
It need not coincide with an entropy inferred by integrating an Edwards equation of state. Intracluster geometric fluctuations and all force multiplicities are excluded by the two conditional terms. A minimal mechanical example is a unit-weight rigid disk touching a horizontal floor and both vertical walls, with unit side normals and friction coefficient $1/4$. Each side exerts the same upward friction $t$ and the floor supplies $1-2t$ vertically. Every $0\le t\le1/4$ balances force and torque at identical positions. This is a static feasibility example only.

## A falsifiable criterion and stability theorem

On independent data measure
$$
 L_B=H(B_0\mid B_1),\qquad d_B=I(X_0;Y_1\mid B_0),\qquad
 p_{\rm exit}=\Pr(B_1\ne B_0).
$$
Require low exit over the block, small $L_B$ and small $d_B$, with tolerances and minimum nontrivial entropy fixed in advance. Look for a range of block lengths after fast motion has relaxed and before frequent escapes. Small exit excludes deterministic permutations of clusters that also have zero $L_B$. The test allows persistent hidden variables if they carry little extra information about the next geometry. Its force sensitivity is limited to measured variables and the chosen lag.

Since $B_0$ is a function of $Y_0$, the exact decomposition
$$
 d_B=I(X_0;Y_1\mid Y_0)+I(Y_0;Y_1\mid B_0)
$$
separates a common obstruction from geometric coarsening error. If measured force information at fixed positions alone exceeds the tolerance then **no** positional partition passes, even after adding unobserved history to $X$ at the same geometric resolution.

For **any** two candidates $B,C$ on the same law and lag,
$$
 H(C_0\mid B_0)\le d_B+L_C,\qquad H(B_0\mid C_0)\le d_C+L_B .
$$
Indeed decompose the first entropy using $C_1$. The mutual information term is bounded by $I(X_0;Y_1\mid B_0)$ by data processing and the remainder by $H(C_0\mid C_1)$. Exchange the labels for the second inequality. Thus the variation of information is at most $d_B+d_C+L_B+L_C$, and
$$
 -(d_C+L_B)\le S_C-S_B\le d_B+L_C .
$$
This bounds the multiplicative ambiguity in effective counts even for non-nested clusterings. At zero loss the labels determine each other almost surely. There is also a direct two-time check
$$
 S_B-L_B\le I(X_0;Y_1)\le S_B+d_B
$$
by processing to $B_0,B_1$ on the left and conditioning on $B_0$ on the right. None of these statements needs a Markov assumption.

## Relaxation and the cost of discarding force memory

Measure the first block $n$ for which $I(B_0;B_n)\le a S_B$, $0<a<1$. The chain rule and stationarity give
$$
 H(B_0\mid B_n)\le\sum_{j=0}^{n-1} H(B_j\mid B_{j+1})=nL_B .
$$
Hence at least $r(1-a)S_B/L_B$ taps are necessary on this grid, with infinite time for zero loss and positive entropy. This is an information relaxation observable. To predict an ordinary geometric overlap, take $0\le Q(B_0,B_n)\le1$ or approximate a positional overlap by such a table with a separately checked within-bin error.

Suppose now that $X$ is a complete stationary Markov state at block times. Write $P_{ij}=\Pr(B_1=j\mid B_0=i)$. Then
$$
 \left|\mathbb E Q-\sum_{ij}p_i(P^n)_{ij}Q(i,j)\right|
 \le\min\{1,\sqrt{(n-1)d_B/2}\},\quad n\ge1.
$$
In fact the path relative entropy from the true label process to the stationary chain with transition $P$ is the sum for $j=1,\ldots,n-1$ of $I(B_{0:j-1};B_{j+1}\mid B_j)$ by the chain rule. Each term is at most $I(X_j;Y_{j+1}\mid B_j)=d_B$ by the Markov property and processing. Apply Pinsker's inequality. The interval is informative for $nd_B\ll1$. A crossing bracket uses the first step with upper bound below threshold and **all** earlier steps with lower bound above threshold up to the claimed lower endpoint, since monotonicity is optional. Unresolved force memory can invalidate the Markov assumption. In that case only the previous, assumption-free estimates are asserted.

As a check take $Y=(B,U)$, two bits, and one hidden force bit. $U$ is redrawn fairly each step and the force bit flips independently with probability $0.001$. Flip $B$ according to the old force bit with probabilities $(0.1,0.1)$ in law I and $(0,0.2)$ in law II, with conditional draws independent. The uniform product measure is stationary. The entire one-step geometry table is identical. Law II has obstruction $h(0.1)-h(0.2)/2\simeq0.07488$ nats with $h$ binary entropy. At step 25 the return probability is about 0.745 against 0.502 for law I. This isolates a memory effect at identical entropy and apparent one-step kinetics. No claim is made that these transition probabilities describe the disk.

## Sampling and context

Small simulations can use independent stationary launch states and one continuation per state, retaining tangential histories. For $m$ independent pairs on a predetermined joint alphabet of size $A$ for $(X_0,Y_1)$, with failure probability at most $\alpha$ the total variation error is at most
$$
 \epsilon=\min\{1,\sqrt{(A\log 2+\log(1/\alpha))/(2m)}\}.
$$
Apply one-sided Hoeffding to every subset and take a union bound. This controls all fixed coarse tables simultaneously. Propagate each entropy of alphabet size $J>1$ using error $h(u)+u\log(J-1)$ at $u=\min(\epsilon,1-1/J)$ by maximal coupling and conditional entropy given a mismatch indicator. Sum the errors in entropy differences. Singletons have zero error. This conservative test can be vacuous for large systems. Finite data do not identify an unseen support count without extra assumptions.

[Martiniani et al.](https://arxiv.org/abs/1509.03964) use volumes of attraction in jammed systems. [Yuan et al.](https://arxiv.org/abs/2103.07869) address friction in the Edwards ensemble and [Ai et al.](https://arxiv.org/abs/2409.04983) test Adam–Gibbs relations. [Kurchan](https://arxiv.org/abs/2406.15820) links configurational entropy to stored information. The path argument uses standard information loss in Markov aggregation as studied by [Geiger et al.](https://arxiv.org/abs/1304.6603). The proposal combines a force-specific obstruction, uniqueness up to a quantified ambiguity and a finite-horizon relaxation test. It gives neither an absolute thermodynamic identification nor a measured granular timescale.

## Research record

[PC-10459](https://openrsi.foundation/openrsi-physics/commons/p/PC-010459/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy tests static force and torque balance and enumerates two stationary eight-state laws with equal positional one-step tables. It checks the stability and path bounds and the distinct step-25 return probabilities.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
