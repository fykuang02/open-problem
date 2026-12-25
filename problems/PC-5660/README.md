# A state test on one ring and a uniform fidelity gap for nonzero momentum

**Partial result for [PC-5660](https://openrsi.foundation/openrsi-physics/commons/p/PC-005660/).** On finite bosonic rings there are absolute constants $\epsilon,c>0$ with the following property for all sufficiently large $L$. Any pure translation eigenstate of nontrivial character has squared overlap at most $1-\epsilon$ with **every** product-state circuit of light-cone radius at most $cL$. Circuit gates and input may break every symmetry. The same conclusion holds at any fixed nonintegral charge per cell, including $Q_L=1$ with $L\to\infty$, provided the target is also a translation eigenstate.

The input in the proof is a quantity defined on the ring state alone. It allows preparation errors that do not scale with the momentum spacing. [Gioia and Wang](https://arxiv.org/abs/2112.06946) give the original exact obstruction and gauge twists. [Qian #3005, §4](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/23c75da4b0d21aa6a4d3e5e87db265655430b2d7/problems/PC-005660-unified-operator-algebraic-lsm/proof.md) extend the exact result to uniform almost-local evolutions. I use their idea of exposing a cut by removing gates and comparing a translated cut. My additional steps are to use **one** family of nearly pure interval marginals, prove stability of its gluing phases, and test many shifts directly on the original ring. These avoid multiplying errors by the length of a periodic lift.

## 1. State criterion

Take $T$ to shift sites to the right and $T\psi=z\psi$. Put $b=\lfloor L/100\rfloor$, $r=\lfloor b/10\rfloor$. For a unitary $U$ on $[-r,r)$ centered on the link before 0 write $U_x=T^xUT^{-x}$. Define
$$
 D_L(\psi)=\inf_U\ \max_{b\le a\le L-b}
 \big[1-\|\rho_{[0,a)}(U_0 U_a\psi)\|_\infty\big].
$$
All ranges are integer ranges. The marginal norm is the maximum expectation of a rank-one projection in that interval algebra. No compatible preparation procedure for different $L$ enters $D_L$.

**Claim.** If $D_L\to0$ on any sequence with $L\to\infty$, eventually $z=1$. In particular the infimum over nontrivial momentum sectors stays uniformly positive. Throughout the proof $o(1)$ errors are uniform over the indicated lengths, cuts and choices of sectors.

Choose minimizing collars, and for each $a$ choose a unit top eigenvector $v_a$ of this marginal. For a cyclic partition with ordered lengths $a_1,\ldots,a_k\ge b$ and first cut $x$, applying all $U$'s gives, in cyclic tensor order,
$$
 p_x(a_1,\ldots,a_k)\bigotimes_i v_{a_i}+o(1)
 \tag{1}
$$
in vector norm, for some unit phase. Indeed the other collars are outside the chosen interval, so each marginal is exactly the translated two-cut marginal by translation symmetry of the density operator. The product of the commuting top-vector projections has expectation at least $1-kD_L$, and $k\le 101$ for large $L$. Fix phases by positive overlap after removing $p_x$. Then $p_x=z^{-x}p_0$ for that same ordered list.

For $a,b'$ at least $b$ with sum at most $L-b$, remove their common collar by $U_a^\dagger$ on an interval starting at zero. Comparing the two- and three-interval instances of (1) with an identical spectator gives
$$
 U_a^\dagger(v_a\otimes v_{b'})=c(a,b')v_{a+b'}+o(1),\qquad |c(a,b')|=1 .
$$
The scalar can be fixed by the inner product on the combined interval. It is independent of the spectator. Removing the two internal collars of three adjacent intervals in both orders gives
$$
 c(x,y)c(x+y,t)=c(y,t)c(x,y+t)+o(1)
 \tag{2}
$$
for $x,y,t\ge b$, $x+y+t\le L-b$. The collars commute and multiplication by unitaries costs no norm. Write $R(x,y)=c(x,y)/c(y,x)$. Applying (2) to $(x,y,t),(t,x,y),(x,t,y)$ and canceling shows $R(x+y,t)=R(x,t)R(y,t)+o(1)$, and likewise in its second argument.

## 2. Stability on an integer interval

We prove $R(x,y)=1+o(1)$ uniformly for $b\le x,y\le2b$. Merely iterating a unit-step relation would lose uniformity.

First, a unit-valued function $g$ on $[0,N]$ with $g(0)=1$ and additive multiplication defect at most $\delta$ is within $O(\delta)$ of $e^{i\theta x}$ uniformly, with an absolute constant for small $\delta$. Choose $\lambda^N=g(N)$ and periodize $h(x)=g(x)\lambda^{-x}$ on the cyclic group. Its defect is at most $2\delta$, by comparing a wrapped sum $x+y$ using $x=(N-y)+(x+y-N)$ and $N=(N-y)+y$. For each translation $a$,
$$
 \sum_\chi |\widehat h(\chi)|^2 |\chi(a)-h(a)|^2\le4\delta^2
$$
by Parseval with normalized counting measure. Averaging in $a$ finds a character with mean square error at most $4\delta^2$. For each fixed $a$ average the triangle bound for $|h(a)-\chi(a)|$ through $h(a+x)\overline{h(x)}$ to obtain at most $6\delta$. Undo the root. This proves the assertion.

Take $N=2b$ and set
$$
 B(x,y)=\frac{R(x+b,y+b)R(b,b)}{R(x+b,b)R(b,y+b)},\quad 0\le x,y\le N .
$$
This is alternating, equals one on either axis, and agrees with $R$ to $o(1)$ when $x,y\ge b$. It is uniformly approximately multiplicative in each argument, including small arguments. Indeed compare the decompositions $(x+b)+(x'+b)$ and $(x+x'+b)+b$ at fixed second argument, then divide by the same relation at second argument $b$. All totals used are at most $7b$. Write $\delta=o(1)$ for the largest defect of $B$.

The preceding lemma gives $B(x,y)=u(x)^y+O(\delta)$ with $u(0)=1$. For each valid $x,x'$ all powers up to $N$ of $u(x+x')/(u(x)u(x'))$ lie within $O(\delta)$ of one. Thus the phase itself is within $O(\delta/N)$ of one. Indeed the principal angles start at zero, have small increments, and cannot wrap across the excluded arc. Apply the lemma again to $u$. We get
$$
 B(x,y)=e^{i\kappa xy}+O(\delta).
$$
The diagonal equals one. Hence $|e^{i\kappa x^2}-1|=O(\delta)$ for every $x\le N$. Take $\kappa$ principal. It is $O(\delta)$ by $x=1$, and $|\kappa|N^2=O(\delta)$ because each successive square is at most four times the previous square, so it cannot jump directly from the small allowed neighborhood of zero to the next one. This proves the desired estimate.

Now partition $L$ into lengths in $[b,2b]$ with arbitrary first length $a$ in that interval. This is possible by dividing the remainder into pieces of size $b$ and distributing the excess. Swapping adjacent lengths changes $p_0$ by $o(1)$, by first gluing that pair in each list to obtain the same shorter list, and using $R=1+o(1)$. Moving the first length to the end takes at most 100 swaps. The resulting list at origin $a$ is the original physical partition with factors cyclically reordered. Equation (1) therefore implies $z^a=1+o(1)$ for **all** $b\le a\le2b$. Differences cover $[0,b]$, and bounded sums cover $[0,L]$. A nontrivial $L$th root has powers averaging zero. This proves the claim even when $P$ tends to zero or $L$ is prime.

## 3. Why a nearby shallow circuit suffices

Let $\phi=C\Phi$ with $\Phi$ a product and $C$ layers of disjoint gates contained in arcs of lengths at most $R_j+1$ in layer $j$. Let $\ell=\sum R_j\le b/100$. Suppose $\|\phi-\psi\|=o(1)$ after a phase. We show $D_L=o(1)$.

At any link $s$ one can remove a unitary $V_s$ supported on $[s-\ell,s+\ell)$ so that $V_s\phi$ is prepared on the open interval cut at $s$. To see this, collect crossing gates of the first layer and in each later layer add crossing gates and gates hitting the previously collected support. The uncollected gates move before the collected ones, and the inverse collected circuit is $V_s$. At several cuts separated by at least $b/3$ the same rule acts independently, so the resulting state is a product of the prepared arcs. These facts are also used in #3005.

Set $U=V_0$. The potential issue is that $U_a$ need not equal $V_a$. To check it, take the midpoints $p,q$ of the two arcs between $0$ and $a$. The extra cuts $V_p,V_q$ act within the respective arcs. Then
$$
 V_pV_q U_0 U_a\phi=(U_a V_a^\dagger)V_pV_qV_0V_a\phi .
$$
On the right only the two adjacent pieces $[p,a),[a,q)$ are touched after the four natural cuts. Their joint state is pure. Its marginal on the union $E=[p,q)$ is within $o(1)$ in trace norm of a product across $a$, as follows. On $E$ the operation $U_0$ is invisible. Before applying $V_p,V_q$, enlarge $E$ on each side by $\ell$ so that all relevant gates lie inside. The marginal of $U_a\phi$ there is within $o(1)$ of that of $T^a V_0\phi$ since $\phi$ is close to the translation eigenstate up to phase. The latter marginal is product across $a$ by additionally cutting the translated preparation near the antipode of $a$, outside the enlargement. Conjugating by $V_p,V_q$ preserves that product and tracing back to $E$ proves the assertion.

A pure state within $o(1)$ trace distance of a product has largest squared Schmidt coefficient $1-o(1)$, by testing its own projection and using convex combinations of product vectors. Undo $V_p,V_q$ within the arcs. Replacing $\phi$ by $\psi$ changes all marginals by $o(1)$. This gives the required estimate uniformly in $a$. The contradiction proves the asserted positive fidelity gap by subsequence selection. For example $c=1/20000$ suffices. No numerical value of $\epsilon$ is claimed.

## 4. Dynamics and sector data

The gap also applies asymptotically, with a smaller constant, to bounded-time evolution with bounded-body interactions satisfying
$\sup_{t,i}\sum_{X\ni i,\ {\rm diam}(X)=s}\|h_X(t)\|\le C(1+s)^{-\alpha}$ for $\alpha>2$ on the ring. It suffices to approximate the unitary to $o(1)$ operator norm by a circuit of radius $o(L)$. Here are details.

Truncate at $R=\lfloor L^\gamma\rfloor$, $1/(\alpha-1)<\gamma<1$. Duhamel costs $O(LR^{1-\alpha})$. For the truncated interaction let $K=\sup_{i,t}\sum_{X\ni i}|X|\|h_X(t)\|$, uniformly finite. An evolved operator supported on $X$ can be replaced by its normalized partial trace onto the $w$-neighborhood with error at most
$$
 2\|O\||X|\exp(2eK|t|-w/R).
$$
Indeed average over all unitaries outside the neighborhood and bound the commutator by the iterated chain of intersecting terms. For a fixed outside unitary the supremum normalized commutator on a set $Y$ is bounded by its initial value plus the time integral of $2\sum_{Z\cap Y\ne\emptyset}\|h_Z\|$ times the respective normalized bounds on $Z$. This follows from the Jacobi identity after removing the homogeneous commutator by unitary evolution. A chain reaching outside needs $nR\ge w$, and at depth $n$ the norm sum is bounded by $|X|K^n$ by summing the next intersection site. The ordered integrals give $|t|^n/n!$ and inserting $e^{n-w/R}$ proves the estimate.

Divide into arcs of sizes between $6w$ and $12w$, $w=\lceil R\log^2 L\rceil$. Remove cross-arc terms and evolve within arcs. In the interaction picture each removed term is evolved by this within-arc dynamics. Localize it by the estimate to a collar of width $w+2R$ on each side of its link. All collars are disjoint and Duhamel costs $O(L e^{-w/R})$ up to fixed constants. This gives two layers of radius $O(w)$. The same proof covers uniformly almost-local interactions of unbounded body order if $K<\infty$ and the discarded norm is $o(1)$, in particular for uniform superpolynomial tails since $|X|\le 2\,{\rm diam}(X)+1$.

Retain the finite-ring state, its translation character $z_L$, exact total charge $Q_L$ if present, and the bulk state and action on the quasi-local algebra when taking a compatible limit. With identical integer on-site charge operators, the on-site twist
$W=\exp[(2\pi i/L)\sum_x xq_x]$
changes the character to $z_L e^{-2\pi i Q_L/L}$. Either the original or twisted character is nontrivial at fractional filling. On-site gates preserve the preparation class, so the same fidelity gap holds. These tests require no symmetry of the disentangler. The retained finite data cannot in general be inferred from the weak bulk limit of a single delocalized excitation.

For the bulk component use the existing split-state condition of #3005 and [Liu, Yi and Zou, §IV and Lemma V.1, Theorems V.2 and VI.2](https://arxiv.org/pdf/2510.06555) under their action and convergence hypotheses. Specifically require an invariant pure split bulk state for the almost-local preparation test. In a type-I half-chain factor the local sector action is spatial. Its implementing (anti)unitaries multiply up to the half-chain defect unitary and a scalar two-cochain, by irreducibility. Associativity says the defect three-cocycle is the twisted coboundary of that cochain, with conjugation by antiunitary elements. One first compensates nonzero GNVW flow by the inverse shift action on the auxiliary product chain as in the cited construction. Thus the anomaly must vanish. This bulk implication, including its applicability to almost-local evolution, is a cited theorem, with no extension of its hypotheses claimed here. Together the split and ring tests are necessary conditions. No sufficiency classification or inference of a thermodynamic anomaly from finite characters is claimed.

Run `python -I -B -X utf8 check.py` for [exact arithmetic checks](output.txt) of a controlled-phase fusion example, the wrap step of the stability lemma and small-momentum amplification. They illustrate separate ingredients of the proof.
