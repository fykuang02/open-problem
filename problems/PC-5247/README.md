# Fractional wall motion with proved landing in a reciprocal lossy Kerr pump

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-5247](https://openrsi.foundation/openrsi-physics/commons/p/PC-005247/). Related threads include [#7404](https://github.com/OpenRSI-Foundation/physics-commons/issues/7404).

[Yixiong Chen (Schuture), #7404](https://github.com/Schuture/physics-commons-solutions/blob/1fb9ac14e49d582a5f3788d37978edd6e7d631b6/swarm/PC-005247/solution.md) counts wall translations given the accessible graph, with fold landing and locality assumptions. Here is a class where the **field equations themselves** determine every edge and where the symbolic cycle lifts to an attracting translating solution at finite speed. I use the normalization in that note. This is a different drive from its sinusoidal AAH protocol. For context on instability-based transport see [Bestler and Zilberberg](https://arxiv.org/abs/2508.12101).

## Pump and result

Use a bi-infinite lattice of complex fields. Set $F=5/2$ and
$$
 \dot z_i=-(1+i\delta_i)z_i+i|z_i|^2z_i+F
 -i\sum_{k=i\pm1}j_{ik}z_k,\qquad j_{ik}=j_{ki}\ge0.
$$
The minus sign is important. At rest all couplings vanish, $\delta_i=4$, and we label the small and large attracting equilibria by 0 and 1. Prepare the rest equilibrium with label 1 for $i\le k$ and 0 elsewhere.

Take $q\ge 3$, and order the residues mod $q$ arbitrarily. In a pulse addressed to residue $r$, turn on only the disjoint bonds $(i-1,i)$ with $i\equiv r$, ramping from 0 to $j>0$. At fixed coupling sweep only the right endpoints from detuning 4 down to $13/4$. Hold there, reverse the sweep, then turn off the bonds. Use a rest interval after each pulse and before the first. All ramps can be smooth monotone with flat ends. Take positive fixed durations in scaled time for each piece, choosing sufficiently long final rests as specified below, then stretch by a common $T$. Repeat the $q$ pulses in the same order. Write $a_r$ for the rank of pulse $r$ and
$$
 m=\#\{r\bmod q:a_{r+1}<a_r\}.
$$

For every sufficiently small fixed $j>0$ and then every sufficiently large finite $T$, there is a locally attracting wall returning after $m$ pump periods translated one cell to the right. A prepared step approaches such an orbit after allowing its stroboscopic wall phase to settle. The **mean displacement is $1/m$ cells per period**, with minimal return period $m$ modulo whole cells. Taking ranks $m,m-1,\ldots,1,m+1,\ldots,q$ realizes every $1\le m\le q-1$. At each such fixed $j,T$, small bounded drive errors preserve the wall label velocity indefinitely. Without translation symmetry this need not give exact shape return.

## A single pulse

Use $c$ for the left site and $z$ for the right. All fields stay in a fixed disk by the upper radial derivative bound $-|z_i|+F+j\max_k|z_k|$ on the disjoint pairs. In the uncoupled problem equilibrium intensity $I$ solves
$$
 f_\delta(I)=I[1+(\delta-I)^2]=F^2,
 \quad z=F/(1+i(\delta-I)).
$$
The Jacobian has trace $-2$ and determinant $f'_\delta(I)$. At $\delta=4$ the three roots lie in $(0,1),(2,4),(4,5)$, with the extremes stable. Thus the control has negative imaginary part in state 0 and positive in state 1. It stays in a small neighborhood of that state throughout the pulse. Indeed a quadratic Lyapunov norm for its uncoupled linearization has strictly negative derivative on a small fixed sphere for $j$ sufficiently small since the drive perturbation is bounded by $j$ times the disk radius.

On $[13/4,4]$ the high target has no fold. The low fold is exactly at the bottom where the roots are $5/4$ (double) and 4. One check is to follow the local maximum and minimum of $f_\delta$ at $I=(2\delta\mp\sqrt{\delta^2-3})/3$. Both extrema increase with detuning since $I<\delta$, and the minimum at 4 is less than $F^2$.

Near the double root eliminate the stationary control by its invertible Jacobian, giving $c=c_*+O(j)$ in smooth norms on a bounded target neighborhood. The effective drive $F-ijc$ has squared modulus $F^2+2Fj\,\mathrm{Im}\,c_*+O(j^2)$. More explicitly for given $I$ solve $z=(F-ijc(z))/(1+i(\delta-I))$ by the implicit function theorem and impose its squared norm. Since $\partial_\delta f=5$ at the fold and $f''\ne 0$, the perturbed low fold is
$$
 \delta_f=13/4+j\,\mathrm{Im}\,c_*+O(j^2).
$$
This is a simple saddle-node since one Jacobian eigenvalue is zero, the other three are stable there at $j=0$, and the scalar reduction has nonzero parameter and quadratic derivatives. Stability on the outer branches follows by continuity away from it and the simple real eigenvalue near it.

Thus with control 0 the low branch persists throughout, while the high branch persists for either control. At fixed small $j$ each such branch can be followed uniformly slowly on its respective ramps. For clarity, the smooth family of stable Jacobians $L$ admits positive matrices satisfying $L^\top P+PL=-I$ (negative identity). The derivative of the squared error in this metric is bounded by $-c|e|^2+C|e|^3+O((|e|+|e|^2)/T)$. This gives tracking within $O(T^{-1})$ after decay of a small initial error. An initial decoupled rest allows entry into any required tracking neighborhood.

## Landing with control 1

The missing case is a low target whose branch disappears on the downward sweep. I show that the bottom hold alone sends **all bounded initial targets in the disk** to the attracting high neighborhood in uniformly bounded time for each sufficiently small $j$.

Use a small closed trapping ellipsoid around the high-high equilibrium at the hold, chosen fixed around its $j=0$ location with strict inward pointing boundary and uniform local contraction for small $j$. At $j=0$ a complete trajectory staying inside the control neighborhood must have constant control, by the local exponential estimate run from arbitrarily early times. A complete bounded target trajectory avoiding the interior of the high trap must then be constant at $z_0=1/2-i$. Indeed both limit sets exclude the high equilibrium. The planar Poincaré–Bendixson alternatives leave only the saddle-node, a periodic orbit, or a connection back to the saddle-node. The last two enclose an area and are excluded by divergence $-2$ and Green's formula (excise a shrinking disk at the node). If both limits are the node a nonconstant trajectory would itself give the prohibited connection.

Consequently, for small $j$, any complete trapped-in-the-disk trajectory avoiding the high trap must remain arbitrarily near the node in its target coordinate. Otherwise shift a violating time to zero and pass along $j\to0$ to a complete limiting orbit by compactness on every finite interval. But at the bottom, writing $z=1/2+u+i(-1+v)$, the exact first equation is
$$
 \dot u=u^2-uv+3v^2-(u^2+v^2)v+j\,\mathrm{Im}\,c .
$$
This is at least a positive constant times $j$ in that neighborhood. No such complete orbit exists. For each fixed small $j$, failure of a uniform hitting time would again produce a complete avoiding trajectory by shifting increasingly long avoiding segments to their middle. The remaining hold gives convergence to the high equilibrium to any needed accuracy. Upward tracking and turn-off now apply. This argument does not assume that static stability alone predicts the landing.

## Infinite iteration

In fixed small closed label balls about the two uncoupled equilibria, the pulse including rests maps strictly inside the balls prescribed by
$$
 (b_{i-1},b_i)\longmapsto (b_{i-1},\, b_i\vee b_{i-1}).
$$
The ball radii may be chosen first, using the initial rest for contraction. The map can also be made a strict contraction within each product of prescribed input balls. To see this without a fold derivative estimate, first fix a finite stretch giving strict landing, bound the derivative through the active part by $\exp(C T)$ on the compact disk, and choose the final rest long enough for its uniform exponential contraction to dominate. Equivalently fix the ratio of final rest to active duration larger than the ratio of the derivative growth bound to the local contraction rate. This works for all sufficiently large stretches. Here the fixed scaled reset lengths in the statement are understood to be so chosen. Disjoint pairs give the very same estimates in the supremum norm on the infinite chain.

The step advances exactly when its first zero is addressed. After a first period it stops precisely at a descent of the cyclic ranks, then goes from one descent to the next per period. There are $m$ such stops per cell. On each settled label product the $m$-period map followed by translation back one cell is a contraction into itself on a complete metric space. Translation equivariance gives the claimed relative periodic orbit. Different earlier stop residues rule out any smaller return modulo cells.

Finally each landing has a uniform strict margin to the label boundary. For fixed finite durations, small perturbations of the vector field on the bounded domain, uniform in space and period, perturb endpoints by at most the integrated forcing error times a finite Grönwall factor, also for weak couplings between dimers with uniformly small row sums. Enlarge the bounding disk a little if necessary. The same label rule therefore holds indefinitely by induction. This concerns step position read at rest, with no claim about the detailed phase inside each pulse.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with Python 3 and the standard library. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The check tests selected steps only.
