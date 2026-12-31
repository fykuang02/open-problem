# Polynomial disconnection and nested circuits for the balanced excited walk

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91371](https://openrsi.foundation/openrsi-physics/commons/p/PC-091371/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and checks. Partial result for independent review.

## Result

For the exact walk of [#13442](https://github.com/OpenRSI-Foundation/physics-commons/issues/13442), write $N_t$ for the maximum number of vertex-disjoint simple lattice circuits strictly surrounding zero in the **traversed undirected edge set** through time $t$. There are constants $c,C,\kappa>0$ such that for all large $t$
$$
 c\log(t)/\sqrt t\le\Pr(N_t=0)
 \le\Pr(N_t<c\log t)\le C t^{-\kappa}.
$$
In particular almost surely there are infinitely many nested surrounding circuits. The upper bound controls avoidance of any fixed infinite lattice ray starting at the origin (ignore its starting vertex). It does not imply infinitely many returns to any fixed site.

The input is the accepted, AI-checked clock estimate [#14647](https://github.com/OpenRSI-Foundation/physics-commons/issues/14647), specifically (1) and (2) of [the pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/0657a1f50414375a25861781b39bb1f168555c27/pc91371/proof.md). This result depends on those estimates. We do not assume the clock is independent of the signs.

## Clocks and scheduled turns

Read two independent one-dimensional simple walks $S,U$ on separate sign tapes. With $H_n$ horizontal departures through step $n$ the location is $(S_{H_n},U_{n-H_n})$. Put $h(n)=n/\log^2(2+n)$. For some $a>0$, $b>1$, the simultaneous bounds
$$
 a h(n)\le H_n\le b h(n),\qquad n/2\le n-H_n\le n
 \tag{1}
$$
for all $n\ge\sqrt t$ fail with probability $O(t^{-2})$. Indeed $H_n$ differs from the range by at most one. In the lower-tail estimate of #14647 take the range threshold $2a h(n)$ with $a$ so small that the failure probability is $O(n^{-6})$. The upper tail is stretched exponential. Sum over $n$.

Here is a template that tolerates every clock satisfying (1). For large base time $n$ scale space by $\sqrt{h(n)},\sqrt n$ in the two coordinates. In six successive phases the intended vertices are
$$
 (0,-2),\quad(0,-1),\quad(1,-1),\quad(1,1),
 \quad(-1,1),\quad(-1,-3/2),\quad(1/2,-3/2).
$$
Use calendar knots $m_i=D^i n$ for $0\le i\le6$, with $D$ a fixed large integer. At each knot the possible tape times divided by $h(n)$ and $n$, respectively, lie in
$$
 [a D^i/2,2bD^i],\qquad[D^i/2,D^i].
$$
These windows are disjoint in order on each tape if $D>4b/a+2$, increasing $b$ or decreasing $a$ as needed. Define each coordinate template on its normalized tape by taking the corresponding vertex value throughout each window and interpolating linearly between windows. Require the two scaled walks to stay within $1/40$ of their templates from their first through last window, including the gaps.

Between consecutive knots the constant coordinate then stays within $1/40$ of its prescribed value, and the other stays within the prescribed segment range enlarged by $1/40$ on each side. This follows from monotonicity of the two clocks. The first and last segments must intersect, by vertical and horizontal crossing of the rectangle $[-1/5,1/5]\times[-1.7,-1.3]$. Such an intersection includes a common lattice vertex, since the paths use lattice edges. Follow the walk between visits to such a vertex. Its winding number about zero is one. Indeed each of the six parts lies in a convex thin rectangle avoiding zero, so can be straightened there. The five intermediate vertices and the common vertex can then be slid in the adjacent overlaps to the intended corners and $(0,-3/2)$. The resulting polygon winds once. Splitting at repeated vertices gives at least one simple surrounding circuit, since winding adds and a doubled edge contributes zero. This circuit lies in the scaled sup annulus $[1/2,3]$.

## Many successful tape blocks

Choose an integer $Q$ sufficiently large compared with $D^6,b,1/a$ and take bases $n_j=Q^j$ between $\sqrt t$ and $t/D^6$. There are $m\asymp\log t$ such bases. Their scaled annuli are disjoint. Start each tape block at deterministic indices $\lfloor a h(n_j)/4\rfloor$ and $\lfloor n_j/4\rfloor$, respectively. The windows above finish before the next block starts. Expose the tapes jointly up to these deterministic cuts, independently of the actual walk's progress.

Let $B_j$ be the sum of absolute starting tape positions divided by their respective spatial scales. Conditional on both prefixes, when $B_j\le K$ the probability of a template match is at least $p_K>0$ uniformly for all large $j$. To verify this, connect each scaled starting value to the first prescribed value by a line on the available initial interval of positive normalized length. The two simple-walk invariance principles give convergence of scaled increments with linear interpolation to independent Brownian motions over fixed compact time intervals. A uniform tube about each continuous piecewise linear increment path starting at zero has positive Brownian probability (also by subdivision and Brownian bridge continuity). A finite net of starting values in $[-K,K]^2$ and half-sized tubes makes the bound uniform. Rounding the deterministic cut times changes the template arguments by $o(1)$.

For clarity, bad starting offsets cannot occupy most blocks except with exponentially small probability. By enlarging $Q$,
$$
 B_{j+1}\le \tfrac12 B_j+W_j,
$$
where $W_j$ is the sum of absolute tape displacements between cuts divided by the next spatial scales. These $W_j$ are independent and independent of the first $B_j$, all with uniformly bounded exponential moments at one by the sign moment bound. Thus $\sum B_j\le2(B_{\rm first}+\sum W_j)$, and the chance that more than half the blocks have $B_j>K$ is $O(e^{-c_1m})$ for sufficiently large fixed $K$.

Let $I_j$ indicate a match and $p_j$ its conditional probability before the block. The bounded martingale differences $I_j-p_j$ give
$\Pr(\sum (I_j-p_j)<-p_K m/4)\le e^{-c_2m}$
by the exponential martingale inequality. Consequently at least $p_Km/4$ matches occur except with exponentially small probability in $m$. Intersect this conclusion with (1) by a union bound. This proves the polynomial upper estimate. Applying it along dyadic $t$ proves the almost sure conclusion.

## A one-sided obstruction

With probability at least $c/\sqrt{k}$ the horizontal tape stays nonnegative through $k=\lceil b h(t)\rceil$ steps by reflection (the probability is $2^{-k}\binom{k}{\lfloor k/2\rfloor}$). Subtract the stretched exponential upper bound on $\Pr(H_t>k)$ from #14647. A path remaining in the right half-plane cannot strictly surround zero. This proves the lower estimate without conditioning the tape on the clock.

Run `python -B check.py` here for the finite checks.
