# Long positive plateaux and the local defect process in the three-dimensional swap model

Partial result for [Ma's PC-90835](https://github.com/OpenRSI-Foundation/physics-commons/issues/6878). Use the infinite cubic lattice with two spins per site, continuous-time heat baths of rate one, exact fields from the problem, and both species initially plus. Write $r=K/J$.

**Theorem.** Uniformly for $0<r\le1$ as $J\to\infty$, put
$$
 H=\exp\left(\frac{16J-300}{r^2}-4J\right),\quad
 b_A=(1+e^{12J+2K})^{-1},\qquad b_B=(1+e^{12J-2K})^{-1}.
$$
For $\alpha=A,B$ and $0\le t\le H$,
$$
 1-M_\alpha(t)=2(1-e^{-t})[b_\alpha+O(e^{-15J})]. \tag{1}
$$
Thus the frequency of minus spins in the two populations is determined to small **relative** error throughout the plateau. The ratio of their respective minus probabilities (B over A) is $e^{4K}(1+O(e^{-J}))$ for $0<t\le H$. The constant 300 is deliberately loose.

There is also a path statement. For any deterministic time window of length $\ell$ inside $[0,H]$, at any finite list of $m$ distinct site-species labels, the point processes of updates writing minus can be coupled to independent Poisson processes of the corresponding rates $b_\alpha$ with joint failure probability at most $C m\ell e^{-15J}$. The total variation error for the actual spin trajectories compared to independent rate-one refresh chains from plus, run from time zero and observed just in this window, is at most $C m(1+\ell)e^{-15J}$. In particular on $r\le9/10$ a fixed finite list admits observation windows of length $C_0/b_A$ for any fixed $C_0$ and large $J$, with vanishing joint error. The estimates concern a deterministic window at a time. They give no such approximation on the entire plateau when $H$ is much larger than $e^{15J}$.

[The nonreciprocal Ising model](https://arxiv.org/abs/2311.05471) and [its dynamical phase diagram](https://arxiv.org/abs/2409.07481) motivate the problem. [Bai, #7274, Theorem 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/7274) gives $M_\alpha\ge1/2$ up to $e^{(6J-K)/2}/40$ below the single-flip threshold, using a first-error bound. Here we allow many errors and suppress large interfaces. The plateau exponent grows as $J/r^2$ for weak relative nonreciprocity, uniformly even when $r$ goes to zero with $J$. This extends the time bound on a smaller parameter range and resolves the leading early defects. The fixed-field scalar nucleation problem has much more precise results, notably [Cerf and Manzo](https://arxiv.org/abs/1102.1741) for Metropolis rates. Our contour bound is elementary, accommodates the heat-bath rates, and does not require transferring a fixed-field asymptotic to a varying field. We obtain no upper estimate on the time of a macroscopic transition.

## 1. A scalar comparison with a stationary restricted law

For each species separately, use common clocks and uniforms to compare from below with a scalar ferromagnetic heat bath with field
$$
 J\sum_{y\sim x}\eta_y-K.
$$
That is, the scalar configuration starts from plus and remains $\le$ the corresponding species. The interaction with the other species is always at least $-K$, and the scalar rule is increasing. We do not need attractiveness of the coupled species.

Work first in the cube $[-R,R]^3$, with exterior plus spins. For the scalar bath the reversible weights are proportional to
$$
 \exp\left(J\sum_{\{x,y\}}\eta_x\eta_y-K\sum_x\eta_x\right),
$$
counting edges touching the cube once. Extend the configuration by exterior plus spins. Place a dual plaquette across each disagreeing edge. A contour is a connected component of plaquettes joined by sharing an edge, including contacts with four incident plaquettes. Let its area $s$ be its number of plaquettes.

For clarity, each individual contour is the complete edge boundary in dual representation of a unique finite vertex set $V$. Around every primal elementary square the total disagreement count is even, and all those plaquettes belong to one component if present. Thus the parity of crossings of the chosen component along a path in the primal lattice from infinity is well defined, since elementary squares generate finite cycles. The odd vertices form $V$. Exterior vertices are connected in the exterior and hence have parity zero. The set lies within the cube. Projecting onto the three coordinate planes shows
$$
 s\ge 6 |V|^{2/3}, \tag{2}
$$
by two boundary edges per nonempty column and the Loomis–Whitney inequality. Toggling spins in $V$ removes exactly the chosen contour, preserving every other one. This works also with nested contours.

Condition the scalar Gibbs distribution on every contour having area at most
$$
 S=96/r^2.
$$
Reject updates leaving that set. The conditioned law is invariant by detailed balance. Denote it by $\nu$. For any specified collection of distinct contours of permitted sizes $s_i$ the probability under $\nu$ of their simultaneous presence is at most
$$
 \exp\left[-2J\sum_i F(s_i)\right],\qquad
 F(s)=s-r(s/6)^{3/2}. \tag{3}
$$
Erase all those contours by the corresponding fixed toggles. This is injective and stays in the allowed set. Each erased face gains $2J$ in log weight and the possible field loss is at most $2K\sum_i |V_i|$. Equation (2) proves (3). On $[0,S]$, $F$ increases, is concave and satisfies $F(s)\ge s/3$, with $F(S)=32/r^2$.

## 2. Bounding the rate of attempts to cross the cutoff

A single flip toggles six faces. Any contour that would exceed $S$ is made from added faces and pieces of old contours incident to the toggled star. Include all old contours having a face in that star or sharing an edge with it. Their total area $s$ must exceed $S-6$. This argument includes mergers, punctures and the opening of cavities. No bound on a jump of enclosed volume is needed.

For $s\le S$, subadditivity on this interval gives $\sum_i F(s_i)\ge F(s)$. For $s\ge S$, use $\sum_i F(s_i)\ge s/3$. In particular the cost for $S-6<s\le S$ is at least
$$
 F(S-6)\ge 32/r^2-1/10.
$$
Indeed $F'(S)=0$ and $|F''|\le1/180$ on $[S-6,S]$ for $r\le1$.

Each plaquette has at most twelve neighbors, so the number of connected sets of size $a$ rooted at a specified face is at most $12^{2a}$ by a doubled tree tour. There are at most 78 roots around the star. Summing over compositions of $s$, the number of possible collections is at most $(2\cdot78\cdot12^2)^s\le e^{11s}$. For $s>S$ sum the geometric tail with exponent $11-2J/3$ and for $S-6<s\le S$ there are at most seven terms. It follows that under $\nu$ the probability a flip at any given site could violate the cutoff is at most
$$
 C \exp\left[11 S-64J/r^2+J/5\right] \tag{4}
$$
for all sufficiently large $J$, uniformly in $r$.

Take $R=\lceil100H\rceil$. Run the stationary restricted bath and compare to the plus-start scalar bath with common randomness. Until the first rejected update the plus-start scalar bath dominates it. By stationarity, rate-one clocks and (4), the probability of any rejection by $H$ is at most
$$
 C H^4 \exp[11S-64J/r^2+J/5]
 = C\exp[-144/r^2-79J/5].
$$
The effect of exterior spins on a fixed neighborhood of the origin up to the observation time is negligible. For the scalar comparison one can work directly in infinite volume and use the cube only for the scalar bath. A discrepancy reaching that neighborhood requires at least $R-2$ ordered clock rings along a nearest-neighbor path before $H$. Its probability is at most $C(6eH/(R-2))^{R-2}$ by a path count. In particular, for each fixed time up to $H$, the chance of any increasing event in the **minus** indicators of a species on that neighborhood is bounded by its $\nu$ probability plus $O(e^{-15J})$. Translation gives the same bound everywhere.

## 3. Sparse local errors and the two actual rates

For a specified minus spin, at least one contour encloses its vertex. For two distinct specified minus spins, choose one enclosing contour for each, retaining only one copy if identical. The sum of the selected areas is at least 6 in the single case and 10 in the pair case, by (2) and integrality. There are at most $e^{11s}$ choices for total area $s$. In fact each selected contour can be rooted where a positive coordinate ray from its vertex first exits its finite set $V$, in at most $|V|\le(a/6)^{3/2}\le2^a$ ways for area $a$. The same tour bound and a composition count suffice.

For total $s$ between the respective minimum and 30, use $F(6)=6-r$ and $F(10)\ge10-(10/6)^{3/2}>31/4$ with monotonicity and subadditivity. For $s>30$ sum the geometric bound from $F(a)\ge a/3$. Thus the actual process satisfies, for either species,
$$
 \Pr(\sigma_x^\alpha=-1)\le C e^{-10J},\qquad
 \Pr(\sigma_x^\alpha=\sigma_y^\alpha=-1)\le C e^{-15J}
$$
at the times under consideration and for any distinct sites in the fixed neighborhood.

Write $q_\alpha$ for the conditional probability of writing minus on the next clock mark at the origin. If its same-species neighbors and its on-site partner are all plus then $q_\alpha=b_\alpha$. If only the partner is minus the absolute difference is at most $e^{-10J}$ and the partner is minus with probability $O(e^{-10J})$. With exactly one minus neighbor, irrespective of the partner, the field is at least $4J-K\ge3J$, so the difference is at most $e^{-6J}$ on an event of probability $O(e^{-10J})$. Two or more minus neighbors cost $O(e^{-15J})$. Consequently
$$
 \mathbb E |q_\alpha-b_\alpha|\le C e^{-15J}.
$$
Integrating the rate-one refresh equation for the minus probability, with initial value zero, proves (1).

Finally, mark the very same clocks for independent reference refresh chains by using the fixed thresholds $b_\alpha$ instead of the current ones. Their minus marks form independent thinned Poisson processes. The expected number of mismatched writes inside the window is at most $C m\ell e^{-15J}$ by the compensator formula. At the start of the window each label has mismatch probability at most $C e^{-15J}$ by the rate-one refresh equation for mismatches, since they start matched. This proves both path comparisons.

The estimates do not control the late-time limit at any fixed couplings, persistent oscillations, or the possible existence of stationary states with nonzero mean.

Run `python -B -I -X utf8 check.py` with the standard library. The [finite checks](check.py) cover constants, contour erasure and local area changes, including cavities and mergers. [Output](check_output.txt) · [Work log](log.md).
