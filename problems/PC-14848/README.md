# Bare three-state thermal tuning and the one-sided bulk pressure amplitude

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14848](https://openrsi.foundation/openrsi-physics/commons/p/PC-014848/). Related submissions include [#10460](https://github.com/OpenRSI-Foundation/physics-commons/issues/10460), [#16762](https://github.com/OpenRSI-Foundation/physics-commons/issues/16762).

I give a **conditional equivalence** for the bare perturbation in the question. It identifies its missing normalization from a bulk pressure, in either temperature direction. The main step compares a thermodynamic limit taken **first** with a continuum large-box limit. All pressures below use natural logarithms per lattice **site**.

## Assumptions and conclusion

Write $q=3$, $p_c=\sqrt3/(1+\sqrt3)$ and $h=\log(p/(1-p))=\log(e^\beta-1)$. Let $P(h)$ be the infinite-volume log partition function per site with weights $e^{h|\omega|}q^{k(\omega)}$ and set
$$
 \Phi(z)=P(h_c+z)-P(h_c)-2\rho z
$$
where $\rho$ is the critical full-plane mean of one bond. We use the usual thermodynamic limit over growing squares. Changing boundary wiring alters the log partition function by at most the number of boundary vertices times $\log q$.

I assume Jacob Damböck's full three-state hypotheses and results for [PC-14850, #10460](https://github.com/OpenRSI-Foundation/physics-commons/issues/10460), including the [critical inputs, §4](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/critical.md), [energy convergence](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/energy.md) and [thermal tilts](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/tilt.md). In particular I assume critical crossing convergence in the required geometries, not just subsequential convergence. For related exponent work see [Liu, Wu and Zhuang](https://arxiv.org/abs/2502.09950) and [Pei](https://hexagonmath.org/pdf/2612.07482v1). An exponent with an $o(1)$ error alone cannot give an amplitude.

Let $\Delta(n)$ be the critical wired-minus-free central bond mean on the radius-$n$ square and $c_n=n^2\Delta(n)$. Thus $c_n$ varies regularly with index $6/5$. For the limiting critical full-plane energy $\mathcal E$ in the normalization $(2c_n)^{-1}$ per centered bond, set
$$
 P_*=\sup_{R>0} R^{-2}\log\mathbb E\exp\{\mathcal E(1_{[0,R]^2})\}.
$$
Then $0<P_*<\infty$, and for every real $t$,
$$
 \lim_{n\to\infty} n^2\Phi(t/(2c_n))=P_* |t|^{5/3}. \tag{1}
$$

In particular for any fixed $\lambda\ne0$ the requested **full-sequence noncritical absolutely continuous** free-square crossing limit exists if and only if, for one sign $\sigma=\pm1$,
$$
 H=\lim_{z\downarrow0} \Phi(\sigma z)/z^{5/3}\quad\text{exists in }(0,\infty). \tag{2}
$$
The other sign then has the identical limit. The crossing law is the critical free-square law tilted by the recovered centered total energy of the free square with parameter
$$
 t_*=\frac{\lambda}{p_c}(H/P_*)^{3/5}.
$$
I do not establish (2). This gives a thermodynamic criterion for the remaining amplitude problem.

## Comparison with the plane

I use the pressure and collar arguments of [my earlier energy note, #16762](https://github.com/fykuang02/open-problem/blob/19c9e78303d3227cba62f600f085d94794e35a64/problems/PC-14850/README.md). The ingredients needed for the change in order of limits are detailed here.

Use lattice squares with bond midpoints in half-open cells, and put
$X_n(B)=(2c_n)^{-1}\sum_{e\in B}(\omega_e-\rho)$ under the infinite critical plane law. For $R$ fixed and $B$ of side $\lfloor Rn\rfloor$, the hypotheses give
$$
 \log\mathbb E e^{uX_n(B)}\ \longrightarrow\
 F_u(R)=\log\mathbb E e^{u\mathcal E(1_{[0,R]^2})}.
$$
This includes square indicators by the covariance approximation in the earlier note and uniform exponential integrability. For fixed $u$ and any finite set $B$ of bonds,
$$
 0\le\log\mathbb E e^{uX_n(B)}\le C_u |B|/n^2. \tag{3}
$$
Here $|B|$ counts bonds. To see the uniformity in diameter, use the local estimate in §1 of Damböck's tilt argument. During interpolation the tilt changes each log odds by at most $|u|/(2c_n)$. Condition outside a square of radius $\lfloor a_u n\rfloor$ around a bond, with $a_u>0$ sufficiently small to stay within all homogeneous comparison characteristic lengths. By monotonicity between free and wired and the two extreme homogeneous parameters, the change in bond mean is $O_u(\Delta(n))$. This uses the boundary mixing and homogeneous covariance sum estimates there, based on [Duminil-Copin and Manolescu](https://arxiv.org/abs/2011.15090). Integrate the centered log-moment derivative to get (3). Jensen gives the lower bound.

Positive association gives $F_u(R)\ge\lfloor R/r\rfloor^2F_u(r)$ for $0<r\le R$ by packing squares and using Jensen on the remainder, also for negative $u$. The critical plane has sign symmetry of the centered continuum energy by lattice duality. A translation of the dual lattice by half a mesh is immaterial. Rescaling the mesh gives the dilation exponent $6/5$ by regular variation. Thus
$$
 \lim_{R\to\infty}F_u(R)/R^2=P_* |u|^{5/3}.
$$
Indeed the packing inequality identifies the limit with the supremum for $u=1$, bounded by (3), and the unit-square variance is positive under the energy hypotheses. For other $u$ use $F_u(R)=F_1(R|u|^{5/6})$ for $u\ne0$.

At fixed $n$, let $M$ tend to infinity in lattice squares $B_M$ of side $M$. Then
$$
 \Phi(t/(2c_n))=\lim_{M\to\infty} M^{-2}\log\mathbb E\exp\{t X_n(B_M)\}.
$$
Indeed conditioning on the exterior changes the partition-function ratio from the free one by at most $e^{O(M)}$ in either direction. The boundary convention on midpoint bonds also has only linear cost. Packing disjoint squares of side $\lfloor Rn\rfloor$ as above now gives the lower bound $F_t(R)/R^2$ on the liminf in (1).

For the upper bound take an integer $R\ge10$ and tile by cells of side $(R+4)n$, retaining central squares of side $Rn$. Incomplete cells go into a gap set with the collars. Its bond density is at most $C/R+o_M(1)$, uniformly in the large-box limit at fixed $n,R$.

The critical law inside each retained square conditional on exterior data beyond its cell has density at most $e^{C R}$ relative to the critical plane marginal, uniformly for large $n$. Here is the quantitative dependence. It suffices to compare wired to free boundary on a concentric square enlarged by $n$ on each side. Their likelihood ratio on interior bonds is increasing, by the boundary cluster-merger formula and positive association after conditioning on the interior. Hence its maximum occurs on all-open interior. Even conditioned on this event, a dual circuit in the collar has probability at least $e^{-CR}$ under wired boundary. Cover an intermediate frame by $O(R)$ overlapping rectangles of bounded aspect with buffers of width comparable to $n$. Require dual long crossings joined through dual transverse crossings of the overlaps. Critical crossing estimates with arbitrary exterior wiring give a uniform lower bound on each event, and positive association bounds their intersection from below. Exploring from outside up to the outermost dual circuit leaves free boundary inside. Its probability of all-open interior is at most that under free boundary on the larger square. This bounds the maximum ratio. At all-closed use a primal circuit under free boundary to bound the reciprocal ratio. Intermediate wirings are bounded at both extremes by monotonicity of their densities relative to free and stochastic ordering on the two extreme events. Mixing over wirings costs at most a further factor in the exponent. This proves the claimed bound. It uses the same critical collar inputs as the earlier note.

Apply Hölder with conjugate $a,b>1$ to the retained squares and the gap. Iterate the density bound for the retained product at tilt $at$, since all other retained squares lie outside each cell. Use (3) on the gap at $bt$. After $M\to\infty$ and then $n\to\infty$,
$$
 \limsup_n n^2\Phi(t/(2c_n))
 \le \frac{F_{at}(R)+CR}{a(R+4)^2}+\frac{C_{bt}}{bR}.
$$
First let $R\to\infty$ and then $a\downarrow1$. This proves (1) without assuming uniform continuum convergence on growing boxes.

## Translating the amplitude

Write $A_n=n^{4/5}\Delta(n)$. At $z_n=1/(2c_n)$, (1) gives
$$
 \Phi(\pm z_n)/z_n^{5/3}=(P_*+o(1))(2A_n)^{5/3}.
$$
Hence (2) forces $A_n\to (H/P_*)^{3/5}/2$. Conversely a positive finite limit of $A_n$ gives (2) along the mesh $z_n$ on both sides. It extends to every $z\downarrow0$ since $z_{n+1}/z_n\to1$, $z_n\to0$, and $\Phi(\pm z)$ is convex and nondecreasing for $z\ge0$ by the centered log-moment formula. Bracket by successive terms at a first downcrossing.

Finally Damböck's tilt result gives effective parameter $(2\lambda/p_c)A_n(1+o(1))$. Finite values give distinct equivalent laws, zero gives the critical law, and divergence yields the singular extreme in the appropriate direction. This proves the equivalence and formula claimed above.

## Reproduction

Run **python -B -X utf8 check.py** from this directory with the Python 3 standard library. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
