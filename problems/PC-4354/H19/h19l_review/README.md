# H19L · Local ground-state tests with position-dependent weights

This note audits the higher-order momentum argument of [Physics Commons #10485](https://github.com/OpenRSI-Foundation/physics-commons/issues/10485). The reference version is [44d1001, Sections 2, 3, 5 and 6](https://github.com/wwwbxy123/physics-commons-solutions/blob/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19/PROOF.md). We give a direct extension of its local ground-state step to arbitrary energy-density minimizing sequences and a scalar optimization that keeps all the local nodes. [Arithmetic details and checks](ARROWS.md) treat the fermionic contractions and the residual bound separately. The [local certificate](../h19local/README.md) gives a separate numerical verification for orders of at least 64.

## 1. Charge localization at near-minimal energy density

Set $V=L^2$, $U=8$, hopping one, $\rho=7/8$, and let $e(n)$ be the infinite-square minimum per site at mean density $n$. Use the open-box tiling argument of the H19 proof or Lemma 2.1 of the reference. For each fixed $\mu\in\partial e(\rho)$ this gives
$$
 K_L=H_L-\mu N,\qquad
 \min\operatorname{spec}(K_L)/V\longrightarrow e(\rho)-\mu\rho.
\tag{1}
$$
For example, uniform convergence of finite mean-density minima to $e$ allows minimization over $[0,2]$ after subtracting the linear term. This minimization is on the full Fock space. In the fixed-count approach, the convex envelope of the finite sector values gives the same grand minimum. The passage from even $N$ to balanced spins in Lemma 2.2 uses that the spin representation at even particle number has only integer-spin multiplets, each containing weight zero. One need only choose a multiplet in the full ground space.

Take any pure or mixed sequence with definite total number $N_L/V\to\rho$ and mean energy per site tending to $e(\rho)$. For nonzero torus momenta $q_L$ put $Z=V^{-1}\sum_x e^{iq_L\cdot x}n_x$ and pass to a subsequence with $\langle Z^\dagger Z\rangle\to W_*$. The real and imaginary parts commute. Since the mean of the phases is zero, $|Z|\le 1$ by centering $n_x$ at one.

Here is a packet selection argument that also works with a vanishing error in energy **per site**. Use the two-dimensional cosine partition of Lemma 2.3 at width $V^{-1/4}$. Each multiplier commutes with the total number and all onsite terms. On a directed hop the complex argument changes by at most $2/V$. There are at most eight nonzero differences of partition functions on a given hop, each $O(V^{-3/4})$. The quadratic partition identity thus changes the averaged total energy by at most $O(V^{-1/2})$ using $8V$ directed spin hops. The packets preserve the averaged value of $Z^\dagger Z$.

For each normalized packet the excess above $\min\operatorname{spec}(K_L)$ per site is nonnegative. Its average $a_L$ tends to zero by (1). The probability of an excess above $\sqrt{a_L}+V^{-1/4}$ tends to zero. Discarding those packets loses $o(1)$ in the averaged charge weight. One remaining packet $\sigma_L$ has charge weight at least $W_*-o(1)$. Its two charge coordinates have total variance $O(V^{-1/2})$ because of the packet width. For an appropriate phase $\alpha_L$ this proves
$$
 \operatorname{tr}(\sigma_L K_L)-\min\operatorname{spec}(K_L)=o(V),\qquad
 \operatorname{av}_x \cos(q_L\cdot x-\alpha_L)n_x^*
 =|\operatorname{tr}(\sigma_L Z)|\ge\sqrt{W_*}-o(1),
 \quad n_x^*=\operatorname{tr}(\sigma_L n_x).
\tag{2}
$$
Here and below $\operatorname{av}_x$ divides by $V$. The statements hold for any fixed supporting field, including an endpoint of a subgradient interval. The facts that $W_*=0$ is allowed and that the packet is generally inhomogeneous cause no problem.

The grand-canonical pinning approach of Lemma 2.4 also works for the original ground-state sequences. The supporting line there has slope $\mu_L$ in **density** coordinates, or $\mu_L/V$ against the integer count. Its two contact sectors may be widely separated. Only their weighted mean is prescribed. The commutator bound for fixed local words is uniform in translates because the pinning potential has coefficients bounded by one after removing its field strength. The unperturbed Hamiltonian with chemical potential has lattice symmetries, while the pinning potential need not share them. A lower bound tending to $\sqrt{W_*}$ in the packet step suffices, with no equality needed. The following direct proof avoids attaching the pinning field to (2).

## 2. A localized channel lemma

Write $\omega$ for expectation in any sequence obeying the first condition of (2). Fix a bounded finite-support polynomial $B$ of definite fermionic parity, and let $B_x$ be its translates. Then
$$
 \operatorname{av}_x \bigl[\operatorname{Re}\omega(B_x^\dagger[K_L,B_x])\bigr]_- = o(1),
 \qquad [u]_-=\max(0,-u).
\tag{3}
$$
For an even local polynomial $P$,
$$
 \operatorname{av}_x |\omega([K_L,P_x])|=o(1).
\tag{4}
$$

To prove (3), color the sites with a bounded number of colors so that no term of $K_L$ meets two supports in the same color class. The graph that joins conflicting sites has uniformly bounded degree on the torus, so greedy coloring works. At one site use the two Kraus operators
$$
 M_x=(I-s B_x^\dagger B_x)^{1/2},\qquad \sqrt{s} B_x
$$
with $0<s<1/(2(1+\|B\|^2))$. They define a trace-preserving map on density matrices of the full finite Fock space. Its adjoint fixes each even observable disjoint from the support. It takes even observables to even observables because $M_x$ is even and $B_x$ has definite parity. Affected terms remain supported on their original support together with the local support of $B_x$. Consequently for any subset of one color the maps can be composed and their energy changes add **exactly**, regardless of correlations between the sites. In particular odd charge-changing Kraus operators are admissible. Their outputs do not have to be compared to a minimum in the initial sector.

For one map expand $M_x=I-sB_x^\dagger B_x/2+O(s^2)$ in operator norm. Only a bounded number of bounded local terms are affected. The first-order operator is
$$
 B_x^\dagger K_L B_x-\tfrac12\{B_x^\dagger B_x,K_L\}
 =\operatorname{Herm}(B_x^\dagger[K_L,B_x]).
$$
The remainder is bounded in norm by $C_Bs^2$ uniformly in $L,x$. Apply the maps just where the real expectation in (3) is negative within one color. By the grand minimum principle, $s$ times the sum of negative parts there is at most the original total excess plus $C_Bs^2 V$. Sum over the bounded number of colors. Divide by $s V$, take the upper limit at fixed $s$, then send $s$ to zero.

For (4) first take $P=P^\dagger$. Independent choices of $e^{\pm isP_x}$ on one color lower the energy to first order by $s\sum_x|\omega(i[K_L,P_x])|$ on that color, with the same uniform quadratic remainder bound. Use the preceding argument and split a general $P$ into Hermitian and anti-Hermitian parts. The support can be a disconnected finite set in both proofs.

Equations (3) and (4) can be used for any fixed finite list of polynomials, their point-group images and their complex conjugates. If $\omega^{(x)}$ is the real average over square symmetries and the spin exchange about $x$, the negative part of the averaged real value is bounded by the average of negative parts, and likewise for the absolute value in (4). This symmetrization preserves $n_x^*$. It gives a real functional on polynomials with real coefficients. The spatial mean $\bar\omega=\operatorname{av}_x\omega^{(x)}$ is translation invariant. These symmetries are imposed **after** choosing the charged packet, and translation invariance is used only for the spatial mean.

For $A_i$ real character-projected odd polynomials define
$$
 K^+_{ij}=\omega^{(x)}(A_i^\dagger[K_L,A_j]),\qquad
 K^-_{ij}=\omega^{(x)}(A_i[K_L,A_j^\dagger]).
$$
Each diagonal quadratic form of either matrix with a fixed real coefficient vector has negative part of vanishing spatial mean by (3). Moreover
$$
 K^+_{ij}-K^+_{ji}=\omega^{(x)}([K_L,A_i^\dagger A_j]),\qquad
 K^-_{ij}-K^-_{ji}=\omega^{(x)}([K_L,A_i A_j^\dagger]).
$$
The difference follows from the product rule and reality. Thus a multiplier $Z=VV^\top+S$ with $S^\top=-S$ contributes a sum of tested diagonal forms plus controlled commutators. For each node $i$ of the H19L scalar table write $\mathcal T_i(x;\mu)$ for the sum of these contributions including both spins. For **arbitrary** position-dependent and state-dependent weights $0\le p_{xi}\le 1$,
$$
 \operatorname{av}_x\sum_i p_{xi}\mathcal T_i(x;\mu)\ge-o(1).
\tag{5}
$$
Indeed, the finitely many negative parts and absolute errors already have vanishing spatial average. The proof costs no norm of a derivative of the weights. It gives no pointwise assertion at an exceptional site. The number, supports and norms of tested polynomials must stay bounded as $L$ grows, as they do here.

## 3. One scalar table for each supporting field

Here is the precise interface to the finite computation. At node $s_i$ the positive Gram terms, the signed terms $\mathcal T_i$, and the anchored residual estimate give
$$
 s_i n_x^* +\mathcal T_i(x;\mu)\le
 C_i+\omega^{(x)}(\Theta)+\sum_y d_y\,\omega^{(x)}(D_y).
\tag{6}
$$
In this formula $\Theta,d_y$ are common to all nodes in a record. The local double-occupancy bound takes the maximum over nodes for each separate spatial orbit before averaging. The second contraction, in the translation-invariant mean, gives
$$
 \bar\omega(\Theta)+\sum_y d_y\,\bar\omega(D_y)
 \le B_0+\lambda e(\rho)+o(1).
\tag{7}
$$
The constants include the filling multiplier. The energy coefficient $\lambda$ is nonnegative. Equations (6) and (7) specify which constant costs have already been included. In particular $B_0$ here **excludes** the angular average of the $C_i$. See [the bookkeeping](ARROWS.md).

When a certificate is split into field records, combine their algebraic inequalities before applying (5). For $u\in[0,1]$, $\mu=(1-u)\mu_1+u\mu_2$, the quadratic combination uses weights $(1-u)^2,2u(1-u),u^2$ and the middle record
$$
 [\mathcal T_i(Z_1,\mu_2)+\mathcal T_i(Z_2,\mu_1)]/2.
$$
Bilinearity in the multiplier and $(1,\mu)$ makes the interpolated test
$(1-u)\mathcal T_i(Z_1,\mu)+u\mathcal T_i(Z_2,\mu)$. Its positive and skew components satisfy (5). The energy multiplier is affine when its middle value is the average of the endpoints. The same calculation for fixed $Z$ needs only affine interpolation. In a segment one must apply the **same node selection or weights at each position across the records** to justify the crossed identity. Independent scalar optimization of the records before this step need not respect the cancellation.

One may use any certified upper $E(\mu)\ge e(\rho)$ in (7). From the supporting-line inequality, any variational upper $e(n_j)\le e_j$ gives $E(\mu)=e_j-\mu(n_j-\rho)$. The minimum of these affine functions is also valid. With a lower $e_-\le e(\rho)$ every term in that minimum must be at least $e_-$. This gives the two sides of the field interval. In particular the upper limit from $n_j=1$ is $8(e_j-e_-)$. Always check the interval against the energy inputs actually used.

## 4. Keeping the whole density constraint

For a fixed $\mu$, after the required interpolation put
$$
 U(v)=\max_i(s_i v-C_i),\quad 0\le v\le2,\qquad
 A=B_0+\lambda E(\mu).
$$
Take the maximizing index separately for each $n_x^*$ in (6). These indicator weights satisfy (5). Equations (6) and (7) imply the stronger scalar constraint
$$
 \operatorname{av}_x U(n_x^*)\le A+o(1).
\tag{8}
$$
This is also valid with a finite list of different certificates evaluated at the same actual supporting field. Each such certificate gives its own constraint on the **same** density profile. In fact the channel proof permits simultaneous use of any finite collection of supporting fields.

Write $C^*(z)=\max_{0\le v\le2}(zv-U(v))$. The functions here use the indicated density interval. The maximum over $v$ need only test the endpoints and the corners of the convex piecewise-linear $U$. Thus $C^*$ is convex, piecewise linear and has slopes in $[0,2]$. At the nodes $C^*(s_i)\le C_i$. Between nodes it is at most the linear interpolant. At $z<-1$ it is constant, and at $z>1$ it has slope two because every slope of $U$ is in $[-1,1]$. These tails also follow directly by evaluating the left and right endpoint inequalities at the extreme permitted local densities.

For any $t>0$ and real $b$, use $z=t\cos(q_L\cdot x-\alpha)+b$ in the scalar inequality $zv\le U(v)+C^*(z)$. If $J$ is the exact order of $q_L$, the torus homomorphism has equally sized fibers of phases $2\pi k/J$. Consequently
$$
 \left|\operatorname{tr}(\sigma_L Z)\right|\le
 \frac{A-b\rho+J^{-1}\sum_{k=0}^{J-1} C^*(t\cos(2\pi k/J-\alpha_L)+b)}{t}+o(1).
\tag{9}
$$
Any upper piecewise-linear replacement of $C^*$ may be used. Uniformly bounded $t,b$ with $t$ bounded away from zero may depend on $J$ and the phase. If $t,b$ are the same across field records, an upper bound constructed directly from their interpolants and the indicated tails remains affine in the node costs at fixed phase. For any fixed $z$, $C^*(z)$ is concave and nondecreasing in the node costs. Indeed it is the maximum over $0\le v\le 2$ of $\min_i((z-s_i)v+C_i)$, a jointly concave function of $v$ and the costs. Interpolating conjugate endpoint values alone can therefore underestimate an interior cost. A safe interval strategy uses fixed feasible node weights, or componentwise outward bounds on the interpolated node costs.

### Fixed finite order

Group the $n_x^*$ by phase to form the $J$ means $v_k$. Jensen's inequality gives $\sum_k U(v_k)\le J A+o(J)$. For fixed $J$, compactness therefore bounds the limiting modulus by the maximum of $|J^{-1}\sum_k e^{2\pi i k/J}v_k|$ over the polytope
$$
 0\le v_k\le 2,\qquad \sum_k v_k=J\rho,\qquad \sum_k U(v_k)\le JA.
$$
One may evaluate the maximum at vertices since the objective is convex. In each product cell of linearity of $U$ there are only two global linear constraints counting the equality. At a vertex, at most two entries can therefore be strictly inside their coordinate intervals. All others are endpoints or corners of $U$. This reduces enumeration to sorted lists with at most two free entries, determined by active constraints. If the two global constraints are dependent, at most one free entry is possible. With multiple independent profile bounds the corresponding count is one plus the number of active profile constraints.

For a modulus maximizer, project in the direction of its complex sum. Permuting to match largest density with largest cosine cannot decrease that projection. Dihedral symmetry puts the projection direction between $0$ and $\pi/J$. Consequently the descending ordering $0,1,-1,2,-2,\ldots$ modulo $J$ suffices, with each index taken only once. Sort after listing the multiset of vertex coordinates, since adjoining order constraints can create additional vertices. For entire field intervals it is sufficient to dominate the feasible polytope by using rigorous upper bounds on $A$ and $C_i$ throughout each interval.

### A phase-independent tail estimate

For a hinge $h_s(v)=(v-s)_+$ at $-1\le s\le1$, write $H_J$ for its average on the $J$ phase cosines and $H_\infty$ for the circle integral. Set $h=\pi/J$, $J\ge2$. Then uniformly in the phase
$$
 -\frac{\pi}{8J^2}-\frac{1-h\cot h}{\pi}
 \ \le H_J-H_\infty \le\
 \frac{h/\sin h-1}{\pi}.
\tag{10}
$$
Indeed the best sum over $m$ selected points uses consecutive points. Its normalized cosine part lies between $\sin(\pi m/J)h\cot(h)/\pi$ and $\sin(\pi m/J)h/(\pi\sin h)$ by the geometric series formula, since their midpoint is at distance at most $h$ from zero modulo $2\pi$. This includes $m=0,J$ by the zero-sum convention. Subtract $s m/J$ and maximize over $m$. The limiting function to maximize is $\sin(\pi x)/\pi-sx$ on $[0,1]$, whose maximum equals $H_\infty$ by integrating the positive arc. The upper bound follows immediately. Taking $m/J$ nearest to its maximizing argument loses at most $\pi/(8J^2)$ since the second derivative has magnitude at most $\pi$ and the endpoint maximizers are already grid points. The lower bound follows.

The affine term of any piecewise-linear function evaluated on the cosines has exactly its integral. Each positive slope jump multiplies the upper side of (10), and each negative jump the lower side for a one-sided upper bound. For a convex table only the positive jumps remain. In (9) the total slope increase of $z\mapsto C^*(t z+b)$ on $[-1,1]$ is at most $2t$. This gives a phase-independent excess over the continuous version of (9) of at most $2(h/\sin h-1)/\pi$. It is also valid for orders growing with $L$, without taking a compactness limit of their phase buckets. The original midpoint method instead uses the variation of the angular derivative. Its constant $\pi/(4J^2)$ times that variation follows by symmetric integration on disjoint half-open angular cells, with derivative jumps at cell endpoints omitted.

For $J\ge 3$ the usual generic charge amplitude is twice the limiting modulus. A bound for $J\ge5$ alone leaves orders two through four to be handled separately. No new numerical ceiling is asserted by this audit.
