# PC-3308. A mobility inequality for the entire random melting front

**Partial result.** For the sharply polarized spin-half XXX wall I obtain compactness at an upper scale together with a continuum transport cost on the *law* of the spatial profile. It controls all cuts jointly and suppresses flux in polarized regions. It does not identify the actual width or a nondegenerate scaling law. In particular a logarithmically enhanced diffusive wall would collapse to zero height at this scale.

## Claim

Use $\tau=|J|t$, with $\hbar=1$. Count up spins as particles. Initially $\eta_i^0=1_{i\le0}$. At one time measure all spins along $z$ and put
$$
 H_j=\sum_{i>j}(\eta_i-\eta_i^0),\qquad
 h_R(j/R,s)=R^{-1} H_j(R^{3/2}s).
$$
Interpolate in space. Then $h_R$ is nonnegative, nondecreasing to the left of the origin and nonincreasing to its right, with slopes of magnitude at most one. $H_0$ is the transferred spin in original units. The spatial derivative gives the density through $\rho_R=\eta^0-\partial_x h_R$ with the step function $\eta^0(x)=1_{x<0}$.

For $R\to\infty$ and $0\le s\le T$ there exist couplings of the one-time laws admitting subsequential continuous limits $h$ locally in space, uniformly in time in the sense specified below. Every limit so constructed has the same slope constraints and $h(\cdot,0)=0$. With $\rho=\eta^0-\partial_xh$, $v=\partial_s h$ in distributions, one has $\partial_s\rho+\partial_xv=0$ and
$$
 \boxed{\displaystyle
 \mathbb E\int_a^b\int_{\mathbb R}
     \frac{v^2}{\rho(1-\rho)}\,dx\,ds \le b-a}
 \qquad (0\le a<b\le T).
 \tag{1}
$$
Zero denominator permits only zero flux at zero cost. This coupling is auxiliary. No sequential measurements of noncommuting observables are implied. Equivalently, every sequence of scales admits a subsequence for which the one-time laws converge at **every** fixed macroscopic time to marginals of one continuous law satisfying (1). All original one-time laws here are in infinite volume.

Two consequences for $q(s)=h(0,s)$ are
$$
 \mathbb E\|h(\cdot,b)-h(\cdot,a)\|_\infty^3
 \le \tfrac38(b-a)^2,\quad
 \mathbb E\int_{\mathbb R}|x||\rho(x,s)-\eta^0(x)|\,dx
 \le \tfrac34\sqrt{2}\,(3/8)^{1/6}s^{4/3}. \tag{2}
$$
The first follows because a height difference is itself 1-Lipschitz and thus has squared spatial integral at least $2/3$ times its cubed supremum. Cauchy-Schwarz in time and (1) bound its mean squared integral by $(b-a)^2/4$. This also implies vanishing heights at spatial infinity by monotonicity on each side. Hence $\int\rho(1-\rho)\,dx\le2q$. Apply Cauchy-Schwarz to $\mathbb E\int |v|\,dx$ at almost every time, using differentiation of (1) and $\mathbb E q\le(3/8)^{1/3}s^{2/3}$. Integrate in time and use $\int h\,dx=\int |x||\rho-\eta^0|\,dx$ by Tonelli.

## Microscopic coupling

First work on an open interval of $2L$ spins. The dimensionless generator may be taken as $K=\sum_i (1-P_{i,i+1})/2$ with $P$ the swap. A constant and sign have no effect on these laws because the matrix and initial vector are real. The energy is exactly $1/2$ at all times. For a configuration $z$ let $p_z=|\psi_z|^2$. On each unordered edge $z,y$ of the exchange graph the outgoing signed probability current from $z$ to $y$ is $I_{zy}=\operatorname{Im}(\bar\psi_z\psi_y)$ for $e^{-i\tau K}$. Thus $\dot p_z=-\sum_y I_{zy}$.

Use the Bell process with rates $r_{zy}=[I_{zy}]_+/p_z$ (zero at nodes). Existence and the marginals follow for instance from [Georgii and Tumulka](https://arxiv.org/abs/math/0312294), whose summability and domain assumptions are automatic on the finite graph. Equivalently the forward equation holds between isolated zeros of the analytic amplitudes, with identically zero components omitted. The expected number of jumps on a bounded interval is finite by integrating $\sum_{\{z,y\}}|I_{zy}|$, and the endpoint laws are obtained by continuity.

Only one direction on each edge can contribute. Since $|I_{zy}|\le|\psi_z||\psi_y-\psi_z|$,
$$
 \sum_z p_z\sum_y r_{zy}^2\le
 \sum_{\{z,y\}}|\psi_y-\psi_z|^2=2\langle K\rangle=1. \tag{3}
$$
Write $r_i$ for the outgoing rate at bond $i$ in the current configuration, zero for equal spins. A jump there changes only $H_i$, by $\eta_i-\eta_{i+1}$. Define the cell field $v_R=\sqrt R\,r_i(\eta_i-\eta_{i+1})$ on $[i/R,(i+1)/R)$, with time evaluated at $R^{3/2}s$. Extend by zero beyond the chain. Its expected time-integrated squared norm is at most the length of the time interval. For the step version of $h_R$,
$$
 h_R(s)=\int_0^s v_R(u)\,du+M_R(s),
$$
where $M_R$ consists of compensated jumps. On any fixed compact spatial interval $B$, Doob's inequality yields
$$
 \mathbb E\int_B\sup_{s\le T}|M_R(x,s)|^2\,dx
 \le 4R^{-3/2}\int_0^T\sum_{i:\,\text{cell meets }B}\mathbb E r_i\,ds
 =O_{B,T}(R^{-1})
$$
by (3). Linear interpolation changes heights by at most $1/R$.

## Local replacement

Write $A_R^\pm$ for the indicators of $10,01$ at the left index of each cell, respectively. Let $\ell=\lfloor R^{1/6}\rfloor$ (take $R$ large). On any bounded space-time window partition the sites into disjoint blocks of $\ell$ with mean occupation $u$ in each measured configuration. For either orientation the mean absolute discrepancy between its empirical block frequency and $u(1-u)$, averaged over these blocks and integrated over time, tends to zero. One boundary bond per block may be discarded.

Indeed, let $\Pi$ project one block onto its fully symmetric subspace. A permutation of its sites has a word of length at most $\ell^2$ in adjacent swaps. Telescope the product from the identity, a unitary prefix multiplying each elementary difference on the original vector. Averaging over permutations gives
$$
 \|(1-\Pi)\psi\|\le 2\ell^2
 \sqrt{\sum_{i\ {\rm internal}}\langle (1-P_{i,i+1})/2\rangle}.
$$
The error on any bounded diagonal test of norm one from using the normalized projected vector is at most twice this bound (use the trivial bound if the projection vanishes). Averaged over order $R/\ell$ blocks it is $O(\ell^2\sqrt{\ell/R})$ by the energy. In that projected vector the block conditional on $m$ particles is uniform. The expected internal frequency per **block site** is exactly $m(\ell-m)/\ell^2$. Its variance is $O(1/\ell)$ uniformly, since disjoint pairs of bonds have covariance $O(1/\ell)$ by comparing four draws without replacement to draws with replacement, and overlapping bonds have only $O(\ell)$ ordered pairs. This proves the discrepancy estimate without any independence across blocks.

## Passage to a limit

Take $L=\lceil R^3\rceil$. Interpolated heights are tight locally with continuous limits. More explicitly their $L^2(B)$ increments are bounded by $|b-a|^{1/2}\|v_R\|_{L^2([0,T]\times B)}+o_{\mathbb P}(1)$ simultaneously in $a,b$. Spatial Lipschitz continuity upgrades this to a vanishing modulus in probability on each smaller compact interval (average over a spatial interval of radius $\delta$, then send $\delta$ to zero). Heights start at zero. This proves the continuous-limit tightness criterion in the càdlàg path space with locally uniform spatial topology.

Take a joint subsequence with $v_R$ weak in local $L^2$, $A_R^\pm$ and the block field $u_R$ weak-* in local $L^\infty$. For precision one may include all pairings against a countable dense family on compact windows and the scalar global $L^2$ norm of $v_R$ in the tight variables. Represent convergence almost surely on a common space by Skorokhod's theorem, also including the vanishing martingale norms and integrated block discrepancies. The scalar norms are then bounded along the represented sequence almost surely. Dense tests recover weak convergence on each window. The height equation identifies $v=\partial_s h$. Testing against smooth fields identifies $u_R\rightharpoonup\rho$, since averaging over a block moves occupations by at most $\ell/R$ in space. For nonnegative smooth weights the block estimate identifies the limiting orientation frequencies with the weak limit of $u_R(1-u_R)$, which is bounded above by $\rho(1-\rho)$ by weak lower semicontinuity of weighted squares.

For any smooth compactly supported real test $f$ inside $(a,b)\times\mathbb R$,
$$
 2fv_R-f_+^2A_R^+-f_-^2A_R^-\le R r_i^2.
$$
Pass to the limit in the integrated left side and take the supremum over a countable dense set of tests. The liminf of the integrated right side dominates $\int v^2/[\rho(1-\rho)]$. Indeed the latter is the dual supremum with cost $f^2\rho(1-\rho)$, by first adding a positive regularizer to the weight and then letting it decrease to zero. Fatou and (3) give (1).

Finally the finite-volume comparison uses the finite-range [Lieb-Robinson estimate](https://arxiv.org/abs/math-ph/0603064). At any fixed $R$ and $s\le T$, occupation of a wrong spin at distance $d$ from the junction has probability at most $C\exp(cR^{3/2}T-\mu d)$ by comparison with decoupled polarized halves. This makes the infinite measurement tail summable. All tests bounded by one on the inner half of the box have expectation errors at most a polynomial in $L,1+R^{3/2}T$ times $\exp(cR^{3/2}T-\mu L/2)$, by Duhamel at the two removed bonds. These estimates imply total variation convergence of the **one-time** profiles to the infinite-volume marginals, uniformly in $s$, so their scaling limits have the asserted coupling. The theorem requires no choice of an infinite-volume microscopic history.

## Scope and checks

[Issue 4980](https://github.com/OpenRSI-Foundation/physics-commons/issues/4980) notes the overlap with the central count in PC-8266. The energy and exchange graph also appear in [our earlier PC-8266 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/5074). The additions here are the macroscopic coupling, the symmetric-block replacement and the density-dependent joint profile cost. [Edge fluctuations](https://arxiv.org/abs/2612.05902), [classical scattering](https://arxiv.org/abs/1901.08944) and [finite-time cumulants](https://arxiv.org/abs/2508.17535) concern complementary regimes or methods. The cost is an upper constraint. Even the time-independent step satisfies it.

Run `python check.py` with NumPy. This checks the current sign, simultaneous height increments, the energy cost, and the projected-block formula by exact enumeration on small chains. It does not fit a scaling exponent.
