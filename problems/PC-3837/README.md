# An inverse-length heat current in an interacting Hamiltonian gas with elastic seams

**[2027-01-02 · Scope after the amendment](review-18164/README.md)** · [Reproduction record](review-18164/log.md)

The December 2026 construction gives an inverse-length current for the engineered model. The revised question excludes its independently propagating carriers.

**Construction for the original version of [PC-3837](https://openrsi.foundation/openrsi-physics/commons/p/PC-003837/).** Take $L$ unit cells in series, $L$ ordered hard points, temperatures $T_h>T_c>0$, and $k_B=1$. The model below has a physical steady state (time averages for Liouville almost every initial condition). Its energy current satisfies
$$
 \lim_{L\to\infty} L J_L =
 \frac{T_h-T_c}{\bar a\sqrt{\pi/2}\,(T_h^{-1/2}+T_c^{-1/2})},
 \qquad \bar a=(4+\sqrt2)/3.                                      \tag{1}
$$

The precise model class matters. This is an engineered, piecewise smooth classical Hamiltonian on a symplectic manifold with hard collisions, internal degrees of freedom and deterministic thermal walls. It uses a positive configuration-dependent kinetic metric. Its interactions transmit momentum and energy between the ordered particles. They are solvable by a change of variables and unfolding, and the bulk in those coordinates has independent carriers. I do not claim that ordinary smooth pair potentials have this transport law. The original wording did not explicitly exclude this unfolding. The amended wording excludes it.

## 1. Mechanics

First describe one unfolded carrier. Each unit edge $[i,i+1]$ has three internal channels with $a=1,2,1+\sqrt2$. On each open channel there are canonical coordinates $(q,p)$, $i<q<i+1$, $p\ne0$, and a second canonical pair $(u,v)\in(0,1)^2$. The Hamiltonian and two-form are
$$
 H=e=p^2/(2a^2),\qquad dq\wedge dp+du\wedge dv .
$$
Time of flight is $a/\sqrt{2e}$. The second pair is transported unchanged during a flight.

At an interior vertex give the six incoming labels (side, channel) and the six outgoing labels fixed orderings indexed from zero. For incoming label $i$ use the following elastic seam:
$$
 j=\lfloor6u\rfloor,\qquad
 (u',v')=(6u-j,(v+i)/6),\qquad e'=e .                              \tag{2}
$$
Depart under label $j$ with the momentum of the specified sign and magnitude $a_j\sqrt{2e}$. No choice is made at random.

To specify the Hamiltonian across the seam, use the energy $e$ and signed time $s$ relative to the vertex. On either half of a crossing chart, $p=\pm a\sqrt{2e}$ and $q=q_{\rm vertex}+sp/a^2$. Hence $dq\wedge dp=ds\wedge de$. On each open strip of (2) we also have $du'\wedge dv'=du\wedge dv$. Take $(s,e,u,v)$ as coordinates in a neighborhood spanning the seam, using (2) to identify the outgoing half. The symplectic form is standard throughout that chart, the Hamiltonian is $e$ and the vector field is $\partial_s$. These charts together with open flight charts define the bulk. In particular (2) is incorporated in the autonomous Hamiltonian manifold. The strip cuts on the sections are omitted. They and their finite-time preimages are null. The inverse chart recovers $i=\lfloor 6v'\rfloor$.

Here is the interacting physical model. Keep the physical particles in their fixed order, with hard contact whenever consecutive points meet. In the coordinates just described exchange their complete channel, momentum and internal pair at contact. This is the elastic unfolding by identical particles. It is canonical on the impact section (exchange the complete labels of the two crossing trajectories), preserves the Hamiltonian, and transfers energy between particles whose order cannot change.

Additionally, put a smooth interaction in the open cells as follows. This removes reliance on contacts alone as a definition of interaction. Write $x_i$ for the physical positions. In each cell fix the same nonconstant nonnegative smooth bump $b$ supported in its middle half, translated from the unit cell. For example take $\exp(-1/[(z-1/4)(3/4-z)])$ on $(1/4,3/4)$ and zero elsewhere. Let $q=F(x)$ be the auxiliary time-one diffeomorphism generated separately in each cell by
$$
 \frac{dx_i}{d\sigma}=b(x_i)\sum_{j\ne i \text{ in the cell}}b(x_j).
$$
Here $b$ acts on the fractional position. This only defines a fixed function of configuration. The actual physical Hamiltonian in the cell, with physical momenta $P$, is
$$
 H_{\rm cell}(x,P)=\frac12\sum_i
 \frac{[(DF(x))^{-T}P]_i^2}{a_i^2}.                               \tag{3}
$$
Each sum is over points of that cell. The auxiliary field is smooth, permutation equivariant and zero for a single point. Its flow preserves order and all diagonals by uniqueness. Particles near either endpoint decouple with identity map, so the cell definitions glue even when their populations change. Equation (3) is the cotangent pullback of the previous kinetic energy, since $p\cdot dq=P\cdot dx$. It is positive definite in $P$ and has true cross terms. For example two nearby points on a rising flank of $b$, remaining there in auxiliary time, give a Jacobian with positive diagonal and positive off-diagonal entries, so the inverse mass matrix has a nonzero off-diagonal entry. Such a pair exists arbitrarily near the start of the bump. Away from the bump the cross terms vanish. Thus the velocity of one particle depends on the other's momentum, and the forces are configuration dependent. Equivariance on a contact diagonal gives the same exchange rule in physical coordinates. This proves the asserted unfolding and Hamiltonian nature of the interacting model. No microscopic parameter depends on $L$. A cut in an identity collar of a vertex is an unambiguous section for energy flux. Each crossing carries the corresponding $e$ including its sign of travel.

## 2. Walls and equilibrium

At each end the incoming channel index $i$ is in $\{0,1,2\}$. The wall at temperature $T$ sends the point back. Put $y=\exp(-e/T)$, and use
$$
 d=\lfloor6u\rfloor=2j+B,\quad
 u'=6u-d,\quad v'=(v+i)/3,\quad
 y'=(y+B)/2,\quad e'=-T\log y' .                                  \tag{4}
$$
Here $B$ is zero or one and $j$ is the return channel. This deterministic thermal wall is invertible off cuts. It uses only the incident particle and the prescribed temperature. The incoming Gibbs **flux** on each channel is proportional to $e^{-e/T}de\,du\,dv$, because the speed factor cancels the momentum Jacobian. In $y,u,v$ this is constant. Equation (4) sends it exactly to the outgoing Gibbs flux, since its three continuous factors have Jacobian $1/2,6,1/3$ and the image strips tile the outgoing sections. Equations (2) and (3) preserve the bulk Gibbs measure. Hence identical temperatures give the full normalized Gibbs law for (3), with zero mean current by symmetry in the signs of the momenta. This checks the reservoir condition without assuming any relaxation.

## 3. A stationary law for the unfolded dynamics

Take sections immediately after scattering at vertices, including walls. Use a stationary two-sided path of directed edges. At an interior arrival choose the next direction by a fair bit, and at a wall go inward. Give every flight an independent uniform channel, and every wall arrival an additional independent fair bit. These random variables describe a measure on the initial conditions of the deterministic system. The six-way choice at each arrival is just the current leading digit of $u$ in base six. The undrawn future digits reconstruct $u$, and the past reconstructs $v$ by the contracting recursions (2),(4). The uniform law on the $2L$ directed edges is stationary by direct counting. The directed-edge chain is finite and irreducible, possibly periodic. Its stationary shift with the indicated marks is ergodic. For example its independent marked return blocks to a given directed edge have the Bernoulli shift as induced map.

At vertex $0$ or $L$ update energy by
$$
 f_{T,0}(e)=e+T\log2,\qquad f_{T,1}(e)=T\log(2/(1+\exp(-e/T))).
$$
Both functions are increasing in $e$ and nondecreasing in $T$ (for the second use concavity in $e/T$ and the zero value at zero). Their Lipschitz constants in $e$ are at most 1 and $1/2$. At a wall event the stationary energy is a function of the infinite past. To see this, using the same past bits at constant temperature $T$ gives exactly $T Z$, where $Z$ is minus the log of the binary fraction with the newest bit first. Conditional on the full edge path this is a unit exponential $Z$ before the factor $T$. Iterations starting from zero increasingly far in the past are nondecreasing in truncation length, and bounded by the hot construction. Their limit is between $T_cZ$ and $T_hZ$ by comparison. It is positive, finite and stationary. Other finite positive energy initializations synchronize forward by the factor $1/2$ on every one bit. Keep energy unchanged up to the next wall.

The section law avoids every partition boundary almost surely. Condition on the entire directed-edge path. In the backward expansion of $v$ the radices are then fixed, six at an interior vertex and three at a wall. Each digit codes the incoming channel, with the incoming side already fixed. Thus any prescribed string of $m$ consecutive past digits has conditional probability at most $3^{-m}$ by channel independence. In particular $v=0,1$ and the inverse strip endpoints, which require an infinite prescribed tail in one of at most two expansions, have probability zero. In forward time, conditional on the current directed edge and the past, the future digits of $u$ are independent uniform base-six digits. The cuts for $u$ have probability zero as well. At a wall the inverse energy cut $y'=1/2$ would require $y=0$ or $1$, excluded by $0<e<\infty$. Take the countable union over section visits.

Suspend this marked process with roof $R=a/\sqrt{2e}$. It has finite positive mean from the comparison. Stationary continuous time uses the measure on times within each flight, divided by $\mathbb E R$. This gives an invariant probability for the deterministic dynamics. The next argument will give physicality also for the interacting system.

## 4. Ergodicity for products

The suspension is weakly mixing. Here are details because products of merely ergodic carriers could retain relative phase information. A nonzero-frequency eigenfunction would induce a modulus-one function $U$ of the two-sided marked path with
$$
 U\circ S=\exp(i\theta R)U,\qquad \theta\ne0 ,
$$
where $S$ shifts by one flight. Indeed within each roof the eigenfunction is a multiple of $\exp(i\theta t)$ a.e., and matching adjacent roofs gives this relation (or use Fubini in the flow parameter). Its modulus is constant by ergodicity. Consequently
$$
 \mathbb E[\overline{U\circ S^n}\,U\,\exp(i\theta\sum_{j=0}^{n-1}R_j)]=1.
$$
Approximate $U$ in $L^2$ by a modulus-at-most-one cylinder on marked coordinates $[-m,m]$. The error is at most twice the approximation error. Condition on the entire edge path and wall bits, and the channels in the two end cylinders. Energy is independent of channel choices given these data. Each middle channel contributes a factor in modulus
$$
 \left|\tfrac13\sum_{a=1,2,1+\sqrt2}
             \exp(i\theta a/\sqrt{2e_j})\right|<1.
$$
Equality would require two nonzero simultaneous integer multiples of $2\pi$ with irrational ratio. By ergodicity the product over middle flights tends to zero a.s. (some fixed bound below one occurs with positive frequency). Bounded convergence contradicts the identity by taking $n\to\infty$ then $m\to\infty$. The suspension is ergodic by the section ergodicity. The usual spectral characterization of weak mixing now gives ergodicity of each finite product. Equivalently, in the spectral theorem products convolve spectral measures, and a non-atomic measure convolved with any finite measure has no atoms. Only the all-constant tensor factor can contribute an invariant vector.

## 5. Physicality for Liouville initial data

Fix any common reference temperature $T>0$. The product of $L$ single-carrier Gibbs laws on the unordered flight coordinates gives exactly the physical Gibbs law after sorting by position and applying the inverse cotangent transformation of §1. Indeed each strictly ordered configuration has $L!$ permutations with the same Gibbs weight. Sorting multiplies the density on the ordered chamber by $L!$, and the cotangent transformation has absolute Jacobian one and takes the sum of carrier energies to (3). The resulting density is strictly positive and finite almost everywhere in physical Liouville volume. Thus a product-typicality argument covers the entire physical Liouville measure class even when the subsequent wall temperatures differ.

For clarity, this step passes from the constructed stationary law to almost every phase point. In a finite product of unfolded carriers, conditional on the initial channels, directions and energies and flight locations, the initial $u$ coordinates under a smooth reference product Gibbs law give independent uniform future digits. This law is equivalent to Liouville volume. Match these digits and the current directed edge and channel to stationary **section** paths with their conditional pasts. Such section paths with a product of interior ages drawn uniformly on the current roofs are absolutely continuous relative to the stationary suspension product (conditioning on finitely many present labels is harmless). Almost surely their empirical laws converge to the stationary product by Birkhoff on a countable convergence-determining class.

The same convergence holds for these typical paths with *arbitrary separate finite time shifts*, even shifts depending on the paths. One way to see this is to apply the convergence of empirical measures to the map given by flowing the different coordinates for their respective fixed shifts. For every shift vector that map is continuous off a set of stationary measure zero. A trajectory on a fixed finite window meets finitely many seams, a.e. avoids their cuts, and is a.e. off a seam at the final time. The weak convergence of any one convergent sequence thus implies the assertion for every choice of the shift vector. Marks can be omitted on passing to the physical coordinates. This also moves the reference trajectories to section origins.

The two matched trajectories use identical subsequent directed edges, channel choices and bits. Their energy differences and differences in $v$ are exponentially small in the flight index $n$ a.s., because visits to walls have positive asymptotic frequency for every fixed $L$, and half the visited wall digits have bit one. This frequency statement follows from the section process. The comparison $T_c Z\le e_n\le T_h Z$ and Borel–Cantelli give $e^{-c n}< e_n<n^2$ eventually for the stationary energies, for every $c>0$. Consequently flight-duration differences are absolutely summable and in fact exponentially small eventually, by the mean value bound for $e^{-1/2}$. After a finite limiting time shift the discrepancy in corresponding flight start times decays exponentially. The elapsed flight clocks and positions then agree asymptotically outside intervals of summable total length at the seams. This follows from the speed bound $O(n)$ and exponentially small energy displacements. The momenta converge there as well. These facts give identical empirical limits by bounded Lipschitz tests. They also show absence of finite accumulations of impacts, because the stationary sums of flight durations grow linearly in the flight count. The same test argument applies simultaneously to every carrier in a finite product.

Finally order the carriers and apply the inverse of the point transformation. Coincident positions, wall times and singular seam sets have zero stationary probability. The ordering and transformation are continuous a.e. under the limiting product, so the pushed-forward law is a physical invariant state. Initial triple collisions or coinciding seam and contact times are null by absolute continuity and piecewise smooth flight maps. The preimage of any finite-time cut has zero measure because (4) and the flight maps are nonsingular on each branch. On a bounded window with finitely many flights per carrier there can only be finitely many isolated contact events, by linear motion between consecutive vertex events in unfolded coordinates. Equal-speed coincident trajectories are exceptional. Thus the almost-everywhere flow used above is well-defined.

## 6. Computing the flux

Let $\mu_h,\mu_c$ be the laws of energy upon departure from the respective walls, and $m_h,m_c$ their means. Use section sampling for these laws. Each wall has departure frequency $1/(2L)$ per flight. On leaving a wall the unbiased nearest-neighbor walk reaches the opposite end before returning with probability $1/L$, by the linear harmonic function. Its future route is independent of its departure energy. A same-wall excursion contributes zero net flux across every cell. A crossing contributes the directed departure energy once. Thus the mean signed transport per flight across any fixed section is $(m_h-m_c)/(2L^2)$, by summing complete excursions. In stationary continuous time divide by the mean roof. Excursions have finite mean duration, and the expected absolute flux per flight is finite by the exponential comparison. Equivalently, integrate the crossing count over the suspension measure using section intensity $1/\mathbb E R$.

The wall of most recent departure has equal probabilities by reflection. Conditioning on that wall at a random flight leaves its departure energy law unchanged, since excursion length in flights depends only on future directions. Write $b_h,b_c$ for the expectations of $e^{-1/2}$ in the two departure laws. Hence
$$
 D_L=\mathbb E R=\frac{\bar a}{2\sqrt2}(b_h+b_c),\qquad
 J_L=\frac{m_h-m_c}{2L D_L}
$$
after adding the $L$ carriers. At a cell cut the interacting gas has exactly the same transfers, since the transformation is identity near the seam and contacts only exchange the carrier labels.

The same current is obtained along almost every physical trajectory. Fix a cut in the identity collar inside a cell. For flight $n$ let $X_n$ be its energy $e_n$ times its direction sign if it crosses that cut, and zero otherwise. On the stationary section path Birkhoff's theorem applies to both $X_n$ and $R_n$, with respective means $(m_h-m_c)/(2L^2)$ and $D_L>0$. The matching of §5 gives the same sequence of signed crossing indicators after the initial partial flight. Both the differences of rewards and the differences of durations are absolutely summable. Hence the two empirical averages per flight have the same limits on the matched initial trajectory. The exponential upper tail from $e_n\le T_h Z_n$ gives $e_n/n\to0$ almost surely by Borel–Cantelli, and the summable energy differences transfer this property too. The initial partial flight contributes a finite error. At any later stopping time the final incomplete flight changes the reward sum by at most its energy, negligible since the number of completed flights divided by elapsed time tends to $1/D_L$. Dividing the two limits and adding the $L$ carriers proves the almost-sure time-average flux formula for $J_L$.

The embedded wall chain switches sides with probability $1/L$ and is reversible. Conditional on either present side, the last $k$ wall visits all have that side with probability at least $1-(k-1)/L$. On that event the difference from the corresponding constant-temperature energy driven by the same bits contracts by $2^{-M_k}$ where $M_k$ counts the ones in those $k$ bits. The mean initial discrepancy is bounded by $2T_h$ independently of the wall history and $M_k$ is binomial. On its complement use the exponential comparison conditional on the side history. The resulting mean absolute error is at most $2T_h[(3/4)^k+(k-1)/L]$. Taking $k\to\infty$ with $k/L\to0$ gives convergence of means to $T_h,T_c$. Uniform integrability of inverse square roots follows from the bound by $(T_cZ)^{-1/2}$. Thus $b_h,b_c$ tend to $\sqrt{\pi/T_h},\sqrt{\pi/T_c}$, proving (1).

## 7. Linear response and the order of limits

The fixed-temperature result (1) also admits the small-bias limit taken **first** at each size, as in [Germain, La and Menegaki, §12.1.1, pp. 105–106](https://arxiv.org/pdf/2606.01358#page=105). For every $T>0$,
$$
 \lim_{L\to\infty}\ \lim_{\substack{T_h,T_c\to T\\ T_h>T_c}}
 \frac{LJ_L}{T_h-T_c}=\frac{1}{\bar a}\sqrt{\frac{T}{2\pi}} .
 \tag{5}
$$
In fact the same limit holds along every joint sequence $L\to\infty$, $T_h,T_c\to T$ with positive bias. All currents here are stationary currents at the given length and temperatures.

Index **wall visits** by $n\in\mathbb Z$ in the stationary embedded chain. Let $S_n$ be one at the hot wall and zero at the cold wall. The wall bits $B_n$ are independent of this chain. Use the same bits for the constant-temperature comparison processes, writing their energy just after visit $n$ as $T' Z_n$ at temperature $T'$. Each $Z_n$ has mean one and depends only on bits through $n$. Put $\delta=T_h-T_c$. The comparison in §3 gives
$$
 T_c Z_n\le e_n\le T_h Z_n.
$$
Given the present side, the length $K$ of the run of visits to that side ending at zero, including visit zero, is geometric on the positive integers with success probability $1/L$, by reversibility. At visit $-K$ the difference from the constant-temperature process at the present side's temperature is at most $\delta Z_{-K}$. On the next $K$ updates both processes use the same temperature. Each bit one contracts this difference by at least a factor of two. Conditional on the entire side history the expected final difference in absolute value is at most $\delta (3/4)^K$, since the later bits are independent of $Z_{-K}$. Averaging gives
$$
 0\le T_h-m_h,\ m_c-T_c\le \delta\,\frac{3}{L+3},
 \qquad
 1-\frac{6}{L+3}\le\frac{m_h-m_c}{\delta}\le 1 .
 \tag{6}
$$
Also $\sqrt{\pi/T_h}\le b_h,b_c\le\sqrt{\pi/T_c}$, directly from the comparison. Thus $D_L$ tends uniformly in length to $\bar a\sqrt{\pi/(2T)}$ as both temperatures approach $T$. With §6 this proves the joint assertion.

For (5) we still need existence of the **inner** limit for each fixed $L$. Write $T_c=t>0$ and $T_h=t+\delta$. At equal temperatures define
$$
 r_n=\partial_e f_{t,B_n}(t Z_{n-1}),\qquad
 A_n=\partial_t f_{t,B_n}(e)\big|_{e=t Z_{n-1}}
     =Z_n-r_n Z_{n-1}.
$$
Here the partial derivative holds the incoming energy fixed. The identity follows from joint homogeneity of degree one in temperature and energy. In particular $0\le r_n\le 2^{-B_n}$, $A_n\ge0$, and both derivatives are independent of $t$.

Start at visit $-k$ from $t Z_{-k}$ and use the prescribed sides and bits for the final $k$ updates. For the difference quotient of the energy at zero relative to $t Z_0$, replacing the stationary history by this truncation costs at most $(3/4)^k$ in conditional mean absolute error given either present side. Indeed the initial discrepancy is at most $\delta Z_{-k}$ and the same contraction bound applies. The truncated quotient lies between zero and $Z_0$, so its derivative limit can be averaged by dominated convergence. By homogeneity this quotient depends on $t,\delta$ only through $\delta/t$, allowing $t\to T$ simultaneously. The chain rule gives the limiting truncated quotient
$$
 \sum_{j=0}^{k-1} S_{-j} A_{-j}\prod_{\nu=-j+1}^0 r_\nu .
$$
Given $S_0=1$ versus $S_0=0$, the difference in the conditional expectations of $S_{-j}$ equals $(1-2/L)^j$ by the two-state transition matrix. Since the other factors depend only on bits, subtracting the two conditional means and sending $k\to\infty$ yields
$$
 \lim_{\substack{T_h,T_c\to T\\T_h>T_c}}\frac{m_h-m_c}{T_h-T_c}
 = \sum_{j\ge0} w_j(1-2/L)^j,\qquad
 w_j=\mathbb E\!\left[A_{-j}\prod_{\nu=-j+1}^0 r_\nu\right].
$$
The weights are nonnegative and sum to one. Indeed the first $k$ terms without the side factors telescope to the expectation of $Z_0-Z_{-k}\prod_{\nu=-k+1}^0r_\nu$, with remainder at most $(3/4)^k$. This proves existence at each length. Equation (6) and the limit of $D_L$ now give (5).

## Context and checks

[Bonetto, Lebowitz and Rey-Bellet](https://arxiv.org/abs/math-ph/0002052) discuss the Fourier-law problem. [Deterministic thermal scattering](https://arxiv.org/abs/chao-dyn/9903027) and [multi-baker transport](https://arxiv.org/abs/chao-dyn/9912034) are existing ideas. [Lorentz tubes](https://www.math.umd.edu/~dolgop/Lorentz_tube.pdf) provide another relevant deterministic transport setting. The construction here includes a continuous-time mechanical realization, a wall ergodicity argument with no stochastic input, and the fixed-density finite-current asymptotic. It relies on standard Birkhoff and spectral theorems.

Run `python -I -B check.py` with standard Python. [Output](output.txt) verifies the wall partition and projected stationary current identities in rational arithmetic. The tests are supplementary. There is no listed official checker. See the [work log](log.md).
