# A passage-time central limit theorem for a two-dimensional thermal Mpemba transition

Partial result for [PC-1356](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1356)

Feng-Yuan Kuang, Huazhong University of Science and Technology

I give a fixed-parameter square-lattice model with two ordinary rate-one heat baths per site, no forbidden updates, and a first-order thermal transition. For first passage of the low-temperature sign through fraction $1/12$, the hotter preparation crosses earlier with probability **greater than 0.99995 at side 256**. At fixed microscopic parameters I derive a nondegenerate Gaussian law on the inverse-side time scale. Its variance includes the actual dynamical spatial covariances.

[Teza et al.](https://arxiv.org/abs/2502.01758) pose the transition-time problem. See [Holtzman and Raz](https://arxiv.org/abs/2204.03995) on phase-transition timing and [Pomares et al.](https://arxiv.org/abs/2603.11326) for two-dimensional anomalous relaxation. [Titov, #2749](https://github.com/OpenRSI-Foundation/physics-commons/issues/2749) already gives a two-dimensional construction, finite-size tests and spatial seed-growth laws. I retain the idea of a sign degeneracy and a thermally populated bit. Here the bit is coupled energetically to the sign and every local update is an unconditional Gibbs redraw given the other variables. A finite density of sites can convert before their bit relaxes. The asymptotic here keeps the Hamiltonian fixed and resolves passage-time fluctuations about the actual infinite-volume trajectory.

## 1. Microscopic model

On a periodic $N\times N$ square lattice let $s_i=\pm1$. Plus has one label and minus has $M=2^{76}$ labels with identical energy. Each site also has a bit $b_i\in\{0,1\}$. With bonds counted once, use

$$
\mathcal H=-\sum_{\langle i,j\rangle}s_i s_j+
\sum_i\left[1_{\{s_i=-1\}}(10+12b_i)-1_{\{s_i=+1\}}20b_i\right].
$$

At one rate-one clock redraw the sign and label jointly from their conditional Gibbs law. At a separate rate-one clock redraw the bit from its conditional Gibbs law. Clocks are independent at all sites. These moves are irreducible and reversible in finite volume. The common final inverse temperature is 2. Start at inverse temperature $\beta_h=1/50$ or $\beta_w=1/10$ in the corresponding unconditioned Gibbs state.

After summing labels and bits the equilibrium sign law is Ising with coupling $\beta$ and dimensionless field

$$
H(\beta)=\tfrac12\log\frac{1+e^{20\beta}}{M e^{-10\beta}(1+e^{-12\beta})}.
$$

The field is strictly increasing and vanishes between 1.7 and 1.9. The planar ferromagnet has two magnetized phases at that zero since the coupling exceeds $\log(1+\sqrt2)/2$, and a single phase at nonzero field. Here I use the standard planar Ising magnetization and nonzero-field results, see [Baxter](https://arxiv.org/abs/1103.3347) and [Fröhlich and Rodriguez](https://arxiv.org/abs/1512.05707). At coexistence the two sign-flipped pure phases have equal mean bond energy and different sign concentrations. Their mean physical energies differ because the conditional site energy is negative at plus and at least ten at minus. Thus the thermal path crosses a first-order boundary, with both preparations on the minus side.

Write $X_i(t)=1_{\{s_i(t)=+1\}}$, $F_N=N^{-2}\sum_i X_i$, $\theta=1/12$ and $\tau_N=\inf\{t\ge0:F_N(t)\ge\theta\}$. The threshold describes early conversion of signs. It is not a completion time or a relaxation time to the Gibbs law.

## 2. A comparison valid for the whole first unit of time

Put $\epsilon=10^{-6}$. For both preparations the conditional probability of plus given all neighboring signs in the marginalized Ising law is bounded by $2e^{3.8}/M<\epsilon$. Given a minus sign, the initial bit is one with probability $p_\beta=(1+e^{12\beta})^{-1}$ independently across sites conditional on the signs. At the final bath the conditional odds of plus are

$$
\exp(2(10+32b_i+2\sum_{j\sim i}s_j))/M .
$$

Thus the probability that a sign redraw differs from the bit as a binary indicator is at most $\max(e^{36}/M,Me^{-68})<\epsilon$. A bit redraw disagrees with its sign indicator with probability at most $\max(e^{-24},e^{-40})<\epsilon$.

For an independent-site comparison start with all signs minus and iid bits of probability $p_\beta$. At each sign clock copy the bit and at each bit clock copy the sign indicator. The first ring fixes both values. The comparison indicators $Y_i(t)$ never decrease and

$$
G_\beta(t)=\mathbb E Y_i(t)=p_\beta(1-e^{-2t})/2.
$$

For the actual initial law, construct the marginalized signs using stationary heat-bath clocks before time zero. An update uniform exceeding $\epsilon$ forces minus irrespective of neighbors. Otherwise look up the four neighbor signs just before that time. For any specified path of $m$ successive queries the time-ordered uniforms are distinct and each must be exceptional. Conditional on the clocks the times along a fixed spatial path are predetermined. Thus a query continues to depth $m$ with probability at most $(4\epsilon)^m$. This gives almost sure termination and a stationary sample, equal to the finite Gibbs law by invariance and uniqueness. It also constructs the infinite-lattice initial law. Draw each bit with a common uniform for the actual and comparison versions.

Flag site $i$ by $B_i=1$ if the last pre-quench local sign uniform is at most $\epsilon$ or any post-quench local uniform up to time one is in either end interval of length $\epsilon$. Then the pairs $(Y_i(\cdot),B_i)$ are independent across sites and $\Pr(B_i=1)\le5\epsilon$. At every unflagged site the actual and comparison paths of both variables coincide throughout $[0,1]$, regardless of neighbors. In particular,

$$
Y_i(t)-B_i\le X_i(t)\le Y_i(t)+B_i .
\tag{1}
$$

At $t=2/5$, the hot comparison mean minus $5\epsilon$ exceeds $\theta+0.018$, and the warm comparison mean plus $5\epsilon$ is below $\theta-0.018$. Warm passage by this time requires the average of $Y_i(2/5)+B_i$ to be at least $\theta$, by monotonicity of $Y$. Failure of hot passage implies the average of $Y_i(2/5)-B_i$ is below $\theta$. The bounded independent variable tail inequality with range length two gives, for **any coupling** of the two experiments,

$$
\Pr(\tau_N^h\ge\tau_N^w)\le 2\exp[-N^2(0.018)^2/2].
\tag{2}
$$

At $N=256$ this is below $0.00005$. The proof includes first hits followed by reversals.

## 3. Fluctuations in the interacting model

Write $q(t)=\mathbb E X_0(t)$ for the infinite-lattice expectation at either preparation. The sign generator gives

$$
q'(t)=\mathbb E[\Pr(+\mid b_0(t),s_{\partial0}(t))-X_0(t)] .
$$

The expectation is continuous by bounded rates on this finite set. The comparison derivative uses the bit itself in place of the conditional probability. Thus $|q'-G_\beta'|\le11\epsilon$ by (1) and the simultaneous bit coupling. In particular $q'>0.03$ on $[0,1]$, $q(0)<\theta<q(1)$. Write $t_\beta$ for its unique crossing. The estimates above give $t_h<2/5<t_w$.

The fixed model obeys

$$
N(\tau_N-t_\beta)\ \Rightarrow\
\mathcal N\left(0,\frac{\sum_{z\in\mathbb Z^2}\operatorname{Cov}(X_0(t_\beta),X_z(t_\beta))}
{q'(t_\beta)^2}\right).
\tag{3}
$$

In this display $\tau_N$ refers to the applicable preparation. Both the centering and the variance come from the exact process. Here are details of the spatial limit and passage step.

### Local approximation

For a query at the origin truncate post-quench dependence at distance $m$. Propagation through $m$ spatial steps requires a chain of exceptional sign redraws. After erasing spatial loops it requires a self-avoiding path with at least $m$ distinct sites having an exceptional post-quench sign mark. There are at most $4^m$ possible first $m$ steps, each site exceptional with probability at most $2\epsilon$ independently. For each initial sign needed in the radius-$m$ box truncate its past query after $m$ steps. The resulting approximation uses independent site records within distance $2m$, with error probability at most

$$
e_m=(8\epsilon)^m+(2m+1)^2(4\epsilon)^m .
$$

Arbitrary fixed answers at truncation suffice. The construction works on a torus too with graph distances. In particular finite and infinite expectations agree up to exponentially small errors uniformly for $0\le t\le1$, by coupling boxes with $m=\lfloor N/8\rfloor$. These estimates also give the infinite dynamics directly, since the probability of requiring data arbitrarily far away is zero.

At distance $>4m$ the covariance is bounded by $4e_m$, by independence of the truncated variables. At distances one through four it is at most $20\epsilon$ in absolute value by comparison to independent sites in (1). The absolute sum off site is bounded by

$$
40\cdot20\epsilon+4\sum_{m\ge1}(64m+40)e_m<0.02 .
$$

Here each shell has at most as many sites as on the infinite grid. The successive terms of this last series have ratio below $10^{-4}$. At the crossing the diagonal variance is $\theta(1-\theta)>0.07$, so the variance in (3) is strictly positive. Local approximation also gives uniform summable covariance bounds for bounded functions of any fixed cluster, including the local sign drift, by a union bound.

### Fixed-time normal limit

At $t_\beta$ the variance of $N(F_N-\mathbb EF_N)$ tends to the displayed covariance sum by translation invariance, convergence of fixed neighborhoods and the summable bounds. Use radius $2m$ approximations with $m=\lceil 3\log N\rceil$. The centered normalized sum changes by $o(1)$ in mean square since the probability of any error is at most $N^2 e_m$ and the uncentered normalized difference is bounded by $N$. Tile the torus by squares of side $\lfloor N^{1/3}\rfloor$ separated by corridors of width $4m+1$, leaving a corridor also across the periodic seams and discarding incomplete strips. The removed area is $o(N^2)$. Its centered sum divided by $N$ is negligible in mean square by the same covariance bounds for the original process and the truncation estimate. The remaining centered block sums are independent after truncation and each divided by $N$ is bounded by $O(N^{-1/3})$. The elementary Lindeberg central limit theorem now gives the claimed Gaussian fluctuation of the sign fraction. Its mean can be replaced by $q(t_\beta)$ by the exponential finite-size estimate.

### From fraction to first passage

Decompose $F_N(t)$ into its initial value, integrated spatially averaged local drift and a martingale with bracket rate at most $1/N^2$. The drift variance is uniformly $O(N^{-2})$ by the cluster covariance bound. For $Z_N=N(F_N-q)$, the initial fluctuations and the suprema of both centered contributions on $[0,1]$ are $O_P(1)$ by integration of the expected absolute drift fluctuation and the martingale maximal inequality. The deterministic centering error is exponentially small after multiplication by $N$. On any shrinking deterministic window about $t_\beta$ the oscillation of $Z_N$ is $o_P(1)$ by the same estimates restricted to that window.

Since $q'$ is uniformly positive, the supremum bound first yields $\tau_N-t_\beta=O_P(1/N)$, including the exclusion of earlier crossings. The overshoot is at most $N^{-2}$ with probability tending to one since the initial fraction starts below threshold with high probability and jumps are single-site. Evaluating at the random crossing and using the shrinking-window estimate gives $N(\tau_N-t_\beta)=-Z_N(t_\beta)/q'(t_\beta)+o_P(1)$, proving (3).

[check.py](check.py) uses rational exponential enclosures for the finite-time comparison, the phase-boundary bracket and the variance tail. See [output](check_output.txt) and [record](log.md). The large but fixed site degeneracy is a design choice. No all-threshold conclusion or prediction for water is inferred.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
