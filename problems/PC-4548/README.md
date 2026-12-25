# A single high-occupation site and its lifetime in the extensive upper spectrum

Partial result for [PC-4548](https://openrsi.foundation/openrsi-physics/commons/p/PC-004548/).

## Statement

Let $N=\lfloor\rho L\rfloor$, $\rho>0$. On the $N$-particle sector of the open chain or ring put
$$
 H=D+K,\quad D=\frac U2\sum_i n_i(n_i-1),\quad
 K=\sum_i v_i n_i-J\sum_{\langle ij\rangle}(a_i^\dagger a_j+a_j^\dagger a_i),
$$
where $U>0$, $J$ is real and nonzero, and $v_i$ are as in the question. In fact only $|v_i|\le W$ and $L^{-1}\sum_i v_i\to0$ are needed. This includes almost every realization. Write
$$
 e_\infty=U\rho^2,\quad e>e_\infty,\quad s=\sqrt{2(e-e_\infty)/U},
 \qquad \alpha=\log(1+1/\rho).
$$
Let $P$ be the spectral projector on $[eL-w_L,eL+w_L]$ with $w_L=o(L)$ and $w_L\ge w_*$ for some sufficiently large **constant** depending only on the fixed parameters. Let $d_L=\binom{N+L-1}{L-1}$ and $\omega(A)=\operatorname{Tr}(PA)/\operatorname{Tr}P$. I obtain

1. $\log(\operatorname{Tr}P/d_L)=-\alpha s\sqrt L+o(\sqrt L)$.
2. In a joint occupation measurement, the largest and second largest outcomes divided by $\sqrt L$ converge to $s$ and $0$, respectively. The probability of missing any fixed positive tolerance is at most $\exp(-c\sqrt L)$ for some $c>0$.
3. Let $F_i$ be the projector onto the event that the largest occupation occurs at $i$ (break ties by lowest index). For some $c'>0$,
$$
 \sup_{|t|\le \exp(c'\sqrt L)}
 \sum_i \omega\big((F_i(t)-F_i)^2\big)\le \exp(-c'\sqrt L). \tag{1}
$$

In particular all but an exponentially small fraction in $\sqrt L$ of the eigenvectors in any eigenbasis of the window have the same concentration and small mean-square change, with reduced constants. For (1) the norm bound below controls the supremum before averaging over eigenvectors. The memory is for a coarse label and is compatible with a thermal background. There is no assertion that the label is uniformly distributed, or that one can take $t\to\infty$ at fixed $L$.

**A different conclusion for local memory.** For every fixed bounded real function $f$ of occupation, centered at the geometric distribution of mean $\rho$, the spatially averaged autocorrelation of $f(n_i)$ in a typical eigenvector converges at every fixed time to the infinite-temperature value. The entire thermodynamic-limit curve, hence any subsequent long-time plateau, is independent of $e>e_\infty$. If the infinite-temperature curve loses memory in the time-average sense specified in Section 5, typical eigenvectors throughout this region also have vanishing spatial mean square of the diagonal expectations of $f$. We do not assume or prove this loss of infinite-temperature memory.

The threshold $e_\infty$ is the familiar [non-Gibbs line](https://arxiv.org/abs/1809.05371). The results concern a spectral window of the hopping Hamiltonian itself. In particular one cannot replace the energy shell by a diagonal classical shell just by neglecting the off-diagonal kinetic energy. This issue matters for [the reported high-energy signatures](https://arxiv.org/abs/2503.03712) and the mobility-edge question in [the review](https://arxiv.org/abs/2403.07111).

## 1. A lower bound even at constant width

A uniform composition of $M$ into $m$ sites has factorial moments
$$
 \mathbb E\prod_{i}(n_i)_{\underline{k_i}}=
 \frac{(M)_{\underline{k}}}{m^{\overline k}}\prod_i k_i!,
 \qquad k=\sum_i k_i,
$$
by differentiating the geometric generating functions and extracting the coefficient of degree $M$. The underline and overline denote falling and rising powers. On a segment of $m$ sites, the normalized trace mean is
$$
 \mu(m,M)=U M(M-1)/(m+1)+(M/m)\sum_{i\text{ in segment}}v_i .
$$
At bounded filling the variance is $O(m)$ uniformly. Indeed disjoint diagonal polynomials of degree at most two per site have covariance $O(1/m)$ by the displayed identity. The trace of the hopping squared is the sum of $J^2\mathbb E[n_i(n_j+1)]$ over directed bonds and the mixed term vanishes. The mean boundary occupation is bounded as well. Thus in an eigenbasis of this segment at least half the eigenvectors have eigenvalue within $C_0\sqrt L$ of the mean and both boundary expectations at most $C_0$, with fixed $C_0$ large enough for all fillings up to $2\rho+1$.

We first describe a trimer with $n$ particles, nearly all on the central site $c$. There is a unit vector with energy residual $O(n^{-1/2})$ at
$$
 a_c(n)=Un(n-1)/2+v_c n+2J^2/U
$$
and total endpoint occupation expectation $O(1/n)$. To see this, split by endpoint total $j$. In $j=0$ take the normalized number state $u_0$. If $T$ is trimer hopping and $\Pi_j$ the sector projector, take $u_1=Tu_0/(Un)$ and $u_2=\Pi_2Tu_1/(2Un)$. Normalize their sum. On sectors $j=1,2$ the diagonal energy relative to that of $u_0$ is $-jUn+O(1)$ uniformly. The hopping out of each of the first three sectors has norm $O(\sqrt n)$. Thus $u_j=O(n^{-j/2})$, the two leading off-diagonal residuals cancel, and $\Pi_0Tu_1=(2J^2/U)u_0$. This proves the estimates with uniform constants for $n\ge2$.

Reserve one trimer for the primary site and a succession of pairs of trimers for adjustment, adjoining each other at the beginning of the chain. In pair $j$ put $S_j+k_j$ and $S_j-k_j$ particles, where $0\le k_j\le\lfloor S_j/2\rfloor$. Take
$$
 S_1=\lceil C_1 L^{1/4}\rceil,\qquad
 S_{j+1}=\lceil 5\sqrt{S_j}\rceil
$$
until the first $S_j\le S_*$, retaining that last pair. Here $S_*$ is a sufficiently large constant depending on $W/U$. Above this cutoff the decrease is at least by a factor of two. Thus the number of reserved sites is $O(\log\log L)$ and $\sum_j S_j=O(L^{1/4})$, $\sum_j S_j^{-1/2}=O(1)$. All $S_j$ can be assumed larger than $100+100W/U$ by taking $S_*$ sufficiently large and then $L$ large.

For primary particle number $n$ set $M=N-n-2\sum S_j$, $m$ equal to the length of the unreserved segment, and define
$$
 B(n)=a_c(n)+\sum_j(a_{j,1}(S_j)+a_{j,2}(S_j))+\mu(m,M),
$$
with the indices referring to the corresponding centers. For bounded $u>0$, $B(\lfloor u\sqrt L\rfloor)/L\to U\rho^2+Uu^2/2$, and the increment near $s\sqrt L$ is $Un+O(1)$ since changing $M$ by one changes the mean by a bounded amount. Choose the last $n$ in $[s\sqrt L/2,2s\sqrt L]$ with
$$
 B(n)\le eL-2C_0\sqrt L .
$$
It satisfies $n/\sqrt L\to s$. For every good segment eigenvector replacing the mean by its eigenvalue leaves a positive energy deficit at most $C_2\sqrt L$, with e.g. $C_2=3C_0+3Us+1$ independent of $C_1$. Choose $C_1$ large enough that $UC_1^2/5>C_2$.

Changing $k_j$ from zero adds $Uk_j^2+(v_{j,1}-v_{j,2})k_j$. This reaches at least $US_j^2/5$ and successive upward steps are at most $US_j+2W$. Starting with the first pair, stop just before exceeding the remaining deficit (or at exact equality). This passes a nonnegative residual at most $US_j+2W$ to the next pair, covered by $US_{j+1}^2/5$. The last deficit is bounded independently of $L$. Each good segment eigenvector thereby supplies a trial vector of the full system, tensoring with its own trimer choices.

The norm of $(H-eL)$ on each such vector is bounded by a fixed constant $C_3$. Indeed the sum of trimer residual norms is bounded. For a joining bond the hopping norm is at most
$$
 |J|\left[\sqrt{(1+b_i)b_j}+\sqrt{b_i(1+b_j)}\right]
$$
where $b_i,b_j$ are endpoint expectations, by tensor independence. Summing between neighboring trimers costs $O(\sum S_j^{-1/2}+1)$ and the one or two bulk contacts cost $O(1)$. The vectors are orthonormal because their bulk factors are. Taking $w_*=2C_3$ gives $\operatorname{Tr}P\ge (3/8)\binom{M+m-1}{m-1}$ by spectral Chebyshev. Removing one particle from a composition count multiplies it by $M/(M+m-1)$ at the current counts. Removing one site at fixed particle number also costs only a constant factor at these fillings. As $N-M=s\sqrt L+o(\sqrt L)$ the desired lower bound follows.

## 2. A forbidden region for the diagonal energy

For every fixed small $\delta>0$ we prove
$$
 \omega(1_{D\le(e-\delta)L})\le e^{-c_\delta\sqrt L}. \tag{2}
$$
First $\operatorname{rank}1_{|K|>\epsilon L}\le d_L e^{-b_\epsilon L}$ for every fixed $\epsilon>0$ and all sufficiently large $L$. In a one-particle eigenbasis $K=\sum\kappa_i n_i$ with $|\kappa_i|\le W+2|J|$ and $\sum\kappa_i=o(L)$. Uniform compositions are independent geometric variables of mean $\rho$ conditioned on sum $N$, an event of probability of order $L^{-1/2}$ by Stirling. The independent weighted sum has exponential tails at fixed extensive deviation by the uniform exponential moment and Taylor expansion of the centered log moment generating function. Conditioning preserves the bound with a smaller constant.

Use the seminorm $\|X\|_P=\sqrt{\omega(X^\dagger X)}$. Let $f=f(D)$ be one below $b$, decrease linearly to zero at $b+R\sqrt L$ and vanish above, with $b+R\sqrt L\le(e-\delta/2)L$. For any hopping edge meeting this support the change in $D$ is at most $C\sqrt L$, since every occupation there is $O(\sqrt L)$. The absolute row and column sums of hopping are $O(L)$ by $\sqrt{(1+n_i)n_j}\le(1+n_i+n_j)/2$. Hence $\|[K,f]\|\le C'L/R$ by the row-column bound, and its input columns vanish for $D>b+(R+C)\sqrt L$. Constants here do not depend on $R$.

Since $\|f(H-eL)\|_P\le w_L\|f\|_P$ and $\|(D-eL)f\|_P\ge(\delta L/2)\|f\|_P$, commuting $K$ past $f$ gives
$$
 (\delta L/2-w_L-\epsilon L)\|f\|_P
 \le \frac{C'L}{R}\|1_{D\le b+(R+C)\sqrt L}\|_P+
 C''L\sqrt{\frac{\operatorname{rank}1_{|K|>\epsilon L}}{\operatorname{Tr}P}} .
$$
Here the high kinetic term uses $\|1_{|K|>\epsilon L}fP\|_{\rm HS}^2\le \operatorname{rank}1_{|K|>\epsilon L}$. Choose $\epsilon=\delta/8$ and then $R$ so the first coefficient after division is below $1/2$. The last term after division is exponentially small in $L$ by Section 1. Starting at $b=(e-\delta)L$, one can iterate a positive constant times $\sqrt L$ steps before reaching the cutoff constraint. This proves (2).

## 3. Counting rare configurations

Here is an elementary estimate at speed $\sqrt L$. Use independent geometrics with $\Pr(n_i\ge m)=e^{-\alpha m}$ before conditioning. Mark sites with $n_i>\epsilon\sqrt L$. For any $\eta>0$ and any desired finite $B$, taking $\epsilon$ small enough gives
$$
 \Pr\left\{\sum_{\rm unmarked} n_i(n_i-1)> (2\rho^2+\eta)L\right\}\le e^{-B\sqrt L}.
$$
Indeed for $X=n(n-1)1_{n\le\epsilon\sqrt L}$ use the exponential moment at $b/\sqrt L$, $b\eta>B$, $b\epsilon<\alpha/2$. The quadratic Taylor remainder in its expectation is $O(1/L)$ by domination by a polynomial times $e^{\alpha n/2}$. Likewise the marked total exceeding $a\sqrt L$ costs at most $\exp[-(\alpha-\gamma)a\sqrt L+o(1)]$ for any $0<\gamma<\alpha$, since the single-site moment at $\alpha-\gamma$ for $n1_{n>\epsilon\sqrt L}$ is $1+O(e^{-\gamma\epsilon\sqrt L})$. Both estimates lose at most a polynomial under conditioning.

Off the unmarked exceptional event, $D>(e-\delta)L$ requires the sum of squares of marked rescaled occupations $x_i=n_i/\sqrt L$ to exceed $s^2-2\delta/U-\eta$. Hence the marked sum is at least the square root of this quantity. Using (2), $\operatorname{Tr}(P1_A)\le\operatorname{rank}(1_A)$, and sending $\delta,\eta,\gamma$ to zero proves the matching upper bound in part 1.

For a fixed tolerance $0<r<s/3$, if the maximum is above $s+r$, the marked sum is already above $s+r$. If it is below $s-r$, the sum is at least $\sum x_i^2/(s-r)$. If the second maximum exceeds $r$, the squared sum exceeds $\sum x_i^2+2r^2$ (choose $\epsilon<r$). Each forces a fixed excess over $s$ for small enough $\delta,\eta$. Taking $\gamma$ small, dividing by the lower bound from Section 1 and adding (2) proves part 2.

## 4. Dynamics and scope

A single hop can change the label only if the two largest occupations differ by at most two. Call the corresponding projector $Q$. Part 2 gives $\omega(Q)\le e^{-b\sqrt L}$. Thus $[H,F_i]=[H,F_i]Q$ has $\|\cdot\|_P$ norm at most $O(L)e^{-b\sqrt L/2}$. Duhamel and stationarity prove (1). For each energy eigenvector $\psi$ the analogous bound is $|t|\|[H,F_i]\psi\|$ on the norm of the difference acting on it. Markov's inequality on the sum of squared commutator norms gives the assertion for individual typical eigenvectors, uniformly in time.

The excess energy resides at a site of mesoscopic occupation even at fixed extensive density above the infinite-temperature line. This is separate from the $O(L^2)$ upper band edge. Persistence of this label need not imply loss of transport through the rest of the chain, and the result cannot locate a stable interval of many-body localization.

## 5. A common thermodynamic autocorrelation curve for the upper spectrum

Write $q$ for the iid product state with weights $(1-e^{-\alpha})e^{-\alpha n}$ per site. It is the infinite-temperature state with density fixed in mean, stationary under every number-conserving Hamiltonian used below. In particular it is scalar on each total-number subspace. Take $X_i=f(n_i)$ with $\|f\|_\infty\le1$ and $q(X_i)=0$. For a uniform eigenvector $\psi$ in any energy eigenbasis of the shell define
$$
 C_{\psi,L}(t)=\frac1L\sum_i\langle\psi,X_i(t)X_i\psi\rangle,
 \qquad C_{q,L}(t)=\frac1L\sum_i q(X_i(t)X_i).
$$
For any fixed $t$,
$$
 \lim_{L\to\infty}\mathbb E_\psi |C_{\psi,L}(t)-C_{q,L}(t)|=0. \tag{3}
$$
For iid fields, almost surely $C_{q,L}(t)$ tends to a deterministic $C_\infty(t)$. The same curve results from the normalized trace on the entire fixed-$N$ sector. This statement concerns spatial averages of same-site correlations, without taking a disorder average of the finite chain. The proof follows.

**Transfer at fixed range.** Let $Y_i$ be uniformly bounded number-conserving operators on intervals of any fixed radius about $i$, possibly field dependent. In eigenvector mean absolute deviation,
$$
 L^{-1}\sum_i\langle\psi,Y_i\psi\rangle
 - L^{-1}\sum_i q(Y_i)\longrightarrow0 .
$$
Indeed split into Hermitian parts and color the intervals with a bounded number of colors so intervals in each color are disjoint. Under $q$ a centered sum $B$ of one color has spectral tails beyond $\epsilon L$ bounded by $2e^{-c_\epsilon L}$ by bounded independent concentration. Since $q(N)=\Theta(L^{-1/2})$ for the specified total number (here $q(N)$ denotes its probability), the fraction of the full sector in these spectral tails is exponentially small. Division by $\operatorname{Tr}P/d_L$ preserves this property by Section 1. Now use $|\langle\psi,B\psi\rangle|\le\langle\psi,|B|\psi\rangle$ and average. This also proves the claim for the entire fixed-number sector.

**Mixed tails across a cut.** For diagonal probabilities in the shell we have
$$
 \omega(L^{-1}\sum n_j^2)\longrightarrow s^2+2\rho^2+\rho,\qquad
 \omega(n_{\max}^2/L)\longrightarrow s^2 .
$$
The first follows from $H=D+K$, $\omega(|K|/L)\to0$ by the exceptional-rank estimate, and fixed filling. The second follows from part 2 and the deterministic bound $n_{\max}\le N$. Hence when the labeled largest site is omitted the spatially averaged second moment is uniformly integrable in the large-$L$ limit. In detail its limit is exactly the geometric second moment, and for each fixed cutoff the truncated version converges by fixed-range transfer because omitting one bounded summand costs $O(1/L)$. In addition $\omega(n_{\max}n_{\rm second}/L)\to0$ by part 2.

For any fixed-radius interval $I$ about $i$, and an adjacent exterior site $k$, the spatially averaged expectations of
$$
 (1+N_I)(1+n_k),\qquad N_I=\sum_{j\in I}n_j,
$$
have uniformly negligible tails on $N_I+n_k>M$ as $L\to\infty$ followed by $M\to\infty$. Indeed products involving the largest site contribute $o(1)$ after averaging by the preceding product bound and $\omega(n_{\max}/L)\to0$, since each site is counted only a bounded number of times. Bound remaining products by sums of squares, truncate these at any fixed large cutoff, then use the bounded spatial mean of $N_I+n_k$ to remove the event for the truncated terms. The corresponding claim for $q$ is immediate, and for the full fixed-number sector follows from the uniformly bounded fourth moments in Section 1.

**Comparison of the local dynamics.** Let $X_i^I(u)$ denote the evolution on the isolated radius-$r$ interval. Ignore the $O(r)$ end sites in an open chain, as the correlations are bounded. For a hopping bond $B$ joining $I$ to $k$, put $A=[B,X_i^I(u)]$. As quadratic forms,
$$
 A^\dagger A,\ AA^\dagger \ \le C(1+N_I)(1+n_k).
$$
In each pair of number sectors $(N_I,n_k)$ this follows from the annihilation and creation bounds, because $X_i^I$ preserves $N_I$. Each output sector receives at most two inputs, giving the general bound by Cauchy–Schwarz. Both squared operators commute with $N_I+n_k$. Restricting to $N_I+n_k\le M$ thus gives bounded local operators and the discarded positive tails are controlled by the preceding paragraph. Consequently at each fixed $r,u$ their spatially averaged shell expectations agree with the corresponding $q$ averages up to $o(1)$.

By Duhamel the difference of full and isolated evolutions is an integral of full evolutions of these cut commutators, summed over the two cuts. After multiplication by $X_i$, taking the expectation in $\psi$, absolute values and averaging over sites and eigenvectors costs at most the integral of
$$
 \sum_{\text{two sides}}\left[L^{-1}\sum_i\omega(AA^\dagger)\right]^{1/2},
$$
by stationarity and Cauchy–Schwarz. The analogous bound holds for $q$. For fixed $r$ the mixed-moment bound is uniform in $u$, so the thermodynamic limit in this comparison can use the $q$ bound inside the integral by dominated convergence applied to the difference. The isolated correlation itself transfers by the fixed-range argument.

**Vanishing of the product-state cut error.** For clarity here is a finite-time argument adapted to this unbounded model. See also [Yin and Lucas](https://arxiv.org/abs/2106.09726) for finite-density bosonic propagation. In $I$ clip each hopping separately by sandwiching it with the projector that both endpoint occupations are at most $K_0=\lceil C_4\log(r+2)\rceil$. Write $\widetilde X_i^I$ for the resulting evolution. Clip the cut bond likewise to $\widetilde B$. Each clipped hopping has norm $O(K_0+1)$ and each difference has $q$-weighted Hilbert–Schmidt norm $O(e^{-cK_0})$ by the two geometric tails. Here $\|Y\|_{2,q}^2=q(Y^\dagger Y)$. Number-conserving bounded multipliers cost at most their norm on either side since $q$ is scalar at fixed total number. Duhamel and stationarity give
$$
 \|X_i^I(u)-\widetilde X_i^I(u)\|_{2,q}\le C |u| r e^{-cK_0}.
$$
In the commutator first replace $B$ by $\widetilde B$ at cost $O(e^{-cK_0})$ in this norm. Replacing the evolved observable then costs $O((1+K_0)|u|r e^{-cK_0})$.

For the clipped commutator use the bounded-interaction path estimate
$$
 \|[\widetilde B,\widetilde X_i^I(u)]\|
 \le C(1+K_0)\sum_{p\ge r}
 \frac{(C(1+K_0)|u|)^p}{p!}.
$$
One way to see this is to remove the on-site dynamics by a product rotation, preserving bond supports and norms. For an initial observable supported on a set $S$, differentiate its evolved commutator with the fixed test bond. Only interactions meeting $S$ enter the derivative of the evolved observable. Jacobi's identity splits the result into a norm-preserving commutator acting on the evolved commutator itself and source terms bounded by twice the initial observable norm times the evolved bond commutators. Integration and iteration start at a single site and then follow overlapping bonds, with at most three choices per step. The terminal commutator at time zero requires reaching the cut. This proof also holds for the time-dependent rotated bonds, taking suprema over initial unit observables of each support in the recursion. One may work on finite on-site truncations and then take their union on fixed total-number sectors.

Thus for sufficiently large $C_4$ the cut errors vanish uniformly for bounded $u$ as $r\to\infty$. This proves (3) by taking $L\to\infty$ first for fixed $r$. For iid fields the averaged isolated $q$ correlations at each fixed $r$ converge almost surely by the law of large numbers on disjoint colors. This holds simultaneously on compact time intervals by equicontinuity at fixed $r$ (the first derivative is bounded in $\|\cdot\|_{2,q}$ by the commutator with $X_i$ at time zero). The uniform cut estimate makes these limits Cauchy as $r$ increases, proving existence of $C_\infty$. The same comparison applies to the full fixed-number trace using the moment bound already noted.

**Order of limits and a test for diagonal memory.** For each $T>0$, stationarity and positivity give
$$
 \frac1L\sum_i|\langle\psi,X_i\psi\rangle|^2
 \le\frac1{T^2}\int_0^T\!\!\int_0^T C_{\psi,L}(t-u)\,dt\,du .
$$
This is the squared time-average bound obtained by Cauchy–Schwarz for each spinless boson site. Take the eigenvector expectation and send $L\to\infty$ at fixed $T$ using (3) and bounded convergence. If the same double average of $C_\infty$ tends to zero as $T\to\infty$, the left side vanishes in eigenvector probability. Therefore a positive diagonal-memory diagnostic of this kind **anywhere** above $e_\infty$ requires persistence of infinite-temperature memory. Neither pointwise equilibration of a singled-out site nor interchange of the size and time limits is asserted. A common bounded local autocorrelation curve and a long-lived high-occupation label are compatible because the latter is a global observable.

Run `python -I -B check.py` with NumPy. [Output](output.txt) tests the trimer algebra, composition mean and moving-label support on small rings. These computations are independent checks of ingredients. The uniform estimates are proved above.
