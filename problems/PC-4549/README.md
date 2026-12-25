# PC-4549 | Excluding bulk memory by quasiperiodic repetitions in dimension two and above

**Partial result.** For one arithmetic class of deterministic potentials I give a quantitative sufficient condition excluding all local time-averaged memory in interacting fermionic models obtained by a finite-depth change of variables. The underlying hopping is genuinely $d$-dimensional and the potential may be nonseparable and arbitrarily strong. Reducibility of the interaction is essential to this argument. This does not decide stability in general interacting systems.

## 1. Class and result

Work on $\mathbb Z^d$, $d\ge2$. Start with
$$
 (A u)(x)=\sum_{i=1}^d t_i[u(x+e_i)+u(x-e_i)]+
 F(\phi+\Omega x)u(x)
$$
where $t_i>0$, $F$ is a real Lipschitz function on a finite-dimensional unit torus, and $\Omega$ is a real matrix. Set $B=2\sum_i t_i+\|F\|_\infty$ and order the axes so $t_1$ is largest. Assume there are integer matrices $P_q$ along some $q\to\infty$ with
$$
 \|\Omega-P_q/q\|\le e^{-b q^d},\qquad b>2\log(2B/t_1). \tag{1}
$$
This is a very rapid simultaneous approximation condition. For instance take $\Omega=\alpha\,1_d$ with $1_d$ the identity matrix, $\alpha=\sum_j 1/q_j$ and each $q_{j+1}$ a multiple of $q_j$ larger than $\exp(q_j^{2d})$. This gives an irrational example satisfying (1) for any fixed bounded amplitude. One may include both individual cosines and mixed products in $F$.

Use one spinless fermion mode per site, second quantize $A$ and conjugate by any fixed bounded-depth, finite-range, even, number-preserving circuit. For example
$$
 U=\prod_{\langle xy\rangle}\exp(i\theta n_xn_y)
$$
has commuting gates schedulable in finitely many layers. Conjugation multiplies a hopping by phases depending on the difference between the occupations of the two endpoints' other neighbors, since the joint endpoint occupation is unchanged. Thus generic $\theta$ gives actual correlated hopping terms, while the on-site potential is unchanged. All interactions have fixed finite range. The dynamics is isolated and autonomous.

Use the infinite-temperature trace, or the circuit image of a grand canonical free Gibbs state at any finite inverse temperature and chemical potential. Denote the resulting state by $\omega$ and denote the infinite-volume dynamics by $\tau_t$. For all fixed local observables $X,Y$ centered in this state,
$$
 \lim_{T\to\infty}\frac1T\int_0^T|\omega(\tau_t(X)Y)|^2dt=0. \tag{2}
$$
In particular the time-invariant component of every centered local observable has zero norm in the state representation. For some $\sigma>0$ and $c>0$, at the selected times $T_q=e^{\sigma q^d}$ the left side before taking the limit is bounded by $C_{X,Y}e^{-cq}$. This estimate is uniform in phase for supports near the origin. The infinite system is taken first. The interval lengths can have very large gaps.

## 2. Spectral mass in a periodic approximant

Replace $\Omega$ by $P_q/q$ to get $A_q$. Fourier transformation across cells of side $q\ge3$ gives a direct integral of $Q=q^d$ dimensional Hermitian matrices $A_q(\theta)$, with seam phases $e^{i\theta_j}$ on forward hoppings and their conjugates on backward hoppings. Fix all angles except the first and write $z=e^{i\theta_1}$, $r=q^{d-1}$. In
$$
 \det(A_q(\theta)-E)
$$
the maximal Laurent degree is $r$, with coefficient of modulus $t_1^Q$. Indeed the exponent counts net first-axis seam crossings in a permutation. Multiplying it by $q$ gives the total signed first-axis displacement, since the sum of the unwrapped final coordinates equals the sum of the initial coordinates for a permutation. Its maximum $Q$ forces every row to take the forward first-axis hopping. This is one permutation. The same argument holds for the lowest exponent.

Every fiber has norm at most $B$. If a fiber has an eigenvalue in $[E-\eta,E+\eta]$ with $|E|\le B$, its determinant there at $E$ has modulus at most $\eta(2B)^{Q-1}$. Multiplication by $z^r$ gives a polynomial of degree $2r$ with the leading modulus just computed. Hence $z$ must be within
$$
 s_q=\left(\frac{\eta(2B)^{Q-1}}{t_1^Q}\right)^{1/(2r)}
$$
of some root. A disk of radius $s_q<1/2$ meets the unit circle in normalized length at most $C s_q$. Integrating the other angles yields, at every site $x$,
$$
 \langle x|1_{[E-\eta,E+\eta]}(A_q)|x\rangle\le C r s_q .
$$
Here each Bloch fiber of a site vector has norm one. The bound uses no control of separations between different bands.

Choose $\log(2B/t_1)<\sigma<b/2$. For every fixed $C_0$, taking $\eta=C_0/T_q$ makes $r s_q\le C e^{-cq}$ for large $q$. Intervals at the edge of the spectrum may be recentered inside $[-B,B]$ by doubling their width.

## 3. Transfer to the exact operator

For $|t|\le 2T_q$, Duhamel gives
$$
 \|(e^{-it A}-e^{-it A_q})|x\rangle\|
 \le C e^{-bQ}\big(|t|(1+|x|)+t^2\big).
$$
The potential difference at $y$ is bounded by $C e^{-bQ}|y|$. Each coordinate position operator has bounded commutator with the hopping, so the root mean square distance of the evolved site vector from its initial site is $O(|t|)$. This follows by integrating the commutator, first on truncated Lipschitz coordinates and then by monotone convergence. The displayed error is exponentially small in $Q$ for fixed $x$.

For either spectral measure at site $x$, integrate the kernel
$$
 K_T(\lambda-E)=
 \left|\frac1T\int_0^T e^{it(\lambda-E)}dt\right|^2 .
$$
It is bounded below by a positive constant for $|\lambda-E|\le 1/T$, and bounded above by $\min(1,4/[T(\lambda-E)]^2)$. The periodic kernel integral at $T=T_q$ is $O(e^{-cq})$ by summing unit-width bins in the variable $T(\lambda-E)$ using Section 2. The difference of kernel integrals is bounded by the Duhamel error, since the time weight is a normalized triangle on $[-T,T]$. We obtain for the exact measure $\mu_x$
$$
 \sup_E\mu_x([E-T_q^{-1},E+T_q^{-1}])\le C_x e^{-cq}. \tag{3}
$$
In particular there is no point spectrum.

This is related to [Gordon and Nemirovski, Theorem 3.1, pp. 7–8](https://www2.isye.gatech.edu/~nemirovs/IMRN_no_l2_eigenfunctions.pdf#page=8), who exclude eigenvalues for appropriate multidimensional periodic approximations. Here the restriction to approximations valid on very large boxes comes from frequency arithmetic. For example, for unit hopping, simply inserting the Lipschitz approximation into their sufficient condition uses an exponent above $2d\log(2\|F\|_\infty+4d-1)$ in (1). The determinant and triangular-kernel argument uses $2\log(2\|F\|_\infty+4d)$ and also bounds the actual spectral mass at selected resolutions. The hypotheses on general approximate potentials are different.

## 4. From (3) to many-body memory

For a unit vector $y$ in the one-particle space and any Borel function $f$ with $|f|\le1$, put $u(t)=\langle x|e^{-itA}f(A)|y\rangle$. The spectral measure in this matrix element has total variation at most one by Cauchy–Schwarz on partitions. Its variation on any interval $I$ is at most $\sqrt{\mu_x(I)}$ by the same argument. The average of $|u(t)|^2$ on $[0,T]$ is at most four times its average with normalized triangular weight on $[-2T,2T]$. Expanding the square gives the kernel $K_{2T}(\lambda-\lambda')$. By the same bin summation and (3) this is bounded by $C_x e^{-cq/2}$ at $T=T_q$. For arbitrary $T\to\infty$, dominated convergence in the double spectral integral gives zero since the measure has no atoms.

Undo the circuit. Both observables then become finite polynomials in creations and annihilations on fixed supports. In the free Gibbs state the covariance is $f(A)$ for $f(s)=(1+e^{\beta(s-\mu)})^{-1}$, including $1/2$ for the trace. Wick expansion follows by diagonalizing finite-volume $A$ and taking the limit, since continuous functions on $[-B,B]$ are uniformly approximable by polynomials. This argument also gives the infinite-volume correlations at each fixed time. Terms without a contraction between the two observables cancel by centering. Every remaining term has at least one factor of the form just estimated or its conjugate, with $f$ or $1-f$. All other factors are bounded. This proves (2) and the quantitative bound with a reduced $c$.

Taking $Y=X^\dagger$ and using stationarity shows the centered time average converges to zero in state norm, by integrating the two-time correlation over a square. For any ensemble of initial states averaging to $\omega$, the ensemble mean square of the deviations of their time-averaged expectations is bounded by this same squared norm, by positivity. This applies for example to unbiased occupation-product inputs at infinite temperature, where almost every input has the same bulk particle and energy densities in the translation-ergodic quasiperiodic example. Indeed occupations obey the strong law, diagonal energy terms have independent bounded sampling fluctuations and their spatial mean converges by irrational rotation. In the correlated-hopping example every hopping has zero diagonal expectation. Thus the conclusion suppresses typical local memory even with these ordinary densities fixed in the limit.

## Boundary of the result

The [two-dimensional experiments](https://arxiv.org/abs/2508.20699), [configuration-space study](https://arxiv.org/abs/2601.01309) and [review](https://arxiv.org/abs/2403.07111) concern a broader question. This exclusion is for a special class of interactions with a known change of variables. It is an obstruction to localization at the specified Hamiltonians themselves, so a localized phase stable at those points is also excluded. It says nothing about every nearby generically interacting point. It does not treat random thermal avalanches, ordinary Diophantine frequencies or the existence of a stable higher-dimensional example.

Run `python -I -B check.py` with NumPy. [Output](output.txt) checks the extremal Laurent coefficient for nonseparable cells in two and three dimensions and the spectral kernel identity. No inference of a late-time plateau uses these sizes.
