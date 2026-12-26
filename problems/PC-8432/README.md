# PC-8432 · A subpower peak and necessary high-density passages for the onsite Kerr chain

Consider the reciprocal equation on $\mathbb Z$ in the question, with $W>0$, $J\ne0$ and any fixed real $g$. The initial data are $\delta_0$. Write $\rho_x=|\psi_x|^2$, $M(t)=\max_x\rho_x(t)$ and
$$
 m_2(t)=\sum_x x^2\rho_x(t)-\left(\sum_x x\rho_x(t)\right)^2.
$$
The norm is one. This note gives an almost-sure obstruction to a class of asymptotic spreading laws. **Whether the centered width itself stays bounded remains open here.**

## Results

For almost every potential, for every $\epsilon>0$,

$$
 \lim_{t\to\infty} t^\epsilon M(t)=\infty . \tag{1}
$$

There is a stronger spatial statement which does not follow from (1). For any $\epsilon,D>0$ there is $C<\infty$ such that for all sufficiently large dyadic $T$, let $L_T=\lceil C\log^2 T\rceil$. If a length-$L_T$ interval $I=[a,b]\subset[1,T^2]$ satisfies
$$
 \sup_{0\le t\le T}\ \max_{x\in I}\rho_x(t)\le T^{-\epsilon},
$$
then
$$
 \sup_{0\le t\le T}\ \sum_{x>b}\rho_x(t)\le T^{-D}. \tag{2}
$$
The reflected statement holds to the left. Thus even transmission of an inverse power of mass by time $T$ requires a transient peak above $T^{-\epsilon}$ in **every** intervening interval of this length. The times of the peaks need not coincide. Simultaneity in the two positive exponents follows using countably many smaller rational $\epsilon$ and larger rational $D$.

For example, if there exist random finite $A$ and $\delta>0$ such that
$$
 \sup_{t\ge0}\rho_x(t)\le A(1+|x|)^{-\delta},
$$
then almost surely for every $\alpha>0$,
$$
 \sup_{0\le s\le T} m_2(s)=o(T^\alpha). \tag{3}
$$
This implication allows a persistently intense central core. By itself, the power envelope with a small $\delta$ would not even bound a very low spatial moment. Equivalently, positive-power growth along a subsequence requires peaks at unbounded distances that violate **every** such spatial power envelope.

The disorder and nonlinear coupling are held fixed as $T$ grows. The argument uses finite-order normal forms in selected intervals where the dynamics themselves are dilute. It needs no global perturbative expansion or a priori smallness of $g$.

## 1. Finite-interval spectral estimates

In this section use units $|J|=1$, a staggering of the field if needed, and rescale the potentials accordingly. All constants can depend on this fixed rescaled disorder. On an interval of $l$ sites write $H$ for the real Dirichlet Jacobi matrix (off-diagonal entries one) with independent uniform potentials, and $(E_j,u_j)$ for its real normalized eigenpairs. These eigenvalues are simple by the second-order recursion.

For every fixed integer $p\ge2$ there exist constants $B,\mu>0$ such that with probability at least $1-l^{-3}$ for large $l$,

1. Each mode has a center $c_j$ with $|u_j(x)|\le l^B e^{-\mu|x-c_j|}$.
2. For each nonzero integer vector $k$ with $\|k\|_1\le 2p$,
$$
 \left|\sum_j k_j E_j\right|\ge l^{-B}. \tag{4}
$$

We give details of both inputs. Simple level spacing alone would not establish (4) for higher combinations.

### Localization and level spacing

For an interval of energies $I$, spectral averaging at site $j$ gives
$$
 \mathbb E_{V_j}\langle e_j,1_I(H)e_j\rangle\le C |I|.
$$
Indeed the diagonal resolvent is $(V_j-z-b(z))^{-1}$ with $\operatorname{Im} b(z)\ge0$ for $\operatorname{Im} z>0$. The integral of its imaginary part over all real $V_j$ is $\pi$. Use the density bound and the spectral formula. The same inequality for Borel sets follows by domination of measures. For $N_I=\operatorname{Tr}1_I(H)$ interlacing gives $N_I-1\le N_I(H^{(j)})$ after deleting site $j$. Multiply by the site spectral weight and sum. Applying averaging twice gives $\mathbb E N_I(N_I-1)\le C l^2 |I|^2$. Cover the fixed spectral range with overlapping intervals of length $2h$. The minimum spacing is below $h$ with probability at most $C l^2 h$.

For the eigenfunction estimate use [Bucaj et al., Proposition 3.6 and positivity and continuity of the Lyapunov exponent](https://arxiv.org/pdf/1706.06135). For fixed energy in the compact spectral range and any deterministic unit vector, a length-$s$ transfer product grows on this vector by at least $\exp(c s)$ except with probability $C e^{-c' s}$, uniformly in the energy and the initial vector. The spectral range here is the potential support plus $[-2,2]$.

For $i<j$, start the Dirichlet solution at the left endpoint. At fixed energy normalize the pair of values at $(i,i-1)$ to unit length. The direction depends only on potentials left of $i$. Propagate to $(j,j-1)$, using potentials $i,\ldots,j-1$. The random bad set of energies where growth fails is independent of $V_j$ and has expected length at most $C e^{-c'(j-i)}$. At a good eigenvalue, $|u_k(i)|\le e^{-c(j-i)}$ since the norm of the output pair of the normalized eigenfunction is at most one. The sum of $|u_k(i)u_k(j)|$ over these modes is at most $\sqrt l\,e^{-c(j-i)}$. For the bad eigenvalues use Cauchy–Schwarz and spectral averaging at $j$ to bound the expectation of their sum by $C e^{-c'(j-i)/2}$. Thus with failure probability $O(l^{-5})$, simultaneously all products are bounded by $l^A e^{-\mu|i-j|}$ for large fixed $A$ and small $\mu>0$, by Markov and a union bound. Take the largest component as center and use $|u_k(c_k)|\ge l^{-1/2}$.

### A local argument against cancellation of eigenvalue derivatives

Fix the number $m\le 2p$ of distinct modes and nonzero integer coefficients $k_1,\ldots,k_m$ of size at most $2p$. At a site $x$ the derivative of $F=\sum k_j E_j$ with respect to $V_x$ is
$$
 G_x=\sum_{j=1}^m k_j u_j(x)^2. \tag{5}
$$
We first prove that for some fixed $A_p$ the event
$$
 \min_{i\ne j}|E_i-E_j|\ge l^{-10},\qquad
 \max_x |G_x|\le l^{-A_p}
$$
for **any** choice of the modes and coefficients has probability $O(l^{-5})$. The mechanism is a finite-block test on all solutions, including ones whose initial data depend on the tested potentials.

Write a forward recursion with possible energies $\lambda_j$ in the spectral range, starting pairs $(v_j(0),v_j(-1))$ in $[-1,1]^2$, and assume at least one specified pair has norm at least $l^{-1/2}$. Assume mutual energy separations at least $l^{-10}$. Temporarily treat these $3m$ parameters as deterministic. In any fixed finite number of steps the distinguished pair keeps norm at least $c l^{-1/2}$, since the transfer matrices and their inverses have bounded norms. Here and below constants can depend on the finite number of steps.

Consider a block of $m+1$ fresh potentials beginning at position $s$. Conditional on earlier potentials, at $a=s$ or $a=s+1$ the distinguished scalar has absolute value at least $c' l^{-1/2}$. The choice can be made before seeing the new block. If $|v_j(s)|$ is too small relative to the norm of the distinguished pair, $|v_j(s+1)|$ is large for **every** value of the next potential by the recursion. In that case first reveal $V_s$. In either case the following $m$ potentials beginning at $a$ are still independent.

The polynomial $G_{a+m}$ in those $m$ variables has some coefficient of absolute value at least $c'' l^{-b_m}$, $b_m=1+10(m-1)$. To see this, set $V_a=y$ and all subsequent $m-1$ variables equal to $z$. In the coefficient of $y^2$ one obtains
$$
 \sum_{j=1}^m k_j v_j(a)^2\, P_{m-1}(\lambda_j-z)^2,\quad
 P_0=1,\quad P_1(X)=X,\quad P_r(X)=XP_{r-1}(X)-P_{r-2}(X).
$$
The coefficients in descending powers of $z$ through order $m-1$ are an invertible triangular transform of the moments $\sum k_j v_j(a)^2\lambda_j^q$, $0\le q<m$. The diagonal entries up to signs are $\binom{2m-2}{q}$. Lagrange interpolation of the indicator of the distinguished energy on these $m$ points has coefficients bounded by $C l^{10(m-1)}$. Thus some moment has the required size. Identifying equal variables adds only a fixed number of coefficients. The argument includes $m=1$.

For polynomials of fixed degree $d$ on a fixed product of uniform intervals, a coefficient of size $b$ implies
$$
 \mathbb P(|P|\le h)\le C(h/b)^\nu,\qquad 0<h<b,
$$
with some $\nu>0$ depending only on degree and dimension. In one variable choose $d+1$ points separated by a fixed multiple of the length of the sublevel set, and interpolate to bound all coefficients by $C h$ times the inverse $d$-th power of that length. Induct in dimension by viewing a coefficient polynomial in the remaining variables and separating at magnitude $\sqrt{bh}$. This proves the stated power estimate without a distribution assumption on the eigenvalues themselves.

Take $A_p>\max_m b_m+1$. For fixed parameters, having all the tested $G$ values below $2l^{-A_p}$ throughout $K$ successive disjoint blocks has probability at most
$$
 C_K\, l^{-K\nu(A_p-b_m)}
$$
by successive conditioning. Choose $K$ fixed sufficiently large. All recursions in this fixed window have uniformly bounded parameter derivatives (the bounds can grow with $K$). Cover the permitted parameter set by a net *in that set* of mesh $c_K l^{-A_p}$ and cardinality at most $C_K l^{3mA_p}$. A violation at any parameters implies the doubled-threshold violation at some net point. Choose $K$ so the power after this union bound exceeds 7 for every $m$. There are finitely many coefficient lists. For actual eigenvectors take a site where the first selected mode has maximum absolute value, and orient the window toward the longer side of the interval. A union over at most $2l$ choices of site and direction proves the claim. This use of the net avoids treating the random eigenvalues or boundary data as independent of the same potentials.

### Small divisors

By the spacing estimate we can discard minimum gaps below $l^{-10}$ with probability $O(l^{-8})$. Fix a list of ordered eigenvalue indices, coefficients and a coordinate $x$. Condition on all other potentials. Split the $V_x$ axis within its bounded support into intervals of length at most $c_p l^{-10-A_p}$ with $O_p(l^{10+A_p})$ intervals. In each interval containing a point with gaps at least $l^{-10}$ and $|\partial_x F|\ge l^{-A_p}$ the gaps stay at least half that size by eigenvalue Lipschitz continuity. There $|\partial_x^2F|\le C_p l^{10}$ by the reduced-resolvent formula for a simple eigenvalue. With $c_p$ small, the derivative has constant sign and magnitude at least $l^{-A_p}/2$ throughout that interval. So $|F|\le l^{-B}$ occupies length at most $4l^{A_p-B}$ per such interval. Summing over at most $C_p l^{2p+1}$ index and coordinate choices, and choosing $B$ sufficiently large, proves (4) with the stated joint probability.

## 2. A positive mass observable at one cut

Let $\Lambda=[a,b]$ be a box of odd length $l$ satisfying §1, with cut at its midpoint. Use $z_j=\sum_x u_j(x)\psi_x$ for the modal variables in the box. We use finite formal Taylor polynomials at $\psi_\Lambda=0$. The only estimates needed are at a fixed order $2p$. Constants $C,A,c>0$ in this section can depend on that order and the fixed parameters, and can change between inequalities.

There are polynomials $w_j(z,\bar z)=z_j+O(z^3)$ through degree $2p-1$ such that for the isolated Dirichlet box

* $\frac d{dt}|w_j|^2$ has no terms of degree at most $2p$,
* $\sum_j|w_j|^2=\sum |z_j|^2$ through degree $2p$,
* each coefficient of $w_j$ for input indices $i_1,\ldots,i_d$ is bounded by
$$
 C l^A\exp\{-c\,\operatorname{diam}(c_j,c_{i_1},\ldots,c_{i_d})\}. \tag{6}
$$

Here is the construction. Diagonalize the quadratic energy $\sum E_j |z_j|^2$. The quartic coefficients are $g/2$ times sums of products of four eigenfunctions at a common site. They obey the analogous diameter estimate by exponential localization. Induct over degrees $4,6,\ldots,2p$. At degree $d$, split into monomials $z^\alpha\bar z^\beta$ with $\alpha=\beta$ and those with $\alpha\ne\beta$. For the latter solve the homological equation by division by $\pm i(\alpha-\beta)\cdot E$ to cancel them by a formal Hamiltonian Lie transform. The sign is fixed by taking the bracket with the quadratic Hamiltonian to be the negative of that term. The divisor is bounded below by (4). Conjugate pairs give a real generator. Every generator is gauge invariant, so all the formal changes preserve total modal mass. Later bracket corrections to lower already-normalized terms have higher degree. This leaves a polynomial in the actions through degree $2p$ in the new coordinates. Taking those coordinates as functions of the original ones and keeping terms through degree $2p-1$ gives the first two properties. Discarded terms in the coordinates have degree at least $2p+1$ and do not affect squared actions through degree $2p$.

A Poisson bracket contracts one shared mode from two lists. The sum of their diameters bounds the diameter of the joined list, even when the shared index disappears. Summing the shared index costs at most a factor $l$. Applying this argument also to the Lie series starting at $z_j$, carrying along $j$ as the output label, proves (6). There are only a bounded number of brackets at fixed degree. These are polynomial identities with polynomial-in-$l$ bounds, not an infinite-order convergence assertion.

Split the modes at the midpoint by their centers, assigning a tie to either fixed side. Put $Q_\pm=\sum_{j\ \mathrm{on\ that\ side}}|w_j|^2$. These are genuine nonnegative polynomials, **including** their terms above the normal-form order. Write $Q_\pm^{\le}$ for their truncations through degree $2p$. Then
$$
 Q_-^{\le}+Q_+^{\le}=\sum_{x\in\Lambda}\rho_x .
$$
By (6) and the mode-to-site expansion, every coefficient of $Q_+^{\le}$ containing a field or conjugate at $a$ is bounded by $C l^A e^{-cl}$: some output center in the right half is connected to $a$ via a chain of overlaps of total length at least $(l-1)/2$. The corresponding statement holds at $b$ for $Q_-^{\le}$. More explicitly, a factor from an input mode $i$ evaluated at $a$ contributes $e^{-\mu |c_i-a|}$ and (6) contributes $e^{-c|c_j-c_i|}$. The sums over mode labels are polynomial in $l$. Therefore at $b$ the derivative of $Q_+^{\le}$ agrees with that of the full box mass up to exponentially small coefficients, and similarly on the left.

For the actual coupled chain consider the right mass
$$
 \mathcal Q_+=Q_+ +\sum_{x>b}\rho_x.
$$
Set $d_\Lambda(t)=\max_{x\in\Lambda}\rho_x(t)\le1$. Then
$$
 |\dot{\mathcal Q}_+|
 \le C l^A\left(e^{-cl}+d_\Lambda^{\,p+1/2}\right). \tag{7}
$$
Indeed the isolated bracket starts at degree $2p+2$, contributing at most $C l^A d_\Lambda^{p+1}$. At the boundaries, the extra terms in $\dot\psi_a,\dot\psi_b$ from the neighboring sites are bounded by $|J|$. For the truncated part, full mass flux at $b$ cancels the exterior tail derivative by the continuity equation, with exponentially small errors at both ends as just shown. For the higher part of $Q_+$ the derivatives start at degree $2p+1$, giving the displayed power. The estimate includes sums of polynomially many monomials. This step is why positivity can be used even for mass much smaller than the size of the leading correction. An additive $O(d_\Lambda^2)$ uncertainty at the observation time would not suffice for (2).

There is a two-box version. Place disjoint such boxes $\Lambda_1,\Lambda_2$ to the left and right of a finite central interval $S$ filling their gap. Put
$$
 \mathcal Q_S=Q_{+,1}+\sum_{x\in S}\rho_x+Q_{-,2}.
$$
It is nonnegative, dominates the true mass in $S$, and its derivative is bounded by the sum of the two right sides of (7). This follows by the same two flux cancellations and uses no dilution condition in $S$ itself. Also $Q_\pm\le C l^A d_\Lambda$ directly from their polynomial expansions.

## 3. Selection and consequences

The equation is globally well posed on $\ell^2$ by local Lipschitz continuity and conservation of norm. For a bound outside the transport region, differentiate $\sum_x e^{|x|}\rho_x$ with the exponent first truncated above. The diagonal terms cancel and the hopping terms are bounded by $C_J$ times this sum using $2ab\le a^2+b^2$ and the bounded adjacent weight ratios. Hence
$$
 \sum_x e^{|x|}\rho_x(t)\le e^{C_J t}.
$$
In particular $\sum_{|x|\ge T^2/2}(1+x^2)\rho_x(t)$ is superpolynomially small uniformly for $0\le t\le T$.

Fix $\epsilon,D>0$. Choose $p$ with $\epsilon(p+1/2)>D+2$, then an odd box size $l$ comparable to $A_0\log T$, with $A_0$ large enough for the exponential in (7). In a box where $d_\Lambda\le T^{-\epsilon}$ throughout any subinterval of $[0,T]$, the integral of the right side of (7) over that subinterval is at most $T^{-D}/4$ for all sufficiently large $T$.

Almost surely, eventually along dyadic $T$, **every** interval of length $L_T$ inside $[-T^2,T^2]$ contains a good box. Indeed it contains at least $\lfloor L_T/l\rfloor$ disjoint candidates. Their goodness events are independent, with failure probability at most $l^{-3}$ each. Even after a union bound over $O(T^2)$ interval starts the failure probabilities are summable. These are properties of the disorder and hold regardless of where the packet moves.

For (2) use one such box inside $I$. Initially $\mathcal Q_+=0$ and (7) bounds its change. Positivity proves (2). For (3) choose cuts just beyond $\pm T^\eta$ for any small $\eta>0$. The hypothesis gives dilution there with $\epsilon=\eta\delta/2$. Use (2) with $D>5$, multiply the leaked mass inside $[-T^2,T^2]$ by $T^4$, and use the far-tail estimate outside. The resulting launch-centered second moment is at most $(T^\eta+O(L_T))^2+o(1)$, which suffices by taking $2\eta<\alpha$. Dyadic monotonicity of the running supremum and a countable choice of rational exponents give the claimed quantifiers.

For (1), suppose at some $t\le T$ that $M(t)\le T^{-2\epsilon}$. Let $s<t$ be the last time with $M(s)=T^{-\epsilon}$. This exists because $M(0)=1$ and the maximum is continuous. A maximizing site $x$ at $s$ lies within $[-T^2/2,T^2/2]$ by the tail estimate. Take one good box each within the $L_T$ sites immediately to the left and right of $x$, so $x\in S$ and $|S|\le 2L_T+1$. Use the two-box estimate with $D>\epsilon+1$. Throughout $[s,t]$ both boxes are dilute. At $s$, $\mathcal Q_S\ge T^{-\epsilon}$. At $t$,
$$
 \mathcal Q_S\le (2L_T+1+2Cl^A)T^{-2\epsilon}=o(T^{-\epsilon}).
$$
The allowed change is at most $T^{-D}/2$, a contradiction. Thus $M(t)>T^{-2\epsilon}$ for all $0\le t\le T$ eventually along dyadic $T$. Let $\epsilon$ run through arbitrarily small positive rationals to obtain (1).

## Scope, related work and tests

* [De Roeck et al.](https://arxiv.org/abs/2502.02344) obtained a subpower maximum result for disordered anharmonic chains with quartic intersite coupling and suppressed harmonic hopping. Their discussion motivates moving to localized normal modes. Here the chain has nonzero fixed harmonic hopping and onsite Kerr interaction. The finite-interval combination estimate, control of the external flux and positivity at an arbitrarily small transmitted mass are central to the extension.
* [Wang and Zhang](https://arxiv.org/abs/0805.3520) develop spatial normal-form barriers. [Mi et al.](https://arxiv.org/abs/2612.26818) address bounded second moments on super-polynomial time scales as small parameters vanish. The power-envelope hypothesis in (3) is a restriction on trajectories at fixed parameters. The [withdrawn diffusion-bound preprint](https://arxiv.org/abs/2008.10171) is not used.
* A strong central peak can coexist with very small mass at very large distance. The results restrict the intervening transport history, but do not decide if the required succession of high-density passages actually occurs, or whether the centered variance is unbounded with positive probability. No bound on the observed finite-time subdiffusive exponent is inferred.

Run `python -B -I -X utf8 check.py` with NumPy. The tests verify the local polynomial moment identity exactly, compare the eigenvalue derivatives to finite differences, and explicitly construct the first nontrivial dressed action and its isolated residual for a small interval. [Output](check_output.txt) · [Research log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
