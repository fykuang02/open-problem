# The radial bound from neutral tests at fixed particle number

This proof follows the reference-operator argument of Jiewen Wang, [#6249, v5, Sections 3–5](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/proof.md) and [the balanced supplement](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/balanced.md). We give a direct argument using an extreme maximizer, central perturbations and finite moment matrices. In particular no disintegration theorem, ensemble equivalence or a priori clustering assumption is needed.

## 1. Statement

Use the [rotation notation](ROTATION.md), $W_0=\sum_i w_i$, $\mathrm{Rad}=\sum_i w_i\tau_i Q$ and $\delta B=[H,B]$ for any local observable. The interaction has finite range so this last expression stabilizes on large tori. We work on the compact temperature strip of the [main proof](../README.md). Write $b_*(T)=16T/(\pi\lambda)$ and assume its verified strict certificate bound $0<\kappa(T)<b_*(T)$ throughout this strip.

At fixed $N$ include **all** spin projections in the trace and let $\langle\cdot\rangle$ denote the state with density proportional to $g(\widehat S)e^{-H_b/T}$. Use either $g=1$ or

$$
g(s)=\frac{K}{2s+K}\exp[-(m-s)_+/K].
$$

Here $m\ge0$ is an allowed absolute spin projection and $K\ge1$. We claim that

$$
\langle\mathrm{Rad}\rangle \le b_*(T)W_0+C .
\tag{1}
$$

This holds for $g=1$ and also for one sufficiently large fixed $K$ simultaneously for all $m$. The constant is independent of the size, counts, $b$, temperature in the strip and separation. The fixed-$N$ correlation estimate resulting from (1) also implies its grand canonical counterpart by averaging the original correlations over $N$ with their positive normalized Gibbs weights.

## 2. Neutral tests and passage to the limit

Use the finite quadrature of the certificate with parameters $0<s_j<1$, $v_j>0$, $v_0>0$ and error $\eta_0$ satisfying

$$
-\log z+\eta_0\ge
v_0(1-z)+\sum_j v_j(1-z)/(1-s_j+s_jz)
\qquad(z>0).
$$

This is the scalar test run by the quadrature routine. Denote expectation in a state by $\omega$, and put $P(B)=\omega(B^\dagger B)$ and $R(B)=\omega(BB^\dagger)$. For real $x$ define

$$
\begin{aligned}
\Lambda_x(B,\mathbf Z)
={}&(x-\eta_0)P(B)+v_0[P(B)-e^x R(B)]\\
&+\sum_j \frac{v_j}{s_j}\left[
2\operatorname{Re}\omega(Z_j^\dagger B)-P(B)
-(1-s_j)P(Z_j)-s_j e^x R(Z_j)\right].
\end{aligned}
$$

We will also use the exact scalar test $\Lambda_x^{\rm sc}(B)=(1+x)P(B)-e^x R(B)$.

For a finite Gibbs state of $H'$ and operators preserving its Hilbert space,

$$
\omega(B^\dagger[H',B])\ge T\Lambda_x(B,\mathbf Z),\qquad
\omega(B^\dagger[H',B])\ge T\Lambda_x^{\rm sc}(B).
\tag{2}
$$

The left side is real. For an energy transition of initial probability $p$ and final probability $p'$ it contributes $Tp\log(p/p')|\beta|^2$ with amplitude $\beta$ of $B$. For each auxiliary amplitude $\gamma_j$ use

$$
2p\operatorname{Re}(\overline{\gamma_j}\beta)
-[(1-s_j)p+s_j e^x p']|\gamma_j|^2
\le \frac{p|\beta|^2}{1-s_j+s_j z},\qquad z=e^x p'/p .
$$

The quadrature bound now gives the first inequality. The scalar one follows from $-\log z\ge 1-z$.

Suppose (1) fails, choosing either the unweighted case or the negation of the asserted existence of a weighted pair $K,C$. Take violations with $C=k$ and, for the weighted case, $K=k$ as $k\to\infty$. Then $W_0\to\infty$ by the local norm bound on $Q$, so also the separation and side length diverge. Extract a subsequence with converging temperatures, of limit $T$, and with local convergence of

$$
\omega_k(B)=W_0^{-1}\sum_i w_i\langle\tau_i B\rangle
$$

on the algebra of local operators commuting with total number, called neutral operators. Such subsequences exist by finite-dimensional compactness on each finite region and a diagonal selection. The limit has $\omega(Q)\ge b_*(T)$ and is translation invariant by bounded total variation of the weights under fixed shifts.

Apply (2) at each translate on the entire $N$ sector to arbitrary neutral tests with $H'=H_b-T_k\log g(\widehat S)$. The equality of Gibbs densities follows from spin symmetry. There are two errors in replacing this commutator by the local one for $H$.

* For a fixed local test, the commutator with $H_b-H$ at site $i$ is bounded by a constant times a finite sum of nearby $h_{i+v}$, where $h_i=w_i+q^{-2}\sum_\mu d_{i\mu}^2$ includes bonds crossing either cutoff. The [rotation estimates](ROTATION.md) give $\sum_i h_i^2=O(1)$, hence $\sum_i w_i h_{i+v}=O(1)$ by Cauchy–Schwarz. The normalized error vanishes.
* The [spin bandwidth estimate](../spin_limit/RATIO.md) gives $\|[\log g(\widehat S),B]\|\le 3D(D+1)\|B\|/(2K)$ for neutral $B$ of fermion degree at most $D$. This follows by grouping the blocks with fixed total-spin difference, bounded in magnitude by $D/2$, and using the $3/K$ Lipschitz bound. It is uniform in $m$ and vanishes in this limit.

For fixed tests the two inequalities are affine in the state. Thus in the limit (2) holds for all neutral tests with $\delta$ in place of $[H',\cdot]$, including the reality condition. It holds even for tests changing spin projection because the thermal trace retained all spin projections.

## 3. A maximizing state with factorization of spatial means

At this fixed $T$ take the compact convex set of all translation-invariant states on the neutral local algebra satisfying these two tests and reality for every neutral tuple and every real $x$. The conditions are closed for local convergence. Choose an extreme point maximizing the expectation of $Q$. Indeed, after maximizing this linear functional, successively maximize the real coordinates of a countable separating family of self-adjoint local observables. The nested compact faces have a common point and the coordinates determine it uniquely, hence it is extreme in the original set. Continue to write $\omega$ for this maximizer, which still has $\omega(Q)\ge b_*(T)$.

In its cyclic Hilbert space representation with unit vector $\Phi$, write

$$
M_n(A)=n^{-2}\sum_{v\in\{1,\ldots,n\}^2}\tau_v A.
$$

These converge strongly to central operators $\bar A$. Indeed the translation unitaries averaged over these boxes converge strongly to the projection onto invariant vectors. This follows first on invariant vectors and on differences $U_v\xi-\xi$ by the boundary estimate, and those subspaces together span a dense subspace. Consequently $M_n(A)\Phi$ converges. The commutator of $M_n(A)$ with a fixed neutral local operator tends to zero in norm by disjoint even supports. This gives convergence on a dense set and hence everywhere by uniform boundedness. Each limit commutes with all local observables in this representation and with translations, and belongs to the generated von Neumann algebra. Products and adjoints of these averages have their respective strong limits.

For self-adjoint $A$ write $D_A=\overline{\delta A}$, which is skew-adjoint. Since $\delta M_n(A)=M_n(\delta A)$, the scalar test at $x=0$ applied to $M_n(A)+zM_n(C)$, with $C=C^\dagger$ and $z$ complex, gives

$$
F(z)=\omega\!\left((\bar A+\bar z\bar C)(D_A+zD_C)\right)\ge0 .
$$

The scalar right side tends to zero by commutativity of the central limits. As $F(z)$ is real and $F(\bar z)=-\overline{F(z)}$, it vanishes identically. The coefficient of $\bar z$ gives $\omega(\bar C D_A)=0$. Set $C=i\delta A$ to obtain $\|D_A\Phi\|^2=0$. Centrality and cyclicity give $D_A=0$. By linearity this holds for all neutral $A$, in particular $\omega(\delta A)=0$.

Now let $A=A^\dagger$ be neutral with $\|A\|\le1/2$. The two central perturbations

$$
\omega_\pm(B)=\frac{\omega((1\pm\bar A)B)}{1\pm\omega(A)}
$$

are translation-invariant states. Both obey the neutral tests. To see this, right multiply $B$ and all $Z_j$ by the same real polynomial $p(M_n(A))$. Its derivative under $\delta$ converges strongly to zero by the product rule and $D_A=0$. The limit yields the tests with expectation weighted by $p(\bar A)^2$. Uniform approximation of $\sqrt{1\pm t}$ on $[-1/2,1/2]$ by polynomials and normalization give the assertion, including reality. Their convex combination with coefficients $(1\pm\omega(A))/2$ equals $\omega$. Extremality forces both to equal $\omega$, whence by rescaling and linearity

$$
\lim_{n\to\infty}\omega(B M_n(A))=\omega(B)\omega(A)
\tag{3}
$$

for all neutral local $A,B$. This is the only factorization used below.

## 4. A common chemical potential

If the mean site occupation is zero or two, translation invariance forces every finite region to be empty or completely filled respectively. In either case $\omega(Q)=0$, impossible for the maximizing state. Hence some annihilator $c_\sigma$ has $P(c_\sigma)>0$, and some annihilator $c_{\sigma'}$ has $R(c_{\sigma'})>0$.

Let $X,Z_j,Y$ be arbitrary local operators lowering number by one. They are odd. Write $Y_v=\tau_vY$. Use the neutral tests with $B=XY_v^\dagger$ and auxiliaries $Z_jY_v^\dagger$. For sufficiently distant $v$, even products commute across regions. In particular

$$
\begin{aligned}
B^\dagger\delta B
  &=X^\dagger\delta X\,Y_vY_v^\dagger+X^\dagger X\,Y_v\delta(Y_v^\dagger),\\
(Z_jY_v^\dagger)^\dagger B&=Z_j^\dagger X\,Y_vY_v^\dagger,\qquad
BB^\dagger=XX^\dagger Y_v^\dagger Y_v.
\end{aligned}
$$

All products whose expectations are used separately are neutral. Define $D(X)=\omega(X^\dagger\delta X)$ and $E(X)=\omega(X\delta(X^\dagger))$. Both are real by stationarity on neutral products and $\delta(X^\dagger)=-(\delta X)^\dagger$. Averaging over $v$ as in (3) with a fixed neighborhood omitted, then taking the supremum of the scalar test over $x$, gives

$$
D(X)R(Y)+P(X)E(Y)
 \ge T f(P(X)R(Y),R(X)P(Y)),
\quad f(u,v)=\sup_x[(1+x)u-e^xv].
\tag{4}
$$

Here $f(u,v)=u\log(u/v)$ for positive arguments and $f(u,0)=+\infty$ for $u>0$. Taking $Y=c_{\sigma'}$ shows that $P(X)>0$ implies $R(X)>0$. Taking $X=c_\sigma$ similarly gives the converse for any $Y$.

For lowering operators with both masses positive set

$$
\ell(X)=-D(X)/P(X)+T\log(P(X)/R(X)),\qquad
u(X)=E(X)/R(X)+T\log(P(X)/R(X)).
$$

Equation (4) gives $\ell(X)\le u(Y)$ for every such pair. Thus $\mu_-=\sup_X\ell(X)\le \mu_+=\inf_Yu(Y)$ are finite.

The first test in (2) for the same neutral products with argument $x+\log(R(Y)/P(Y))$ yields, after (3) and division by $R(Y)$,

$$
D(X)+u(Y)P(X)\ge T\Lambda_x(X,\mathbf Z).
$$

Indeed every direct product picks up $R(Y)$, every reverse product $P(Y)$, and the shift of $x$ compensates the ratio in every exponential. With $B=X^\dagger Y_v$, auxiliaries $Z_j^\dagger Y_v$ and argument $x+\log(P(Y)/R(Y))$ one obtains

$$
E(X)-\ell(Y)R(X)\ge T\Lambda_x(X^\dagger,\mathbf Z^\dagger).
$$

Only the reference $Y$ needs positive masses. These conclusions hold for the scalar test too. To pass to a common parameter we still need $\mu_-=\mu_+$.

### Closing the interval

Fix $X=c_\sigma$ with $P(X)>0$. On lowering operators the two semidefinite inner products

$$
(A,B)_1=\omega(A^\dagger B),\qquad (A,B)_2=\omega(BA^\dagger)
$$

make $\delta$ symmetric by stationarity. In each, the null space is respected by $\delta$ since $(\delta A,\delta A)=(A,\delta^2 A)$. On the quotient compress $\delta$ to the finite span of $X,\delta X,\ldots,\delta^n X$. This Hermitian matrix has a positive spectral measure at $X$ whose moments through degree $n$ agree with $(X,\delta^k X)$, since no projection changes the first $n$ iterates. Bounded second moments give tightness, and higher even moments ensure that weak limits preserve all moments. Thus we have finite positive measures $\alpha,\alpha'$ for the two inner products. For $Y=p(\delta)X$ with $p$ a complex polynomial,

$$
\begin{aligned}
P(Y)&=\int|p|^2\,d\alpha, &D(Y)&=\int t|p|^2\,d\alpha,\\
R(Y)&=\int|p|^2\,d\alpha',&E(Y)&=-\int t|p|^2\,d\alpha'.
\end{aligned}
$$

At each commutator step a term on $s$ sites meets at most $5s$ interaction or bond terms of norm at most eight. All Hamiltonian terms are even, so disjoint terms commute with the test even when it is odd. The support increases by at most one site. Thus $\|\delta^k X\|\le80^k k!$. The even moments of each measure are bounded by $(80^k k!)^2$, so both integrate $e^{c|t|}$ for small $c>0$ by the series for $\cosh$. Polynomials are dense in $L^2((1+t^2)(\alpha+\alpha'))$. Indeed a function orthogonal to them gives, after multiplication by that weighted measure, a finite complex measure with Fourier transform analytic in a strip by Cauchy–Schwarz. All derivatives at zero vanish, so uniqueness of the Fourier transform gives the zero measure.

Choose an interval $J$ of arbitrarily small positive length with $\alpha(J)>0$. Approximate $1_J$ by polynomials in the stated norm. Then the four integrals converge to their counterparts restricted to $J$ with integrand $1$ or $\pm t$. In particular $\alpha'(J)>0$, since otherwise $\ell(Y)$ would diverge to $+\infty$ despite $\ell(Y)\le u(X)$. Hence

$$
0\le \mu_+-\mu_-\le u(Y)-\ell(Y)
=\frac{D(Y)}{P(Y)}+\frac{E(Y)}{R(Y)}
\longrightarrow
\frac{\int_J t\,d\alpha}{\alpha(J)}
-\frac{\int_J t\,d\alpha'}{\alpha'(J)}
\le |J|.
$$

Shrinking the length proves $\mu_-=\mu_+=\mu$. Taking the infimum or supremum over the reference as appropriate yields the charged tests for $[H-\mu N,\cdot]$ with this same $\mu$ for both signs of charge and both spins.

## 5. Using the certificates

Extend $\omega$ to the full local algebra by averaging over number rotations before applying $\omega$. This preserves positivity and all neutral products. Symmetrize over spin rotations, square symmetries and occupation-basis complex conjugation (for the latter, take the conjugate of the transformed expectation). Each operation preserves the charged tests at this same $\mu$ for all tuples. The commutator transforms covariantly, and at fixed $x$ the inequalities are affine. Translation invariance and stationarity are preserved. The expectation of $Q$ is unchanged since $Q$ is real, spin invariant and square invariant up to translations of its local terms. In particular a reflection reversing a bond changes the signs of both its current and its dressing generator after translation.

For $\mu>4$ one may first apply the particle–hole map $\theta(c_{i\sigma})=(-1)^{i_1+i_2}c_{i\sigma}^\dagger$. It exchanges the two charges, preserves $Q$ and gives

$$
\theta\bigl([H-(8-\mu)N,B]\bigr)=[H-\mu N,\theta(B)]
$$

on local operators. This follows directly from the invariance of hopping and the replacement $n_{i\sigma}\mapsto1-n_{i\sigma}$. On neutral operators $\theta$ commutes with translations. Thus one can use a chemical potential at most four and perform the same symmetrization.

These are precisely the inputs for the symmetry-reduced positive squares, charged energy–entropy expressions and neutral stationary commutators of the finite identities. A group character projection is obtained by taking the test operator and all auxiliaries summed with the same character, then dividing the quadratic expression by the group order by invariance. The [certificate interpolation](../README.md) therefore gives $\omega(Q)\le\kappa(T)<b_*(T)$, contradicting the maximizing state. This proves (1) for both choices of weight. The argument uses only a non-strict lower bound after taking the limit. The strict inequality comes from the verified certificate margin.
