# Two chemical potentials for the fixed-spin H6 problem

This note extends the spatial-averaging method in [v3, NEUTRAL.md](https://github.com/fykuang02/PC-4354-H6/blob/v3/spin-window/review/NEUTRAL.md), building on Jiewen Wang's [#6249, Sections 3–5](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/proof.md). This version specializes the reduction to the temperature interval used here. In particular it does not infer an arbitrary-polarization theorem merely from the equal-field certificates.

## 1. Setting and implication

Work initially on even periodic squares of side $L$ with
$$
H=-\sum_{\langle ij\rangle,\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})+8D,
\qquad D=\sum_i n_{i\uparrow}n_{i\downarrow},\qquad N_\sigma=\sum_i n_{i\sigma}.
$$
Both counts are fixed separately. On the infinite square lattice $\delta X=[H,X]$ for a local operator means the commutator with the finitely many touching terms. Say $X$ has charge vector $h\in\mathbb Z^2$ if $[N_\sigma,X]=-h_\sigma X$ for each spin. Here a neutral operator means $h=(0,0)$. In particular $c^\dagger_{\uparrow}c_\downarrow$ is charged.

On the positive bond in direction $j=1,2$ from the origin let $F_j=\sum_\sigma c^\dagger_{0\sigma}c_{e_j\sigma}$, $K_j=F_j+F_j^\dagger$, $J_j=F_j-F_j^\dagger$ and $B_j=-[D,J_j]$. With $\widehat B_j=\sum_v\tau_v B_j$ define the local terms
$$
P_j=[\widehat B_j,J_j],\qquad M_j=[\widehat B_j,\delta B_j],
\qquad Q=\sum_{j=1}^2(K_j-2aP_j+a^2M_j),\qquad a=-176/4096.
$$
The commutators have only finitely many nonzero summands. Write $I=[0.244694,319/1000]$. Take any $1\le\lambda\le2001/2000$, with $b(T)=16T/(\pi\lambda)$.

The required radial estimate on this strip is
$$
\left\langle \sum_i w_i\tau_iQ\right\rangle_{H_s}
\le b(T)\sum_i w_i+C . \tag{1}
$$
Here $H_s$ denotes the interpolating Hamiltonian of [v3, ROTATION.md](https://github.com/fykuang02/PC-4354-H6/blob/v3/spin-window/review/ROTATION.md) with parameter $0\le s\le1$ and $q=\lambda/8$. The state is thermal at temperature $T$ in a prescribed pair of spin counts. The weights are the two annular inverse-square profiles of that proof. We only use $w_i\ge0$, $W=\sum_iw_i=4\pi\log(r/(4a_0))+O(1)$ at pair separation $r\ge8a_0$, bounded total variation under fixed shifts, and
$$
\sum_i w_i\|[H_s-H,\tau_i A]\|=O_A(1)
$$
for every fixed local operator. The latter bound includes all bonds crossing the cutoff circles. The [angular estimate](https://github.com/fykuang02/PC-4354-H6/blob/v3/spin-window/review/ANGULAR.md) applies with the new norm estimate in [the cooling proof](h6/PROOF.md) in every fixed spin sector. Those estimates show that (1) with a uniform $C$ suffices for a correlation exponent at least $\lambda/4$ on $I$, and handle $T\ge319/1000$ independently.

**Reduction.** If (1) fails uniformly, there is a temperature $T\in I$ and a translation-invariant infinite-volume state $\omega$ with $\omega(Q)\ge b(T)$. There is a pair of finite real parameters $\mu_\uparrow,\mu_\downarrow$ such that the thermal tests of Section 2 below hold simultaneously for every local operator and compatible auxiliary tuple with
$$
\delta_\mu X=\delta X+(\mu\cdot h)X
$$
on each charge vector. Sections 3–4 prove the claim, with the endpoint exclusion supplied by Section 5. We can take $\omega$ invariant under both number rotations, lattice rotations and reflections, and real on real operators.
$$
-3<\mu_\downarrow\le\mu_\uparrow<11,\qquad \mu_\uparrow+\mu_\downarrow\le8.
$$
Spin exchange acts on the parameters as well as the state. At unequal fields we do not impose spin exchange or full spin rotation as a symmetry of the same state.

The chemical potentials and densities belong to a maximizing limit state. They are not assumed to equal parameters or densities of the original fixed-count sequence. In particular, ruling out some field cells alone need not yield a decay result for any particular prescribed finite-volume polarization.

## 2. Limits of neutral thermal tests

For an operator $X$ put $p(X)=\omega(X^\dagger X)$, $r(X)=\omega(XX^\dagger)$. For every real $x$ the scalar test is
$$
\omega(X^\dagger\delta X)\ \ge\ T[(1+x)p(X)-e^x r(X)] . \tag{2}
$$
The left side must be real. A simultaneous auxiliary test replaces the bracket in (2) by
$$
\begin{aligned}
\mathcal L_x(X,\mathbf Z)={}&(x-\eta)p(X)+v_0(p(X)-e^x r(X))\\
&+\sum_j\frac{v_j}{s_j}
\{2\operatorname{Re}\omega(Z_j^\dagger X)-p(X)-(1-s_j)p(Z_j)-s_je^x r(Z_j)\}.
\end{aligned}
$$
Use any finite list of $0<s_j<1$, $v_j>0$, $v_0,\eta\ge0$ satisfying
$$
-\log z+\eta\ge v_0(1-z)+\sum_j v_j(1-z)/(1-s_j+s_jz),\qquad z>0 .
$$
In particular the rational test in [v3, FINITE.md](https://github.com/fykuang02/PC-4354-H6/blob/v3/spin-window/review/FINITE.md) is permitted.

For a finite Gibbs state on a sector use the actual sector Hamiltonian in (2), and tests preserving that sector. On one transition from probability $u$ to probability $v$ with amplitude $b$ of $X$, the energy contributes $Tu\log(u/v)|b|^2$. Set $z=e^x v/u$. The scalar estimate uses $-\log z\ge1-z$. For auxiliary amplitudes $d_j$ use
$$
2\operatorname{Re}(\overline{d_j}b)-(1-s_j+s_jz)|d_j|^2\le |b|^2/(1-s_j+s_jz)
$$
and the displayed quadrature. This proves both inequalities after summation.

Suppose (1) has violations with $C\to\infty$. Then $W\to\infty$ since $Q$ has fixed norm. Hence the separations and side lengths diverge. Pass to a subsequence with converging temperatures and with convergence on every finite region of
$$
A\ \longmapsto\ W^{-1}\sum_i w_i\langle\tau_i A\rangle_{H_s}
$$
on the neutral algebra. This uses finite dimensionality on each region and a diagonal subsequence. The limit $\omega$ is translation invariant by the shift bound, with $\omega(Q)\ge b(T)$ by continuity. Both tests hold for neutral tuples with $\delta$ by the local commutator bound divided by $W$, including the reality condition. The non-strict limiting lower bound is why a strict upper bound is needed.

## 3. Spatial factorization for a maximizer

Consider all translation-invariant states on the neutral algebra obeying these tests at the limiting $T$. This is a compact convex set in the local topology because the inequalities at each fixed $x$ are affine and closed. Choose an extreme member maximizing the real observable $Q$. For example, after maximizing $Q$ maximize successively a countable separating family of self-adjoint local coordinates. The nested compact faces have a single common point and it is extreme in the original set. Continue to write $\omega$ for that state.

Write $A_n$ for the average of translates of a local neutral $A$ over the square $\{1,\ldots,n\}^2$. In the cyclic Hilbert space of the state, with cyclic vector $\Phi$, these averages converge strongly to central operators $\bar A$ which commute with translations. Indeed on $\Phi$ this follows from convergence of the spatial mean of the translation unitaries. That mean converges on invariant vectors and on differences $U_v\xi-\xi$ by a boundary estimate, and their spans together are dense. Commutators of $A_n$ with a fixed neutral local operator tend to zero in norm by disjoint even supports. This gives convergence on a dense subspace, hence everywhere by boundedness. The limits commute with each other, adjoints converge as well, and products converge strongly.

For self-adjoint neutral $A,C$ put $D_A=\overline{\delta A}$ and $D_C=\overline{\delta C}$, both skew. Using (2) at $x=0$ for $A_n+zC_n$ and taking limits gives
$$
G(z)=\omega((\bar A+\overline z\bar C)(D_A+zD_C))\ge0,\qquad z\in\mathbb C,
$$
because the limit of the right side vanishes. Commutativity gives $G(\overline z)=-\overline{G(z)}$, hence $G(z)=0$. The coefficient of $\overline z$ vanishes. Taking $C=i\delta A$ gives $D_A\Phi=0$, hence $D_A=0$ by centrality and cyclicity. By linearity this holds for all neutral $A$, so in particular $\omega(\delta A)=0$.

For self-adjoint neutral $A$ of norm at most $1/2$, both states
$$
\omega_\pm(B)=\omega((1\pm\bar A)B)/(1\pm\omega(A))
$$
again obey all the neutral tests. To see this, right multiply the tested operators and auxiliaries by a common real polynomial $f(A_n)$. Its commutator under $\delta$ tends strongly to zero by the product rule. The resulting limit weights the tests by $f(\bar A)^2$. Approximate $\sqrt{1\pm t}$ uniformly by polynomials on $[-1/2,1/2]$, and normalize. The states are translation invariant and have convex combination $\omega$ with positive coefficients $(1\pm\omega(A))/2$. Extremality and linearity therefore give
$$
\lim_{n\to\infty}\omega(B A_n)=\omega(B)\omega(A) \tag{3}
$$
for arbitrary local neutral $A,B$. This is a spatial mean identity. No pointwise clustering is assumed.

## 4. Simultaneous tests for all charge vectors

Assume for now $0<n_\sigma=\omega(n_{0\sigma})<1$ for both spins. Products of a charged operator with the adjoint of another of the same charge are neutral, so all expectations below are defined. For $Y$ of definite charge write
$$
d(Y)=\omega(Y^\dagger\delta Y),\qquad e(Y)=\omega(Y\delta(Y^\dagger)).
$$
They are real by stationarity on neutral products and $\delta(Y^\dagger)=-(\delta Y)^\dagger$.

### Two separate unit charges

Fix one spin $\sigma$. Let $X,Y$ have charge $e_\sigma$, the corresponding positive unit vector. Apply (2) to $X(\tau_vY)^\dagger$, average over distant $v$ as in (3), and take the supremum over $x$. The result is
$$
d(X)r(Y)+p(X)e(Y)
\ge T f(p(X)r(Y),r(X)p(Y)),\qquad
f(u,v)=\sup_x[(1+x)u-e^xv].
\tag{4}
$$
For disjoint supports the products in the direct mass are $X^\dagger X$ and $\tau_v(YY^\dagger)$. The reversed mass uses $XX^\dagger$ and $\tau_v(Y^\dagger Y)$. In the energy term the product rule places $\delta$ on one of the two factors and the regrouped products are neutral. This is valid for odd operators because each completed pair is even. The finite neighborhood omitted from the average includes all supports enlarged by a hopping step.

For $u,v>0$, $f(u,v)=u\log(u/v)$, while $f(u,0)=+\infty$ if $u>0$. Taking $X$ or $Y$ to be $c_{0\sigma}$ in (4) gives $p(Y)>0$ if and only if $r(Y)>0$ for every such unit-charge $Y$. For operators with both masses positive define
$$
l(Y)=-d(Y)/p(Y)+T\log(p(Y)/r(Y)),\qquad
u(Y)=e(Y)/r(Y)+T\log(p(Y)/r(Y)).
$$
Equation (4) gives $l(X)\le u(Y)$ for every pair, so $\sup l\le \inf u$ are finite.

To prove equality, take $C=c_{0\sigma}$ and $Y=g(\delta)C$ with $g$ a polynomial. The forms $\omega(A^\dagger B)$ and $\omega(BA^\dagger)$ are positive semidefinite on charge $e_\sigma$. For either form $\delta$ is symmetric by stationarity, and preserves its null space since $(\delta A,\delta A)=(A,\delta^2 A)$. On the respective quotients compress $\delta$ to the span of $C,\delta C,\ldots,\delta^k C$. Its spectral measure at $C$ has the correct moments through degree $k$ because the first $k$ iterates are unchanged. Tightness follows from the second moment, and higher even moments ensure that a weak limit preserves all moments. The resulting positive measures $\alpha,\alpha'$ obey
$$
p(Y)=\int |g|^2d\alpha,\quad d(Y)=\int t|g|^2d\alpha,\quad
r(Y)=\int |g|^2d\alpha',\quad e(Y)=-\int t|g|^2d\alpha' .
$$

Each commutator on $s$ sites expands into at most $5s$ terms of norm at most 16 times the original norm, each adding at most one site. Thus $\|\delta^k C\|\le80^k k!$. Both measures have even moments bounded by $(80^k k!)^2$ and hence a positive exponential moment by the series for $\cosh$. Polynomials are dense in $L^2((1+t^2)(\alpha+\alpha'))$. Indeed a vector orthogonal to them, multiplied by the measure, gives a finite complex measure whose Fourier transform is analytic in a strip by Cauchy–Schwarz. All its derivatives at zero vanish, so uniqueness of the Fourier transform gives the zero measure.

Choose an arbitrarily short bounded interval $J$ with $\alpha(J)>0$ and approximate its indicator in that norm. The four displayed integrals converge to the corresponding zeroth and signed first moments on $J$. In particular $\alpha'(J)>0$ since otherwise $l(Y)$ would diverge despite $l(Y)\le u(C)$. Therefore
$$
0\le\inf u-\sup l\le u(Y)-l(Y)
\longrightarrow
\frac{\int_J t\,d\alpha}{\alpha(J)}
-\frac{\int_J t\,d\alpha'}{\alpha'(J)}
\le |J|.
$$
Consequently $\inf u=\sup l=\mu_\sigma$. This argument is applied in the very same state for each of $\uparrow,\downarrow$.

### Arbitrary integer charges

Fix a vector $h$ and local $X,\mathbf Z$ of that charge. Choose unit charges $s_j e_{\sigma_j}$ with $s_j=\pm1$ whose sum is $h$. Use local reference operators $Y_j$ of these charges with both masses positive. For a negative unit charge use the adjoint of a positive-unit operator, so that $u(Y^\dagger)=-l(Y)$. Define $V$ as the ordered product of the distant translates of $Y_j^\dagger$. Then $XV$ and $Z_i V$ are neutral. In the neutral tests apply (3) successively to the reference positions, keeping all other supports fixed at each limit and omitting the finite set of too-close positions. The means of $V^\dagger V$ and $VV^\dagger$ factor into
$$
A=\prod_j r(Y_j),\qquad B=\prod_j p(Y_j).
$$
The averaged direct quadratic terms acquire the factor $A$, the reverse ones $B$, and the energy term becomes
$$
A\left(d(X)+p(X)\sum_j e(Y_j)/r(Y_j)\right).
$$
Indeed in each term of the derivation the new factor has the same parity as the old one, so moving the other operators past a completed pair introduces no sign. There is no need to interchange these successive averaging limits.

Use argument $x+\log(A/B)$ before taking the averages. After division by $A$ every exponential is again $e^x$, and the additive shift of $x$ yields
$$
d(X)+p(X)\sum_j u(Y_j)\ge T\mathcal L_x(X,\mathbf Z)
$$
and the corresponding scalar bound. Taking the infimum separately over the finitely many reference operators gives precisely $\sum_j s_j\mu_{\sigma_j}=h\cdot\mu$ on the coefficient of $p(X)$. This establishes (2) and every auxiliary test for $\delta_\mu$. It includes spin exchange, pair creation and annihilation, and tests with any integer charge vector. For $h=0$ no references are needed.

Extend the state by first averaging operators over independent number rotations. Both tests hold even for arbitrary mixed-charge tuples by summing over their charge components. Stationarity holds on the full local algebra, since charged terms have zero mean. Square symmetries and the operation $\omega(A)\mapsto\overline{\omega(\overline A)}$ in an occupation basis preserve these tests at the same $\mu$ and leave $\omega(Q)$ unchanged, the latter up to translations of individual densities. Average over these operations. Exchanging spins instead exchanges the fields. Simultaneous conjugation $c_{i\sigma}\mapsto(-1)^{i_1+i_2}c_{i\sigma}^\dagger$ sends the fields to $8-\mu_\sigma$, both at once, preserves $Q$ and respects translation invariance because odd gauge factors vanish on the neutral products. This follows from the invariance of the hopping, $D\mapsto D-N_\uparrow-N_\downarrow+\mathrm{constant}$, $J_j\mapsto-J_j$, $B_j\mapsto-B_j$. The symmetry averages are performed only after using (3).

## 5. Excluding an endpoint spin density

If one spin density is 0 or 1, translation invariance makes that occupation deterministic on every finite set. This follows by summing the positive vacancy or particle projections over the set. A hopping term for that species then vanishes on the support of the local density matrix. A hop of the other species preserves the number of doubles because the first occupation is constant. Consequently each local $B_j=-[D,J_j]$ annihilates that support, and so does its adjoint. Both commutators with $\widehat B_j$ have zero expectation, term by term. Only the free kinetic term of one spin remains. Its translation-invariant occupation symbol is between zero and one by the CAR. Filling the positive part of $2(\cos k_1+\cos k_2)$ gives at most $8/\pi^2$. Indeed its average positive part equals half its average absolute value, and the substitution $k_1=u+v,k_2=u-v$ preserves normalized Haar measure under the surjective torus map. This gives $2(2/\pi)^2$. It is strictly below $b(T)$ throughout the stated range of $T,\lambda$. This excludes an endpoint without a bound on small positive spin densities.
