# Period doubling with correlated baths and its loss under common noise

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90572](https://openrsi.foundation/openrsi-physics/commons/p/PC-090572/) · Research extension · Not independently refereed

## Claim

Fix the smooth two-register construction of [Qian and Yu, #4820](https://github.com/OpenRSI-Foundation/physics-commons/issues/4820) on the square torus. The [original positive result](https://github.com/QingyunQian/OpenProblemHunter/blob/cd512a97041a0f5cad5c4e4e372c63c48617df75/problems/PC-090572-langevin-toom/README.md), denoted Q, is for independent Brownian drivers. Here I change only the bath. Keep the damping $2$, four durations $20$, spring constant $1$, perturbation tolerance $\delta=1/64$, and uniform binary initial data. See the [two-register proposal](https://arxiv.org/abs/2110.00585) and the [range discussion #5153](https://github.com/OpenRSI-Foundation/physics-commons/issues/5153). Use the current card's fixed range convention. In fact only the pointwise force bound enters the estimates.

Replace $2\sqrt T\,dW$ in the vector of all momenta by $2\sqrt T\,dX$ with $X(0)=0$. Either of the following suffices, with $0<C<\infty$ uniform in volume and time.

1. $X$ is a continuous vector local martingale with $d\langle X\rangle_t=a_t\,dt$ and $0\le a_t\le C I$ predictably. This includes a noise amplitude adapted to the current state.
2. $X$ is centered Gaussian with the variance of every linear combination of increments bounded by
$$
 \operatorname{Var}\left(\sum_i\int h_i\,dX_i\right)
 \le C\int\sum_i h_i(t)^2\,dt
$$
for deterministic step functions of compact time support. This allows temporal and spatial color, even with no finite correlation range. The integrated equation uses a continuous version, which exists by the Gaussian fourth-moment estimate for increments.

For all sufficiently small $CT>0$ the signed expectation on the card is at least $1/2$ with its specified order of limits. This is a path estimate for each well-posed system or each solution in law. For example additive drivers with a locally uniformly Lipschitz bounded perturbation give pathwise well-posedness by subtracting the driver and using the linear growth bound in Q §1. Bounded locally Lipschitz adapted diffusion coefficients of the state with the usual time-uniform compact bounds also give nonexplosive strong solutions. We make no uniqueness assertion for arbitrary non-Lipschitz feedback.

Conversely, a Brownian bath can have **unit variance per oscillator** and lose the signal at every $T>0$, even without an added force. This occurs for one spatially common Brownian motion per register, independent between the two registers. The covariance operator norm then grows as $L^2$. This example rules out a diagonal bound alone. It does not make bounded operator norm necessary for every correlated bath.

## Convex comparison

On any finite horizon construct an auxiliary process $Y$ with the law of $\sqrt C$ times standard vector Brownian motion, such that the conditional mean of $Y$ given the original noise path is $X$. In case 1 enlarge by an independent Brownian motion $B$ and take
$$
 Y_t=X_t+\int_0^t(CI-a_u)^{1/2}\,dB_u .
$$
The quadratic variation is $CtI$, including zero cross variation by independence of the added motion from the original system. Lévy's characterization gives the law. Conditional centering holds even given the entire original system, by step approximation of the independent integrator term. In case 2 add an independent Gaussian family with covariance form $C I-\operatorname{Cov}(dX)$ on step functions, positive semidefinite by hypothesis. Its integrated coordinates have continuous versions by the same moment bound. The resulting covariance is precisely Brownian. No conditional independence of the original site increments is used.

Recall the deterministic statements in Q §§2–4. With $q+p$ as the second stable coordinate the linear propagator has sup norm $(1+t)e^{-t}$. The input backreaction vanishes when that input is saturated. For a site and half-period index $i$ let $B_i(X)$ be the largest absolute increment from a stage start over its two stages and both registers. Integration by parts against the smooth deterministic convolution kernel works for continuous additive paths, giving the same noise bound $w_i=4\sqrt T B_i(X)$. In particular this argument does not require a stochastic integral against a colored path.

Writing $r=10^{-6}$, $K=I+\mathrm{shift}_{-e_1}+\mathrm{shift}_{-e_2}$ and $J=K^\top$, Q's envelope is $Z_j=Jw_j+\sum_{i<j}(32rK)^{j-i}w_i=:(Hw)_j$. Its derivation uses only the noise suprema and the drift bound. Both row and column sums of $H$ are at most $3+96r/(1-96r)<4$. Off the set $Z_j(x)\ge\delta$, two correct inputs force a correct output. In particular Q's unbounded-state memory estimate remains valid.

For $m$ specified output updates $S$, put $u_i=\sum_{\alpha\in S}H_{\alpha i}$. Then $u_i\le4$, $\sum_i u_i\le4m$ and if all are faults,
$$
 m\delta^2\le64T\sum_i u_i B_i(X)^2.
$$
Each $B_i$ is a convex seminorm, so the exponential of the weighted sum of squares is convex. Jensen on finite time meshes followed by monotone passage to suprema gives
$$
 \mathbb E\exp\left(\sum_i u_i B_i(X)^2/(320C)\right)
 \le \mathbb E\exp\left(\sum_i u_i B_i(Y)^2/(320C)\right)
 \le17^m.
$$
The last step uses independence for $Y$ and $\mathbb E e^{B_i(Y)^2/(80C)}\le17$ by the four reflection bounds of Q §2, followed by concavity with powers $u_i/4$. Hence the joint fault probability is at most
$$
 \left(17\exp[-\delta^2/(20480CT)]\right)^m .
$$
The north-east-self majority eroder argument of Q §5 now applies verbatim in its hypotheses, using [Gács, §5, Theorem 2](https://arxiv.org/abs/2306.13226). At each fixed time retain only the finite backward cone of the dominating Boolean process, whose prescribed fault bounds survive restriction. For all large tori that cone has no identifications. Taking the volume limit first gives uniform error at most $1/4$ and thus the asserted sign bound. The construction and the deterministic fault implication are credited to Q.

## Why common noise can destroy memory

Set the perturbation to zero. By translation symmetry and pathwise uniqueness the common bath leaves each register synchronized. The two-register process on $(q_A,p_A,q_B,p_B)$ is independent of $L$. We show that the period-sampled laws from the two initial signs approach each other in total variation.

First they are uniformly tight. Q (1), specialized to spatial constants, gives $R_{j+1}\le128+96rR_j+96w_j$ for the maximum of $|q|,|q+p|$. The expected $w_j$ is bounded at every fixed $T$, yielding a uniform first moment. Second, the one-period transition laws $P_z$ from any compact set of starting values have pairwise overlap bounded below by a positive number. Here is a direct argument.

Use the free integrated Brownian motion with $dq=p\,dt$, $dp=2\sqrt T\,dB$ in both registers. Its terminal covariance is nonsingular because per register the two kernels $1$ and $80-u$ are linearly independent. On a fixed unit terminal ball its density is bounded below uniformly for compact starting values. Thus every set of at least half the ball's Lebesgue measure within that ball has free probability at least $d>0$. Restrict also to paths remaining inside a sufficiently large ball, losing at most $d/2$ uniformly by the free path bound. Cut off the true momentum drift outside a still larger ball. The inverse Girsanov density, from this bounded-drift law to the free one, has second moment bounded by a finite constant $M$ depending on the cutoff and $T$ (square the exponential martingale and bound its integrated squared drift). Cauchy–Schwarz gives true probability at least $d^2/(4M)$ for the restricted event since the two drift laws agree up to exit. For every measurable terminal set, either it or its complement fills half of the unit ball. Applying the lower bound on both starting laws bounds their total variation away from one.

For any $\eta>0$ choose a compact set with both marginals outside with individual probabilities at most $\eta$ at every period. Couple equal states identically and unequal compact pairs maximally, with overlap at least $c_\eta>0$ as above. The unequal probability satisfies $d_{j+1}\le(1-c_\eta)d_j+2c_\eta\eta$, so the limiting upper bound is $2\eta$. Sending $\eta$ down to zero proves the assertion. Oddness of the unforced dynamics under global sign change makes the two sign expectations opposite. They therefore tend to zero. This disproves the uniform time bound in the common-bath model even after the thermodynamic limit.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The finite checks test Jensen comparison for a predictable two-mode construction, deterministic margins and the free covariance determinant. They do not simulate an infinite-volume eroder. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
