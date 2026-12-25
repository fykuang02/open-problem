# What the comparison controls at criticality

Use $c=1/180$ and write
$$
 P(v)=\sum_i\max(v_i,0),\quad M(v)=P(-v),\quad
 \mathcal C=\{v:M(v)\le cP(v)\}.
$$
The [finite theorem](proof.md) is slightly stronger. All segments below stay in $[L,H]^3$ and a critical base point $K^*=\beta_c(J)J$ is interior unless stated otherwise. Here $J$ is a vector of three positive coupling strengths. We take $\beta_c$ to be the infimum of inverse temperatures with positive plus-boundary spontaneous magnetization. No particular critical point is a numerical input.

## Infinite-volume comparison

If $K'-K=v\in\mathcal C$, then
$$
 m^+(K')\ge m^+(K),\qquad G_{K'}(z)\ge G_K(z),
$$
where $G$ denotes the infinite-volume free two-point function. This also orders $\chi=\sum_zG(z)$ and every exponential length $\xi_b=[\lim_n -n^{-1}\log G(nb)]^{-1}$, $b\in\mathbb Z^3\setminus\{0\}$. Supermultiplicativity of $G$ by GKS gives the limit. Subcritical summability and exponential decay follow from [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050).

To see the boundary step, decompose $v$ into coordinate increases and positive multiples of $e_j-c e_i$ with $v_j>0,v_i<0$. Allocate each negative demand $-v_i/c$ among the positive supplies $v_j$. For one such transfer, at each origin vary the forward $j$-bond by one unit and decrease the two $i$-bonds by $c\theta,c(1-\theta)$, respectively, where
$$
 C_*=a+(1-3/20)b,\qquad \theta=(a-3b/20)/C_*
$$
and $a,b$ here are the local coefficients in (3) of the finite proof. The derivative is nonnegative by (4), $c<C_*$ and individual monotonicity. For coordinate increases vary just the forward bond.

Sum these changes over the origins of a large inner cube and interpolate them simultaneously through time 1. Every interior edge receives its prescribed change exactly once in total. Edges crossing the boundary receive a fraction of that change with the same sign. Thus all couplings stay between their old and new values. Local inhomogeneity presents no approximation since the theorem allows independent values in the box. Take a finite free or wired outer box with ample spare room, for instance ten layers on every side. All required balls are then in its bulk.

For the wired test start at $K$ everywhere. Central connection to the wired vertex equals the plus mean. After interpolation, conditioning outside a slightly smaller cube bounds the new central mean above by the all-plus exterior at $K'$ by spin ordering. Let both cubes exhaust the lattice.

For the free test prescribe a homogeneous **final** graph at $K'$. Initialize each edge at its target minus its allocated increment. Every edge starts between $K$ and $K'$, and the smaller cube starts exactly at $K$. The initial correlation dominates that in the smaller free box at $K$ by deleting the exterior. Interpolate as above and exhaust. This construction accounts for partially changed edges of either sign at the inner boundary.

## Logarithmic thermal powers and the location of the transition

Suppose $v(t)$ stays bounded with $\liminf_{t\downarrow0}(cP(v(t))-M(v(t)))>0$. Choose $0<\delta<\Delta$ such that $v(t)-\delta K^*$ is strictly in the cone and $\Delta K^*-v(t)$ is strictly positive for small $t$. For the plus sign and the minus sign respectively,
$$
 m^+((1+\delta t)K^*)\le m^+(K^*+tv(t))\le m^+((1+\Delta t)K^*),
$$
$$
 Q((1-\Delta t)K^*)\le Q(K^*-tv(t))\le Q((1-\delta t)K^*),\qquad Q=\chi,\xi_b .
$$
Both points lie strictly on their intended sides. Indeed the ordered test can move slightly down its ray and retain a positive lower magnetization bound, and the disordered test can move slightly up its ray while retaining a zero upper magnetization bound. Dividing $-\log m^+$ or $\log Q$ by $\log(1/t)$ shows equality of lower and upper powers separately with the corresponding thermal powers. The fixed multipliers of $t$ do not affect these envelopes. For instance, a gain of one unit against a loss of $1/200$ is now allowed in this limiting comparison.

For two distinct interior critical vectors their difference $w$ satisfies
$$
 cP(w)\le M(w)\le P(w)/c.
$$
Otherwise slightly move one endpoint into order and the other into disorder while retaining the forbidden strict comparison. In particular if $J_1$ increases by $d>0$ at fixed $J_2,J_3$ and the respective critical inverse temperatures are $s,s'$, substitution gives
$$
 \frac{s'd}{J_1+180(J_2+J_3)}\le s-s'
 \le \frac{s'd}{J_1+(J_2+J_3)/180}.
$$
These arguments strengthen the explicit constants of [Yu §§5–6](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md). Earlier qualitative cone results for magnetization include [Bezuidenhout, Grimmett and Kesten, Theorems 1–3](https://www.statslab.cam.ac.uk/~grg/papers/potts.pdf).

## Pressure and integrated energy response

There is a useful way to include the singular behavior of the pressure without supposing a sign for a mixed quadratic form on two arbitrary signed perturbations. Let $p_N$ be the zero-field log partition function per site on a cubic torus. Its $k$-th coupling derivative is the average nearest-neighbour correlation in direction $k$. It is the expectation of an increasing FK function, the spatial average of the indicators that the two ends of each $k$-edge are connected. Hence the Hessian has nonnegative entries. In every row, the smallest entry is at least $c$ times the largest, and the same is true of every column by symmetry.

For either sign $\varepsilon=\pm1$ form the convex centered remainder
$$
 B_N(h)=p_N(K^*+\varepsilon h)-p_N(K^*)-\varepsilon h\cdot\nabla p_N(K^*).
$$
Its gradient at $h$ is the integral from 0 to 1 of $\nabla^2 p_N(K^*+\varepsilon u h)h\,du$. At $h=\delta tK^*$ the gradient is nonnegative with its smallest component at least $c$ times the largest, by the column bounds. Its scalar product with $v(t)-\delta K^*$ is nonnegative. At $h=tv(t)$ every gradient component is nonnegative by the row bounds. Apply the supporting-plane inequality first at $\delta tK^*$ and then at $tv(t)$ to get
$$
 B_N(\delta tK^*)\le B_N(tv(t))\le B_N(\Delta tK^*).           \tag{12}
$$
The finite-range pressure limit exists by partitioning large boxes into smaller boxes and bounding the cut-bond log factors by the sum of their absolute couplings. Boundary conditions change the pressure by a vanishing surface-to-volume term. At criticality [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4](https://arxiv.org/pdf/1311.1937) gives zero magnetization. Each coordinate reflection preserves the couplings, the crossing bond matrix has positive eigenvalues and the anisotropic walk has an integrable inverse quadratic singularity in three dimensions. Thus the plus and minus states coincide by stochastic ordering. Local weak limits of the tori give this unique state, so $\nabla p_N(K^*)$ converges. This limit is also the gradient of the pressure by uniqueness, or by continuity of local moments as the coupling tends to the unique-state point and integration along segments.

Consequently (12) holds for the infinite-volume remainder $B$. It is strictly positive along the thermal ray for small positive $t$. Indeed the thermal Hessian form on the tori contains the sum of diagonal single-bond variances weighted by the squares of the positive thermal couplings, and all cross covariances are nonnegative by GKS. The single-bond variance has a uniform positive lower bound by conditioning one endpoint with its field bounded by $6H$. This gives $B(tK^*)\ge c_0 t^2$ with $c_0>0$. Thus the lower and upper logarithmic powers of the centered pressure remainder agree with the thermal ones throughout the strict cone.

For a **fixed** such $v$, either one-sided derivative of $b_v(t)=B(tv)$ lies between $b_v(t)/t$ and $b_v(2t)/t$. Hence its two powers (logs divided by $\log t$) are the pressure remainder powers minus one. This concerns an integrated energy response. If in addition $b_v''(t)$ exists throughout a punctured interval and has a finite logarithmic power $-\alpha$, then necessarily $\alpha\le1$ and the first derivative has power $1-\alpha$. For the lower bound integrate the power estimates by the mean value theorem over $[t/2,t]$. For $\alpha<1$ use the same upper estimates on successive dyadic intervals down to zero and $b_v'(0)=0$. At $\alpha=1$ use boundedness of the first derivative instead. Thus existing power exponents of this type agree between fixed strict-cone approaches to the same base point. No existence assumption on heat-capacity powers is needed for (12).

The [separate threshold argument](levels.md) describes a condition for comparing exponents at **distinct fixed shapes**. Establishing it generally is still open.
