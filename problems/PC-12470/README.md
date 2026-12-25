# A joint heat-mode and conductance test for the zero-pressure FPUT chain

**Partial result for [PC-12470](https://openrsi.foundation/openrsi-physics/commons/p/PC-012470/).** The bulk is deterministic. For the reservoir experiment we take free ends, each in a Langevin bath of fixed friction $\gamma>0$, and work in stretches, eliminating global translation. We give a positive variational formula for the steady linear conductance in terms of the chain's equilibrium heat correlations. It supplies an exact error term for testing an effective heat profile. For an absorbing equilibrium-injection Lévy walk we derive the amplitude that the same formula must approach, proving the boundary limit even for atomic flight times. We also exclude this renewal description at microscopic times.

The **large-time, large-size limits for the nonlinear chain remain open**. The criterion below makes no identification of a finite-size fit with a hydrodynamic limit.

## 1. The test

Use $k_B=1$, unit masses and spacing, $V(r)=r^2/2+\beta r^4/4$, $\beta>0$. Write
$$
 c=\tfrac12+\operatorname{Var}_T(V)/T^2,\qquad
 \langle f(r)\rangle_T=\frac{\int f(r)e^{-V(r)/T}\,dr}{\int e^{-V(r)/T}\,dr}.
$$
This is the heat capacity per site. At zero pressure the bulk energy fluctuation is the linear heat mode. Indeed it has zero static covariance with stretch and momentum by parity and independence. The mean energy current is velocity times pressure up to orientation, so its first differential vanishes at zero pressure and velocity. The pressure also vanishes identically along the zero-stretch thermal family, so its energy derivative there vanishes.

Suppose the normalized infinite-system heat core at wave number $\xi t^{-1/\alpha}$ tends to $\exp(-D|\xi|^\alpha)$, $1<\alpha<2$, $D>0$. Let $\ell=N-1$. A common constant-speed walk with independent fair direction at renewal, tail $\Pr(\tau>t)\sim b t^{-\alpha}$, and absorbing reservoirs sampling the equilibrium incoming flux requires
$$
 \boxed{\displaystyle
 \lim_{N\to\infty}\frac{\kappa_N}{\ell^{2-\alpha}}
 =cD\,\frac{B(1-p,p)}
 {2(\alpha-1)B(p,p)J_\alpha},\quad
 p=\alpha/2,\quad J_\alpha=\Gamma(1-\alpha)\cos(\pi\alpha/2).} \tag{1}
$$
Here $\kappa_N=\ell$ times steady linear conductance. There is no adjustable speed or flight-time scale in (1). If the packet variance has leading coefficient $m>0$ in $m t^{3-\alpha}$, the speed is fixed too,
$$
 v^{2-\alpha}=\frac{mJ_\alpha(\alpha-1)(2-\alpha)(3-\alpha)}{2D}.
$$
Conversely these scalar tests suffice for **matching just these leading observables** by a walk. Choose this speed (or any positive speed if only the core was specified), and choose a Pareto duration with minimum $a$, tail $(a/t)^\alpha$ for $t\ge a$. Its $b/\mathbb E\tau=(\alpha-1)a^{\alpha-1}/\alpha$ can match any required positive value. This does not imply emergence of renewals in the chain.

The exponent and the beta profile underlying (1) are known from [Dhar, Saito and Derrida, equations (11)–(16)](https://arxiv.org/pdf/1207.1184). Our additions are a microscopic quadratic-form test and its stationary justification for the unpinned chain, a direct discrete exit argument controlling the singular injection layer without a continuum closure, and the joint test using the bulk stable coefficient.

## 2. A positive formula from the microscopic dynamics

Let $r_i=x_{i+1}-x_i$ and $F=V'$. In the bulk, $\dot r_i=p_{i+1}-p_i$ and $\dot p_i=F(r_i)-F(r_{i-1})$, with missing exterior forces zero. At $j=1,N$ add $-\gamma p_j\,dt+\sqrt{2\gamma T_j}\,dW_j$ with independent noises. The equilibrium measure at equal temperatures is the product of the above stretch laws and centered Gaussians of variance $T$ for momenta.

Take $N\ge3$. Partition the energy into independent cells $e_i$ by keeping the two endpoint kinetic energies alone, assigning $V(r_i)$ to kinetic site $i$ for $2\le i<N$, and also assigning $V(r_1)$ to site 2. This changes only a bounded set of cells from the usual bulk convention. Put $f_i=(e_i-\langle e_i\rangle)/T$, $C_{ij}=\langle f_i f_j\rangle$ diagonal, and let $d_i$ denote unit coordinate vectors. Let $L$ be the backward generator at equilibrium, $P_t=e^{tL}$, and define
$$
 R_{ij}(z)=\int_0^\infty e^{-zt}\langle f_i P_t f_j\rangle\,dt,\quad
 M_z=C R(z)^{-1} C,\quad E=d_1d_1^T+d_Nd_N^T,\qquad z>0.
$$
Then $R(z)$ is symmetric positive definite and
$$
 K_z=M_z-zC-\gamma E\succeq0,\qquad K_z{\bf1}=0.
$$
A sign for individual off-diagonal entries is unnecessary. The steady response is
$$
 \boxed{\displaystyle
 \frac{\kappa_N}{\ell}=\lim_{z\downarrow0}
 \min_u\{u^T K_z u+z u^TCu+\gamma[(1-u_1)^2+u_N^2]\}.} \tag{2}
$$
The order of limits in (2) matters. In particular the equilibrium correlation is for the chain with equilibrium contacts, rather than a closed ring with a chosen time cutoff.

**Proof of the matrix assertions.** Momentum reversal conjugates the generator to its equilibrium adjoint by integration by parts. Equivalently, reverse a splitting into Hamiltonian evolution and exact Ornstein–Uhlenbeck steps, both Gibbs preserving, and pass to the diffusion limit by localization. Since the cells are even, $R$ is symmetric. For $F_v=\sum_i v_i f_i$ and $w=(z-L)^{-1}F_v$ we have
$\langle w,F_v\rangle\ge z\|w\|^2$
by contraction in equilibrium $L^2$, giving strict positivity. For $v=R^{-1}Cu$ the orthogonal projection of $w$ on the cells is $F_u$. The symmetric generator part $S$ acts on endpoint cells as $-2\gamma$ and annihilates the rest. Thus the cross terms between $F_u$ and $w-F_u$ in the dissipated quadratic form vanish. The cells belong to both generator domains by polynomial moments and Itô's formula. Consequently
$$
 u^TM_z u=\langle w,(z-L)w\rangle
 \ge z u^TCu+\gamma(u_1^2+u_N^2)
$$
using $C_{11}=C_{NN}=1/2$. Total energy obeys $(z-L)F_{\bf1}=z F_{\bf1}+2\gamma(f_1+f_N)$. Apply the resolvent and project to prove the row-sum assertion.

**Steady response.** Raise only $T_1$ by $\epsilon$. The derivative of the stationary expectation of a polynomial $a$ is
$$
 \left.\partial_\epsilon\langle a\rangle_\epsilon\right|_0
 =\int_0^\infty\left\langle\frac{\gamma(p_1^2-T)}{T^2}\,P_t a\right\rangle dt . \tag{3}
$$
We justify the stationary derivative below. The left bath supplies $\gamma(T_1-\langle p_1^2\rangle_\epsilon)$, equal to the steady through-current by energy balance. Its derivative is $\gamma-4\gamma^2R_{11}(0)$. The minimum in (2) is $\gamma-\gamma^2d_1^TM_z^{-1}d_1=\gamma-4\gamma^2R_{11}(z)$, proving (2). Related open-chain response formulas are discussed in [Dhar et al.](https://arxiv.org/pdf/1008.4687).

For any proposed profile $h$ let $\mathcal Q_z(h)$ denote the objective in (2) and $r_z=M_z h-\gamma d_1$. Completing the square gives the exact subtraction
$$
 \min_u\mathcal Q_z(u)
 =\mathcal Q_z(h)-r_z^T C^{-1}R(z)C^{-1}r_z . \tag{4}
$$
For example take $h_i=1-I_{(i-1)/\ell}(p,p)$, where $I$ is the regularized incomplete beta function. If the scaled trial cost tends to the right side of (1) after multiplication by $\ell^{\alpha-1}$, then matching the walk is equivalent to vanishing of the likewise scaled second term. It is sufficient that $\|R(z)\|_{\rm op}=O(\ell^\alpha)$ and $\|r_z\|_2=o(\ell^{1/2-\alpha})$ in the iterated limit, since $C^{-1}$ is uniformly bounded. A trial cost below the prediction by a fixed scaled gap already rules out the common walk. These are tests on equilibrium observables, with no need to generate a nonequilibrium steady state. We do not assert the stated asymptotic estimates on the chain.

## 3. Why the stationary derivative exists at each fixed size

We include details because strong uniform mixing in **size** would be a much stronger assumption. The constants in this section may depend arbitrarily on $N$. The method is related to the high-energy estimates for pinned networks of [Cuneo et al.](https://arxiv.org/pdf/1712.09413). Here the translation coordinate is absent and there are no pinning terms.

Write $H$ for total energy and $D_t=\int_0^t(p_1^2+p_N^2)\,ds$. For sufficiently small $a>0$, uniformly for both temperatures near $T$, the exponential martingale inequality gives
$$
 \mathbb E_x\exp(a H_t +a\gamma D_t/2)
 \le \exp(aH_0+a\gamma(T_1+T_N)t).
$$
Indeed the drift of energy is $\gamma(T_1+T_N)-\gamma(p_1^2+p_N^2)$ and the martingale bracket rate is at most $2\gamma\max_j T_j (p_1^2+p_N^2)$. Localization bounds exit probabilities and excludes explosion. Choose $a$ so the estimate also holds with $2a$.

For $H_0=b_0$ large rescale momenta by $b_0^{-1/2}$, stretches by $b_0^{-1/4}$ and time by $s=b_0^{1/4}t$. On $0\le s\le1$ the limiting dynamics is the isolated pure quartic chain at energy one. The harmonic force has coefficient $b_0^{-1/2}$, friction $O(b_0^{-1/4})$ and the additive noises $O(b_0^{-5/8})$. On the compact limiting energy surface, the minimum of the integrated squared endpoint speeds on this interval is strictly positive. Otherwise the first momentum vanishes identically, so the first stretch vanishes identically, then the second momentum does, recursively contradicting unit energy. By compactness and continuous dependence on the additive driving paths, for all large $b_0$,
$$
 D_1\ge c_0 b_0^{3/4}
$$
except on an event of probability at most $C\exp(-c_1 b_0^{5/4})$, by the Brownian maximum bound. Only the first rescaled block was used. The exponential estimate on the good event and Cauchy–Schwarz on its complement imply $P_1^\epsilon W\le \rho W+C$, $W=e^{aH}$, for some $\rho<1$ uniformly at nearby temperatures.

For clarity, compact energy sets admit a uniform one-step minorization. Lift a stretch point to positions, fixing the final particle's arbitrary initial position. Prescribe a smooth path for $x_N$ with the right control zero. Its equation determines
$x_{N-1}=x_N-F^{-1}(-\ddot x_N-\gamma\dot x_N)$.
Then $x_{i-1}=x_i-F^{-1}(F(x_{i+1}-x_i)-\ddot x_i)$ for $i=N-1,\ldots,2$. Each recursion brings in the next two jets for the new position and velocity with nonzero leading coefficients because $F'\ge1$. Thus arbitrary initial and final positions and velocities can be fixed by polynomial Hermite interpolation of the endpoint jets of $x_N$. The left acceleration determines a smooth control. This construction depends smoothly on the target, so the endpoint derivative in smooth control directions is onto in stretch-momentum space.

Here is the minorization argument in more detail. At a path reaching the origin select finitely many smooth driving directions whose endpoint derivatives form a basis. Decompose the Brownian drivers into their coordinates along these directions (orthonormalize their derivatives in $L^2$) and an independent Gaussian remainder. The coordinates have positive densities. The remainder has positive probability in every uniform neighborhood of the corresponding control remainder, by Brownian full support and continuity of the coordinate functionals by integration by parts. Conditional on that neighborhood, the endpoint map in the coordinates has an invertible Jacobian near the selected values. The inverse function theorem gives a common small ball about the origin covered with uniformly bounded Jacobian determinant from above. This persists locally in initial data and temperatures by continuous dependence on the paths and parameters, including first derivatives in the coordinates. Compactness gives a finite cover and a common positive density lower bound on a ball.

The drift and minorization yield uniform exponential convergence in the $W$-weighted norm. One direct proof couples the one-step kernels, using the common part with probability at least $\delta$ when $W(x)+W(y)\le R_0$. For unequal points use cost $2+\eta(W(x)+W(y))$ and zero on the diagonal. Outside, the expected cost contracts uniformly by the drift when $R_0>2C/(1-\rho)$. Inside, the upper bound $2(1-\delta)+\eta(\rho R_0+2C)$ is less than 2 for small enough $\eta>0$. This gives geometric contraction in weighted total variation by coupling, existence by completeness and uniqueness by convergence from each point. The exponential estimate covers fractional times.

Finally, with $\mu$ the equilibrium measure and $P^\epsilon$ the perturbed semigroup,
$$
 \mu P_t^\epsilon-\mu
 =\epsilon\int_0^t \left[\gamma(p_1^2-T)T^{-2}\mu\right] P_s^\epsilon\,ds .
$$
Indeed the sole generator difference is $\epsilon\gamma\partial_{p_1}^2$ and its adjoint on the explicit Gaussian density gives the bracket. Equivalently differentiate the action of the forward semigroup on the equilibrium density. For a domain justification, smooth compact densities lie in the forward generator domain in $L^1$ by the local diffusion equation (or by Itô's formula for the inverse stochastic flow on a compact localization). Multiplying the Gibbs density by smooth energy cutoffs gives convergence both of the densities and of their formal forward images in $L^1$, by exponential tails and polynomial coefficients. Closedness gives the displayed identity. It extends to polynomial tests by the exponential bound. The signed source has zero mass and finite $W$ moment, so the integral to infinity is uniformly absolutely convergent on such tests by the previous contraction. Continuous dependence at each fixed time and uniform integrability now give (3).

## 4. The walk calculation, including the reservoir layer

Write $\mu_\tau=\mathbb E\tau$. For equilibrium sampling the residual time has density $\Pr(\tau>t)/\mu_\tau$. Each completed signed flight has displacement $\pm v\tau$. Its characteristic function at small $k$ is
$1-b v^\alpha J_\alpha |k|^\alpha+o(|k|^\alpha)$
by integrating against the rescaled tail, using $1-\cos y=O(\min(y^2,1))$. Here $J_\alpha=\alpha\int_0^\infty(1-\cos y)y^{-1-\alpha}dy$, evaluated by a Laplace integral. The central limit on scale $t^{1/\alpha}$ therefore has $D=b v^\alpha J_\alpha/\mu_\tau$. To replace the renewal count by $\lfloor t/\mu_\tau\rfloor$, restrict to a window of $\epsilon t$ indices by the law of large numbers. The maximal partial sum over either side of this window, divided by $t^{1/\alpha}$, vanishes in probability as $\epsilon\downarrow0$ by the symmetric maximal inequality and the deterministic-count limit. Initial residual and final age are tight by equilibrium sampling. The velocity autocorrelation is $v^2\mu_\tau^{-1}\int_t^\infty\Pr(\tau>y)\,dy$, since a renewal erases direction. Twice its integral against $t-s$ on $0<s<t$ gives the variance coefficient stated in Section 1.

At a fresh renewal in $(0,\ell)$ let $H_\ell(x)$ be the right-exit probability, extended by 0 and 1 on the exterior half-lines. It is harmonic for jumps $Y=\pm v\tau$. The first crossing during a flight and crossing by its endpoint coincide. We establish
$$
 H_\ell(\ell x)\longrightarrow H(x)=I_x(p,p),\qquad
 H_\ell(y)\le C\left(\frac{1+y}{\ell}\right)^q,\quad y>0,
 \quad \alpha-1<q<p . \tag{5}
$$

For the first assertion the scaled generator $\ell^\alpha\mathbb E[f(x+Y/\ell)-f(x)]$ converges, for bounded continuous $f$ smooth near a compact observation interval, to a positive constant times
$$
 \int_0^\infty[f(x+s)+f(x-s)-2f(x)]s^{-1-\alpha}\,ds .
$$
Convergence is uniform there by symmetric cancellation, the truncated second moment bound $O(\delta^{2-\alpha})$ on the scaled small-jump part, and tail convergence on the remaining compact annuli followed by a tail bound. Extend $H$ as above. The integral vanishes inside $(0,1)$. Integrate by parts to get the difference between the right and left integrals of $H'(y)|y-x|^{-\alpha}$ with equal small cuts. Indeed put $w=y/(1-y)$ and $a=x/(1-x)$. The integrand times $dy$ is proportional to $w^{p-1}|w-a|^{-2p}dw$ on both sides. Inversion $w\mapsto a^2/w$ exchanges them, with cutoff mismatch $O(\delta^{2-\alpha})$.

Use $H((x+\delta)/(1+2\delta))$ as test to keep $[0,1]$ away from singularities. Its one-step error is uniformly $o(\ell^{-\alpha})$ and its exterior error is $O(\delta^p)$. Mean steps to exit are $O(\ell^\alpha)$ since any jump longer than $\ell$ exits. Telescoping to exit, then taking $\delta\downarrow0$, proves the first assertion.

For the second, $x_+^q$ has strictly negative limiting generator at 1. The integral above, after integration by parts and $y=s/(1+s)$ on the positive side, is
$$
 \frac q\alpha\int_0^1 y^{-\alpha}
 [(1-y)^{\alpha-q-1}-(1-y)^{q-1}]\,dy<0.
$$
The large-jump bound remains valid by $q<\alpha$. Hence $\mathbb E[(x+Y)_+^q]\le x^q$ for all sufficiently large $x$. Translate by a fixed sufficiently large $B_0$ and set the function to zero at $y\le0$, which only lowers the interior expectation. Stopping this nonnegative supermartingale at exit gives (5).

Incoming flux from the left has equilibrium residual **length** density $\Pr(\tau>y/v)/(v\mu_\tau)$. Therefore the transmission probability is
$$
 P_\ell=\int_0^\infty H_\ell(y)\frac{\Pr(\tau>y/v)}{v\mu_\tau}\,dy .
$$
This includes flights crossing without any interior renewal. For $y<1$ the contribution is $O(\ell^{-q})$. Above 1, set $y=\ell x$ and multiply by $\ell^{\alpha-1}$. The integrand is dominated by $C\min(x^q,1)x^{-\alpha}$ using (5), so
$$
 \ell^{\alpha-1} P_\ell\to\frac{b v^{\alpha-1}}{\mu_\tau}
 \int_0^\infty H(x)x^{-\alpha}\,dx
 =\frac{b v^{\alpha-1}}{\mu_\tau}\,
 \frac{B(1-p,p)}{(\alpha-1)B(p,p)} .
$$
The last equality is integration by parts. The linear incoming energy flux difference is $cv\,\Delta T/2$ for symmetric equilibrium velocities and heat capacity $c$. Multiply by transmission and by length, then substitute $D$ to obtain (1). A different injection or reflection law need not have this amplitude.

## 5. A microscopic obstruction and what remains

In the bulk Gibbs ensemble take $e_i=p_i^2/2+V(r_i)$ and normalize its Fourier covariance by $T^2c$. The derivative of the cell energy is the discrete difference of $p_{i+1}F(r_i)$. Distinct currents have zero equal-time covariance. Skew symmetry of the Hamiltonian generator and momentum reversal give the expansion
$$
 1-\frac{4\sin^2(k/2)}{2}\frac{\langle F^2\rangle_T}{Tc}\,t^2+O(t^4).
$$
One can work on a periodic stretch chain with unconstrained stretch sum (the sum is conserved). The remainder is uniform in volume by bounding the squared norm of the second generator derivative of the normalized Fourier sum. This derivative is a sum of centered fixed-range polynomials with finite overlap. In contrast the equilibrium walk characteristic function has an additional $v^2 k^2 t^3/(6\mu_\tau)+o(t^3)$ for $t>0$, after its quadratic term $-v^2 k^2 t^2/2$. This follows from the velocity correlation near zero and $|X(t)-X(0)|\le vt$. Even the long-wavelength curvature cannot agree for all microscopic times. The test concerns a possible **emergent** law.

The [review of Lévy walks](https://arxiv.org/abs/1410.5100), [FPUT transport review](https://arxiv.org/pdf/2602.15512), [wave kinetic study](https://arxiv.org/abs/2605.19308) and [mode-resolved simulation](https://arxiv.org/abs/2610.09936) motivate distinguishing effective spreading from microscopic motion. The missing steps are a fixed-anharmonicity long-time heat limit and bounds on the contact equilibrium form in (2) at the corresponding scale. Neither follows here from a kinetic limit.

Run `python -I -B -X utf8 check.py` with NumPy and SciPy. The quadratic-chain control compares (2) and (4) with a separate steady Lyapunov response. The renewal control solves a discrete-duration exit problem with continuous residual injection. These are checks of normalization and finite-size identities. The script does not infer a nonlinear-chain exponent.
