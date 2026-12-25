# PC-5357 · A first-sign-change bound for the critical three-site chain

**Partial result.** Take exactly the random sequential dynamics and the order of limits in [PC-5357](https://openrsi.foundation/openrsi-physics/commons/p/PC-005357/). Write $H(t)=C(0,t)$ and $R(t)=\min\{x\in\mathbb N:x\ge1,\ C(x,t)<0\}$. For all $t\ge1$ the negative set is nonempty and

$$
\frac{1}{17t^{1/4}}\le H(t)\le \frac{19}{10},
\qquad R(t)\le 1+312\sqrt{t}\ H(t).
$$

The first nonpositive site and the first zero of the spatial linear interpolant both obey the same upper bound. The choice of strict negativity permits earlier accidental zeros. In particular, if the first zero grows as $t^{1/z_c+o(1)}$ and $H(t)=t^{-\gamma+o(1)}$, then $1/z_c+\gamma\le1/2$. Even without a return exponent we get $z_c\ge2$ for a finite positive spreading exponent. If the return height scales as the inverse first-zero length, then $z_c\ge4$. Neither a power law nor single-scale behavior is needed for the inequalities.

[Pozderac et al., Fig. 6](https://arxiv.org/pdf/2210.02469) use this first-zero diagnostic. [Classen-Howes et al.](https://arxiv.org/abs/2408.10321) study freezing, blockages and transport. The bound below works without assumptions on connectivity of sectors, fragmentation statistics or equilibration. It does not distinguish the reported effective exponents or determine the asymptotic law.

## Infinite-volume dynamics for the given preparation

Let $\eta_j$ have independent law $\mathbb P(\eta_j=k)=2^{-k-1}$, $k\ge0$. It has mean one and variance two. Conditioned on the prescribed total and dipole this gives the finite initial law, because all configurations with fixed total have equal weight.

Here are details of equivalence of ensembles for the local observables used below. For any fixed number of deleted sites, the joint mass of the remaining sums of $(\eta_j-1)(1,j)$ at any fixed-site compensation $(O(1),O(L))$ is $(c+o(1))L^{-2}$ with the same $c>0$ as for no deletion and zero target. All joint masses are $O(L^{-2})$. To see this, Fourier invert in $(u,v)\in[-\pi,\pi]^2$. The centered characteristic function has modulus $(1+4(1-\cos s))^{-1/2}$, so the product is bounded by a constant times

$$
\exp\big[-c_1\sum_{j=0}^{L-1}(1-\cos(u+jv))\big]
$$

for some $c_1>0$ (each deletion costs at most a factor 3). For $|v|\ge 4\pi/L$ the geometric sum of phases has modulus at most $\pi/|v|\le L/4$. For $1/L\le|v|\le4\pi/L$ its ratio to $L$ stays uniformly below 1 by the sine quotient on this rescaled compact interval. For $|v|\le1/L$, use $h=u+(L-1)v/2$ modulo $2\pi$ in $[-\pi,\pi]$. The sum in the exponent equals $L-Q\cos h$ with $Q=\sum_j\cos((j-(L-1)/2)v)$. Here $Q\ge L\cos(1/2)$ and $L-Q\ge c_2L^3 v^2$ by the quadratic cosine bound. Thus after scaling $h=H_1/\sqrt L,\ v=V_1/L^{3/2}$ there is integrable Gaussian domination. The centered product tends to $\exp[-H_1^2-V_1^2/12]$ by the variance-two Taylor expansion. Deleting finitely many sites does not affect the limit and the compensation phase tends to one. This proves both mass estimates, uniformly in the positions of the deleted sites. Taking ratios yields local product convergence and a constant multiple of the product law as a dominating measure for any fixed window.

Each finite chain is stationary and reversible by pairing each allowed split with its reverse. At fixed $t$ the random choices in $\lfloor Lt\rfloor$ attempts converge locally to independent rate-one clocks on centers, each choosing a fair sign. To truncate this statement to a finite neighborhood, an influence from beyond distance $2m+2$ needs at least $m$ ordered overlapping clock rings. There are at most $3\cdot5^{m-1}$ possible center strings starting at a given target, and for a fixed string the expected number of realizations is at most $(Lt/(L-2))^m/m!$ by counting ordered attempts. The same tail bound with $t^m/m!$ per string applies in infinite volume. Boundary windows have vanishing fraction among origins. Together with uniform fourth moments at each time from stationarity, truncation and Cauchy–Schwarz give convergence of the connected two-time covariance at each fixed separation and time. We may therefore use the rate-one infinite process in product equilibrium. It is translation and reflection invariant. Its reversible strongly continuous $L^2$ semigroup is written $e^{-tA}$, $A\ge0$ (continuity follows first for bounded cylinder functions by the clock construction, then by density).

## A quartic estimate and a nonzero offsite budget

For finitely supported real $u$ write $F_u=\sum_i u_i(\eta_i-1)$ and $(\Delta u)_i=u_{i-1}-2u_i+u_{i+1}$. Define

$$
D_t(u,v)=\langle F_u,(1-e^{-tA})F_v\rangle
=2\sum_i u_i v_i-\sum_{i,j}u_i v_j C(j-i,t).
$$

The split is allowed with probability $1/4$, and its reverse with the same probability. The squared jump of $F_u$ is $(\Delta u)_i^2$ in either case. The rate $1/2$ per sign and the factor $1/2$ in the Dirichlet form give

$$
0\le D_t(u,u)\le t\langle F_u,A F_u\rangle
=\frac{t}{8}\sum_i(\Delta u)_i^2.
$$

The local drift is bounded for each such $F_u$ and gives the generator by the compensated clock formula. Both $D_t$ and the covariance kernel are positive semidefinite by the spectral theorem. In particular $|C(x,t)|\le H(t)$.

For $u=\delta_0$, $\langle F_u,A F_u\rangle=6/8$ and $|A F_u|\le 2$ since the central clock contributes at most one in absolute drift and each adjacent clock at most one half. Integrate $1-e^{-t\lambda}\ge\lambda/(1+\lambda)$ for $t\ge1$ against the spectral measure of $F_u$. Cauchy–Schwarz with factors $\sqrt{\lambda/(1+\lambda)}$ and $\sqrt{\lambda(1+\lambda)}$ gives

$$
2-H(t)\ge\frac{(3/4)^2}{3/4+4}=\frac9{76}>\frac1{10}.
$$

## A compact window detects a sign change

For integer $M\ge1$ take $u_i=(1-(i/M)^2)_+^2$, $U=\sum u_i^2$, $X u_i=i u_i$, and $w_x=\sum_i u_i u_{i+x}/U$. Then $0\le w_x\le1$, $w_0=1$, $w_x=0$ for $|x|\ge2M$. At least $M$ central sites give $U\ge81M/256$.

For $j=0,1,2$, the functions $z^j(1-z^2)_+^2$ are $C^1$ and have a.e. second derivative bounded in modulus by 8, by differentiating the three polynomials on $[-1,1]$. The triangular integral formula for second differences thus gives
$\|\Delta X^j u\|_2^2\le64(2M+1)M^{2j-4}$. Consequently

$$
D_t(X^ju,X^ju)/U\le 76 t M^{2j-4}.
$$

Expanding the spatial square and applying Cauchy–Schwarz for $D_t$ yields two simultaneous inequalities

$$
\sum_x w_x C(x,t)\ge 2-\frac{76t}{M^4},
$$

$$
\sum_x x^2 w_x C(x,t)
=\frac{2D_t(Xu,Xu)-2D_t(X^2u,u)}{U}
\le\frac{304t}{M^2}.
$$

Taking $M=\lceil7t^{1/4}\rceil$ in the first inequality gives $4M H(t)\ge39/20$, hence the stated lower bound on $H$.

Now suppose $C(x,t)\ge0$ throughout $|x|<2M$. If $M^4\ge1520t$, the nonnegative weights $w_x C(x,t)$ have mass at least $39/20$. For $H\ge1/2$ the offsite mass is at least $1/20$ by the one-site deficit, so the second moment is at least $1/(80H^2)$. For $H<1/2$, the interval $|x|\le1/(4H)$ carries mass at most $(1+1/(2H))H\le1$. The remaining mass alone gives a second moment at least $(19/20)/(16H^2)>1/(80H^2)$. Thus in either case $M\le156\sqrt t\, H$. When $M^4<1520t$ the same conclusion follows from $M<7t^{1/4}$ and $H\ge1/(17t^{1/4})$.

Arbitrarily large nonnegative windows are impossible. Apply the estimate at $M=\lfloor R(t)/2\rfloor$ if positive, using reflection symmetry. The case $R=1$ is immediate. This proves the bound.

## Reproduce

Run `python -B check.py` (standard library). The [exact checks](check.py) enumerate the local drift and Dirichlet form, check the constants and test all three window estimates for $1\le M\le128$. [Output](check_output.txt). The proof for every $M$ uses the derivative estimate above.
