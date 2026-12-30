# PC-2561 · A nonlinear diffusive-time work estimate

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

For the [specified quartic chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-002561/) take zero static tension and initial Gibbs temperature $T=T_\ell$. Use real smooth nonzero mean-zero drive $a f(s)$, with $a=\varepsilon/\sqrt n$ and fixed period. At each fixed $t>0$, for $n$ sufficiently large and $0<|\varepsilon|\le c_t^{\prime}/\sqrt n$, the **actual** expected work per length satisfies
$$
 c_t\varepsilon^2\ \le\ \frac1n\mathbb E\int_0^{n^2t}a f(s)p_n(s)\,ds\ \le\ C_t\varepsilon^2.
$$
This controls joint limits where [#7522](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7522/) controlled the derivative at each fixed size. The bounds do not identify its exact coefficient in joint limits. The order-one amplitude and hydrodynamic limit in the [motivation](https://arxiv.org/abs/2507.11319) remain open.

### Entropy and nonlinear moments

Set $M=n^2t$, let $\mu$ be equilibrium in stretches and momenta and $H_s$ relative entropy of the law $\rho_s\mu$ to $\mu$. Write $W_s$ for total expected work, $F_i$ for momentum reversal and
$$
 D_s=\sum_{i=1}^n\int(\sqrt{\rho_s}-\sqrt{\rho_s\circ F_i})^2d\mu .
$$
Then $H_s+2\gamma\int_0^s D_v\,dv\le W_s/T$. Hamiltonian transport preserves equilibrium, forcing adds exactly supplied work divided by $T$, Langevin dissipation is nonnegative, and the flip term follows from $(x-y)\log(x/y)\ge4(\sqrt x-\sqrt y)^2$.

For a direct justification one can alternate exact forced Hamiltonian transport with the exact endpoint OU and flip semigroup on a time mesh. The former is a volume-preserving translation of density along trajectories with Gibbs log-weight change exactly the work divided by $T$. The latter contracts entropy and gives the displayed flip dissipation by the finite sign-chain derivative conditional on absolute momenta, commuting the OU step. The split laws converge for fixed $n,M$ by truncating the smooth drift to a compact set and applying the local Lipschitz splitting estimate (the noise propagator is an OU convolution and signs, with expected local strong error $O(h^{3/2})$ over step $h$). Uniform fixed-horizon polynomial moments and exit control follow by applying the energy inequality below or its polynomial versions with stopping on both split flows. This also passes the integrated work. Entropy and the squared Hellinger distances in $D$ are weakly lower semicontinuous, so Fatou on noise substeps gives the inequality. For any observable odd at one flipped site, the difference of the two square roots and Cauchy–Schwarz give
$|\mathbb E_s O|\le \sqrt{D_s\mathbb E_s O^2}$.

The Gaussian equilibrium tail gives $\mathbb E_s p_n^2\le C(1+H_s)$ by entropy duality. With $B=\max_{s\le M}W_s$ the preceding inequalities give $B\le C|a|\sqrt{M(1+B)B}$. Hence $B\le C_t a^2 M=O_t(1)$. This upper estimate only needs $a^2M$ sufficiently small.

### A varying exponent for the driven density

The lower bound requires higher moments that entropy alone need not control. I show $\sup_{s\le M}\|\rho_s\|_{L^2(\mu)}\le C$ for $a^2 M$ sufficiently small. First cut the forcing to $a f(s)\psi(p_n/K)$ for $K\ge1$ and a fixed smooth even compactly supported cutoff equal to one near zero. Keep the Hamiltonian and flips together in one evolution step and alternate with the exact OU semigroup. During the joint step let $q=q(s)\in[2,3]$, $I=\int\rho^q d\mu$ and $h=\rho^q/I$. The force has negative Gibbs divergence
$$
 B=a f(s)[(p_n/T)\psi(p_n/K)-\psi'(p_n/K)/K].
$$
It is odd in $p_n$, bounded for fixed $K$, with $|B|\le C|a|(1+|p_n|)$ uniformly. Differentiating gives
$$
 \frac{d}{ds}\log\|\rho\|_q
 \le \frac{q'}{q^2}\int h\log h\,d\mu
 +\frac{q-1}{q}\int B h\,d\mu
 -c\gamma\int (\sqrt h-\sqrt{h\circ F_n})^2 d\mu .
$$
Indeed the conservative transport contributes zero and the flip bound follows by Cauchy–Schwarz integrating the derivative of $x^{q/2}$ between the two densities. For the cutoff dynamics these calculations hold along the smooth complete transport characteristics, whose Gibbs Jacobian is controlled by the bounded divergence. In those coordinates the flip terms are bounded composition operators over each finite interval. Starting at density one the upper and positive lower density bounds $\exp(\pm s\|B\|_\infty)$ follow by comparison, and are preserved by each OU step. Thus the differentiated integral is justified, even by integrating along characteristics without differentiating the density in phase space.

By oddness, the second term is absorbed by half the dissipation plus $C a^2\int(1+p_n^2)h\,d\mu$. Gaussian entropy duality bounds this cost by $C_0 a^2(1+\int h\log h\,d\mu)$ independently of $K,n$. Choose $q(s)=3-9C_0a^2 s$, with $9C_0a^2M\le1$. The derivative is then at most $C_0a^2$. The exact OU step contracts the norm at the current exponent, which advances only on the joint step. Consequently the final $L^2$ norm is at most $\exp(C_0a^2M)$. Pass to the continuous evolution at fixed cutoff by the same splitting argument above, and then to the uncut forcing by stopping before $|p_n|$ reaches the cutoff scale. These passages are at fixed $n,M$. The energy drift is bounded above by $C(1+\mathcal H)$ for total energy $\mathcal H$, uniformly in the cutoff, since the force stays bounded and flips preserve energy. This gives the required exit estimates by stopping, with higher moments obtained in the same way. The norm estimate passes by testing against bounded continuous functions and $L^2$ duality.

In particular $\sup_{s\le M}\mathbb E_s(1+r_n^4)^{3/2}\le C$ and the same for $p_i^2$ in place of $r_n^4$, by equilibrium integrability of the squared observables.

### Detection of the work

The mean equations for $P(s)=\mathbb E_s p_n$ and $R(s)=\mathbb E_s V'(r_n)$ are
$$
 P'=af-R-2\gamma P,\qquad
 R'=\mathbb E_s[V''(r_n)(p_n-p_{n-1})].
$$
The moment bounds and Hölder give $|P|+|R'|\le C_t\sqrt{D_s}$ by separate reversals for $n\ge2$. Also $|P(M)|+|R(M)|\le C\sqrt{W_M}$ by entropy duality for centered observables with equilibrium exponential moments. Both initial means vanish. Multiply the first equation by $f$ and integrate, moving the derivative onto $f$ and using a bounded periodic primitive of $f$ to move a derivative onto $R$. Consequently
$$
 |a|\int_0^M f^2\le C_t(1+\sqrt M)\sqrt{W_M}.
$$
Since the integral grows linearly, this gives the matching lower order. No truncation of the potential enters the equations.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
