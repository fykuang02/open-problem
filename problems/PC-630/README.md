# PC-630 · A finite-temperature heat-current bound using only deterministic tests

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

For the [fixed-end quartic chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-000630/) with both potentials $r^2/2+r^4/4$, temperatures 2 and 1 and unit friction, I obtain a constructive lower bound
$$
 \frac{1}{2 B_N^2}\le J_N\le\frac12
$$
where $B_N$ below needs no unknown stationary average. This is a partial result. The lower bound can deteriorate very rapidly in $N$, so the [Fourier-law problem](https://arxiv.org/abs/math-ph/0002052) remains.

### The two bath scores

Let $H$ include both wall springs. Denote the potential gradient and Hessian by $F,M$, the Hamiltonian field by $A=p\cdot\partial_q-F\cdot\partial_p$, and stationary expectation by $\mu$, with density $\rho$. [Cuneo et al., Theorem 2.13](https://arxiv.org/pdf/1712.09413) supplies smoothness and exponential energy moments for each fixed size. Indeed the end baths control a path, the bond curvature is strictly positive, and the leading quartics have confining growth of equal degree and injective limiting spring force. The wall springs just augment the end pinning. Stationary local energy balance gives $J=2-\mu p_1^2=\mu p_N^2-1$. Stationarity of each spring energy equates this convention with the symmetrized interior current.

For $i=1,N$ set $s_i=\partial_{p_i}\log\rho+p_i/T_i$ on positive density. Then
$$
 \sum T_i\mu s_i^2\le J/2,\qquad
 \mu Af=\sum T_i\mu(s_i\partial_{p_i} f)
$$
for compact smooth $f$. To justify the inequality, test the density equation $0=-A\rho+\sum\partial_{p_i}(p_i\rho+T_i\partial_{p_i}\rho)$ with $\chi(H/R)\ell(\rho)$, where $\chi$ is a smooth energy cutoff, $\ell$ bounded smooth and $0\le u\ell'(u)\le1$. The Hamiltonian integral vanishes. Integration by parts gives
$\sum T_i\int\chi\ell'(\rho)|\partial_{p_i}\rho|^2=\sum\int\chi P(\rho)+o_R(1)$ with $P(u)=\int_0^u v\ell'(v)\,dv\le u$. Terms differentiating the cutoff vanish by the energy moments, using the primitive of $\ell$ vanishing at zero for the diffusion term. Let $R\to\infty$ and then take smooth truncations with $\ell'(u)\to1/u$ for $u>0$. Fatou gives $\sum T_i\mu|\partial_{p_i}\log\rho|^2\le2$. Expanding the squares gives the asserted bound. In particular $J\ge0$. The two projected scores along $p_i$ have correlations $-J/2,J$. Thus $J/2\ge J^2/[2(2-J)]+J^2/(1+J)$ and $J\le1/2$.

### A size-dependent energy cutoff from deterministic dynamics

For $R\ge1$ scale $(q,p,t)=(R^{1/4}x,R^{1/2}y,R^{-1/4}s)$ and put $u=R^{-1/4}$. Write $H_u$ for $H/R$ in the scaled variables, so all quadratic potential coefficients acquire $u^2$. Let $c_N$ be the minimum of $\int_0^1 y_1(s)^2 ds$ for the noiseless scaled motion with endpoint friction $u$ over $0\le u\le1$ and initial $1\le H_u\le2$. This is a positive computable constant. On the compact parameter set the deterministic trajectory stays in a fixed box by energy decrease. Vanishing of the integral would freeze $x_1$, hence $x_2$ by strict monotonicity of the spring force even at $u=0$, and successively all sites. Strict convexity leaves only zero. Compact minimization of this polynomial ODE functional can be bounded from below by finite meshes with validated flow errors, refining until strictly positive.

Let $K$ bound the maximum-row-sum norm of the scaled drift derivative on the box $|x_i|,|y_i|\le4$ for $0\le u\le1$. The deterministic motion on the above shell stays in the box of radius 2. Choose $R_0\ge1$ so $6R_0^{-5/8} e^K\le\min(1,\sqrt{c_N}/2)$. The two scaled bath noises have coefficients at most $2R^{-5/8}$. With probability at least $1/2$ both Brownian suprema over one scaled time are at most three, by reflection. Stopping at the box and using Gronwall shows the noisy path then has $\int_0^1 y_1^2ds\ge c_N/4$. By stationarity $\mu p_1^2\le 2$ gives
$$
 \mu\{R\le H\le2R\}\le16/(R c_N)\quad(R\ge R_0).
$$
So $\mu(H\ge R)\le32/(Rc_N)$.

### Propagation of the weak Gibbs identity

Use the hot reference and set $D_j=\partial_{p_j}-p_j/2$, $Q_j=\partial_{q_j}-F_j/2$. Define seminorm bounds on compact tests by
$$
 a(f)=\sqrt{\sum T_i\|\partial_{p_i}f\|_\infty^2},\qquad
 b_1(f)=\|f\|_\infty/\sqrt2.
$$
With $k_j=1+3(q_{j+1}-q_j)^2$ on internal bonds, recursively set
$$
 c_j(f)=b_j(Af)+a(D_jf),\quad
 b_{j+1}(f)=c_j(Ad)+a(Q_jd)+b_j(M_{jj}d)+b_{j-1}(k_{j-1}d),\quad d=f/k_j ,
$$
omitting the last term at $j=1$. The commutators $[D_j,A]=Q_j$ and $[Q_j,A]=-\sum M_{jk}D_k$ show inductively that $|\mu D_j f|\le\sqrt{J/2}\,b_j(f)$. Here the initial step uses the hot score and $D_k$ commutes with every curvature multiplier. Comparing the last site with its cold score gives
$$
 |\mu\partial_{p_N} f| \le\sqrt{J/2}\,(2b_N(f)+\|f\|_\infty).
$$
Indeed $\partial_{p_N}=2D_N-(\partial_{p_N}-p_N)$.

Take $f=p_N\chi(H/R)$ with $\chi$ valued in $[0,1]$, one up to 1 and zero after 2. Set $R\ge\max(R_0,64(1+4\|\chi'\|_\infty)/c_N)$. Then $\mu\partial_{p_N}f\ge1/2$ by the shell tail. Defining $B_N=2b_N(f)+\|f\|_\infty$ proves the result. Increasing any deterministic test norm to a certified upper bound is harmless. This adapts the equilibrium derivative propagation in [PC-7159](https://openrsi.foundation/openrsi-physics/commons/r/PCR-8736/) to a finite temperature jump and unbounded spring curvature.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
