# PC-7159 · Conductance lower bounds using a test transported by the harmonic flow

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Partial result for [PC-7159](https://openrsi.foundation/openrsi-physics/commons/p/PC-007159/), building on our [#8736](https://openrsi.foundation/openrsi-physics/commons/r/PCR-8736/). Use the same free ends, positive fixed temperature $T$ and friction $\gamma$, unit pinning $U(q)=q^2/2$ and $N\ge2$. Constants may depend on the fixed model. For the joint temperature derivative $g_N$ of the current at equilibrium I obtain

* $g_N\ge(CN)^{-5N}$ in the previous model $V(r)=r^2/2+\alpha(1-\cos r)$, $0<\alpha<1$, improving the exponent $6N$.
* $g_N\ge [C\log(eN)]^{-N}$ in the fixed nonlinear model $V(r)=r^2/2+\alpha b(r)$, where $b$ is any nonzero smooth even bump supported in $1<|r|<2$ and $0<\alpha\|b''\|_\infty<1$. For instance use a positive bump on $5/4<|r|<7/4$. Only the second proof uses an exactly harmonic patch.

These are finite-chain bounds. Neither gives the positive finite limiting conductivity.

### Transfer identity

Use the corrector in §1–4 of [the earlier proof](https://openrsi.foundation/openrsi-physics/commons/r/PCR-8736/) for the dynamics with two Langevin baths. It applies unchanged to the bump because the drift is a stable linear field plus bounded smooth perturbation with bounded derivatives, and curvature is uniformly positive and bounded. In particular its fixed-length minorization, polynomial moment and Poisson regularity arguments require no analyticity. For the conductance question see [Dhar and Spohn](https://arxiv.org/abs/1909.09835).

Write $A=p\cdot\partial_q-F\cdot\partial_p$ with $F$ the potential gradient, $M=\partial_q F$, $D_i=\partial_{p_i},Q_i=\partial_{q_i}$ and $k_i=V''(q_{i+1}-q_i)$ on internal bonds, zero at the ends. With equilibrium inner products at $T$, the earlier Poisson construction gives $\Psi=H+\phi$, $Z_i=D_i\Psi$ and
$$
 A\Psi=S=\gamma T(D_1^*e_1+D_N^*e_N),\quad Z_1=e_1,\quad Z_N=p_N+e_N,\quad
 \|e\|_2^2=Tg_N/\gamma .
$$
Here $\phi$ solves the equilibrium generator equation $L\phi=\gamma(p_1^2-T)$. Commuting first $D_i$ and then $Q_i$ through $A$ yields
$$
 k_i Z_{i+1}=(M_{ii}+A^2)Z_i-k_{i-1}Z_{i-1}-(AD_i-Q_i)S.
$$
Pair this with a test divided by $k_i$ and iterate backwards from $Z_N$. Transferring derivatives to the test, $A^*=-A$, leaves at most $C^N$ branches, each ending in a pairing with $e_1$ or $e_N$. Each branch uses the multipliers $k_j,1/k_j,M_{jj}$ and at most $2N+1$ differentiations. Before a terminal forcing branch only powers of $A$ occur between multipliers. At termination one uses $D_j(D_i^*A+Q_i^*)$, up to signs and constants. Thus ordinary spatial or momentum derivatives only occur at the end, at most twice. The extra direct pairing with $e_N$ comes from subtracting it from $Z_N$.

### A fixed energy cutoff

Use the test $p_N\chi(H)$ where $0\le\chi\le 1$ is smooth, one on $H\le1$, supported in $H\le2$. Since $A\chi=0$, $A$ never differentiates this cutoff. All coordinates on the support are bounded by 2. For the cosine spring, take a complex polydisc of fixed small radius $d$ there with $\alpha\cosh(2d)<1$. The multipliers and maximum components of the first-order coefficients are bounded uniformly. Cauchy's estimate in the instantaneous direction of the vector field in maximum norm, with radius loss $d/(4N+4)$ per differentiation, bounds each terminal test by $C^N N^{2N+1}$. Derivatives on the cutoff are bounded at the terminal step as well.

The equilibrium mass of $H\le2$ is at most $C^N/N!$ by a ball volume estimate in $2N$ dimensions. Also $H\le C|z|^2$ for $z=(q,p)$, so on a smaller fixed ball the integral of $p_N^2\chi$ gives at least $c^N/N!$, absorbing polynomial factors. The partition function lies between $c^N$ and $C^N$ by quadratic comparison. The transfer and Cauchy–Schwarz give
$$
 c^N/N!\le C^N N^{2N+1}(N!)^{-1/2}\|e\|_2.
$$
Squaring proves the first improvement.

### A long harmonic segment

For the bump model write $B_t$ for the harmonic linear flow, with harmonic Hamiltonian $H_0$. Both $\|B_t\|_{2\to2}$ and the maximum row sum of its generator are bounded independently of $t,N$ (the generator is constant, and the quadratic stiffness spectrum lies in $[1,5]$). Use a fixed small grid spacing $a>0$ with $\|B_s\|_{\infty\to\infty}\le2$ for $|s|\le a$. Set
$$
 G(z)=\prod_{0\le ja\le 4N+2}\ \prod_{i=1}^{2N} b_0((B_{-ja}z)_i)^{4N},
$$
where $j$ ranges over nonnegative integers and $b_0$ is a smooth cutoff valued in $[0,1]$, one on $[-1/32,1/32]$ and zero outside $[-1/16,1/16]$. On the support of $G(B_t z)$ for $0\le t\le 4N$, all initial coordinates have modulus at most $1/8$ by the grid bound. The transfer multipliers are constant there, and $A$ equals its harmonic counterpart on a neighborhood.

Use the probability density $w$ of a sum of $2N+3$ independent uniforms on $[0,1]$ and the test
$$
 p_N\int w(t)G(B_t z)\,dt.
$$
The distributional derivatives $w^{(k)}$ through $k=2N+1$ have total variation at most $2^k$ by differentiating distinct convolution factors. When $A$ strikes $G(B_t z)$, move $\partial_t$ to $w$ by integration by parts. Iterates of $A$ on $p_N$ are linear with coefficient row sum bounded by $5^k$ (or a larger absolute base). Thus only the last two ordinary differentiations ever hit a cutoff at fixed $t$.

Let $a_N$ be the Gibbs expectation of $G$. By harmonic invariance the same value holds for every $G_t=G(B_t z)$ in this time interval, because their supports lie where the two Hamiltonians agree. Pointwise derivatives of $G_t$ through order two are bounded by $C N^C G_t^{1-1/(2N)}$, by the product rule, the $O(N^2)$ factors and the flow bound. Each terminal test has $L^2$ norm at most $C^N\sqrt{a_N}$, since $2-1/N\ge1$. For the initial pairing put $I_t=\langle p_N^2 G_t\rangle$. Gaussian integration by parts and Cauchy–Schwarz yield
$$
 a_N=I_t/T-\langle p_N D_NG_t\rangle
 \le I_t/T+C N^C\sqrt{I_t}\, a_N^{(1-1/N)/2}
$$
by concavity applied to $G_t^{1-1/N}$. Hence $I_t\ge c^N a_N^{1+1/N}$. Transfer gives $g_N\ge c^N a_N^{1+2/N}$.

Finally, under the harmonic Gibbs law at $T'=c_0/\log(eN)\le T$, each sampled coordinate has variance at most $T'$. With $c_0$ small, a Gaussian union bound makes all sampled coordinates at most $1/32$ in modulus with probability at least $1/2$. On this event $G=1$ and the two Hamiltonians agree. Comparing the densities using $Z_0(T')/Z_0(T)=(T'/T)^N$ and $Z(T)\le C^N Z_0(T)$ gives $a_N\ge[c/\log(eN)]^N$. This proves the second bound. The remaining logarithm comes from confining a complete harmonic trajectory to the patch for time of order $N$.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
