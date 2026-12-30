# A Debye–Hückel upper bound for mobile electrons and protons

Feng-Yuan Kuang (Huazhong University of Science and Technology) · [PC-90660](https://openrsi.foundation/openrsi-physics/commons/p/PC-090660/) · Proposed partial result, pending review

## Two-component target

In a Dirichlet cube of volume $\Omega=4N/\rho$, take $N$ particles of each of the four labels (two spin populations of electrons of mass one, two of positive particles of fixed mass $M_+>0$). The particles are fermions within each label. Write $\sigma_i=\pm1$ for the charge, $K=\sum_i-\Delta_i/(2M_i)$ and $U=\sum_{i<j}\sigma_i\sigma_j/|X_i-X_j|$. There is **no background**. Let $f_N,f_N^0$ be the canonical free energies per physical volume for $K+U$ and $K$. At every fixed $\beta>0$, with $\rho$ the **total particle density** and $\kappa^2=4\pi\beta\rho$, I obtain
$$
 \limsup_{\rho\downarrow0}\limsup_{N\to\infty}
 \frac{\beta(f_N-f_N^0)}{\kappa^3}\le -\frac{1}{12\pi}. \tag{1}
$$
This is one direction of the two-component extension in [#5223](https://github.com/OpenRSI-Foundation/physics-commons/issues/5223). Equal per-species density $\rho_e$ would give $\kappa^2=8\pi\beta\rho_e$. The iterated upper limits allow every integer $N$, so existence of a thermodynamic limit is unnecessary. At fixed particle number the Coulomb form is infinitesimally kinetic-form bounded by the relative-coordinate Hardy inequality and Cauchy–Schwarz, giving finite partition functions. The proof does not give a matching lower bound. A classical comparison with point particles of both signs would encounter the divergent short-range attractive Boltzmann weight.

[Qian #5593](https://github.com/OpenRSI-Foundation/physics-commons/issues/5593) and [#5886](https://github.com/OpenRSI-Foundation/physics-commons/issues/5886) address the one-component law. I adapt the latter's [cell method, §§5–9](https://github.com/JD-AI-Research-Labs/physics-commons-pc90660/blob/74acf79ab48b2068cf6cd0674bf6245248b43577/upper.md) and use its [ideal estimates and Coulomb comparison, §§2,4](https://github.com/JD-AI-Research-Labs/physics-commons-pc90660/blob/74acf79ab48b2068cf6cd0674bf6245248b43577/lower.md). The changes are a joint tilt of both mobile species, signed singular pair sums, species-dependent heat kernels and control of the charge of every global assignment, including cell-count remainders. See [Brydges and Martin](https://arxiv.org/abs/cond-mat/9904122) for the physical context and [#5571](https://github.com/OpenRSI-Foundation/physics-commons/issues/5571) for bibliographic clarification about jellium.

## 1. Canonical trial populations

Fix a large dimensionless length $R$, $V=R^3$. Let $n=\rho/\kappa^3$, $m=\lfloor nV/4\rfloor$, $\nu=4m/V$. First take $N\to\infty$ at fixed small $\rho$. Use $a=\lfloor(N/m)^{1/3}\rfloor$ cells per direction, $P=a^3$ cells, each of physical side $B=(4N/(P\rho))^{1/3}$. In each spin label the residual $e=N-Pm=O(m a^2)$ has $e/P\to0$. Put $b=\lfloor\sqrt m\rfloor$. There are $J=(2b+1)^4$ types of the form $(m+j_1,\ldots,m+j_4)$, $|j_i|\le b$.

Use $\lfloor(P-e)/J\rfloor$ copies of each type and $e$ more cells with all four counts $m+1$. Fill the remaining fewer than $J$ cells with counts $m$. Average over distinct assignments of this histogram uniformly. Each label has exactly $N$ particles. The average charge per cell is zero and the population distribution tends to uniform over the types. The residual cells use already allowed types. An overbar below denotes histogram averaging. We use the finite histogram in all intercell estimates before taking its limit.

Let $D=(0,R)^3$, $d=B/R$, and $x=X/d$. Then
$$
 \kappa d\longrightarrow c=(\nu/n)^{1/3},\qquad
 4\pi\beta\nu/d\longrightarrow c^2
$$
in the first limit, with $c\to1$ under dilution. The interaction in temperature units in scaled coordinates is $4\pi\beta\nu/d$ times
$$
 U_\nu(h)=\frac1{2\nu}\sum_{i\ne j}\sigma_i\sigma_j h(x_i,x_j),
 \qquad h(x,y)=\frac1{4\pi|x-y|}.
$$
In one cell of type $\gamma$, let $F_\gamma$ be the free canonical state and $\Gamma_\gamma$ the trial below. Take their trial products at each assignment using the exterior-product identification on disjoint Dirichlet supports. Zero extension preserves the kinetic forms. Distinct assignments have orthogonal particle-count sectors. The variational upper bound for $\beta\Omega(f_N-f_N^0)/P$ is the mean within-cell relative entropy plus the full mean interaction in temperature units per cell, plus the ideal cost
$$
 P^{-1}\log Z^0_{\rm whole}-\overline{\log Z^0_\gamma}
 -P^{-1}\log(P!/\prod_\gamma P_\gamma!) \tag{2}
$$
for histogram counts $P_\gamma$.

The cost (2) has upper limit bounded by $C+C_{\beta,M_+}m/B_*+C_{\beta,M_+}m^2/B_*^3$ where $B_*=cR/\kappa$. Indeed for mass $M$ the one-particle Dirichlet heat trace is at most $a_M B^3$ and at least $a_M B^3(1-C_{\beta,M}/B)$ with $a_M=(M/(2\pi\beta))^{3/2}$. For $r$ fermions the trace is its $r$-th power divided by $r!$ times the probability of no repeated mode in $r$ independent thermal draws. The largest mode probability is $O_{\beta,M}(B^{-3})$, giving log loss $O_{\beta,M}(r^2/B^3)$ for these counts. After the volume and mass factors cancel by exact counts, Stirling gives $\tfrac12\log m+O(1)$ per label using the limiting type law. The last term of (2) tends to $-\log J=-2\log m+O(1)$, canceling all four logarithmic costs. In the dilute limit $m/B_*\to R^2/(16\pi\beta)$ and $m^2/B_*^3\to0$.

## 2. Joint tilt

Hold $R$ and the mode cutoff $l$ fixed. Errors below are in the iterated limit and uniform in type. In a cell of total count $r$ set $Q=\sum_i\sigma_i$, $s=Q/\sqrt{4m}$, so $|s|\le2$ and $r=4m+O(\sqrt m)$. Choose a real orthonormal basis of $L^2(D)$ with each function smooth up to the closed cube and each derivative bounded for a fixed mode, starting with $\phi_0=V^{-1/2}$, for instance Neumann cosines. Write $H$ for the integral operator of $h$ and $A$ for its compression to modes $1,\ldots,l$. Set
$$
 Z_j=\nu^{-1/2}\sum_i\sigma_i\phi_j(x_i),\quad Z_0=s,\qquad
 W=\exp[-Z_{1:l}^{\mathsf T} A Z_{1:l}/2],\quad
 \Gamma=\frac{F^{1/2} W F^{1/2}}{\mathbb E_F W}.
$$
Expectations use position diagonals. This weight is symmetric within each label and bounded by one by Coulomb positivity. Thus $\Gamma\le F/\mathbb E_F W$ ensures finite kinetic energy. As in #5886 (12)–(13),
$$
 D(\Gamma\Vert F)\le\frac{\mathbb E_F(W\log W)}{\mathbb E_F W}-\log\mathbb E_F W,
 \qquad
 \left|\mathbb E_\Gamma Y-\frac{\mathbb E_F(WY)}{\mathbb E_F W}\right|
 \le\frac{C_{R,l,\beta,M_+}\sqrt{\mathbb E_F Y^2}}{d\,\mathbb E_F W}. \tag{3}
$$
For entropy, approximate $W$ by simple functions and prepare $F^{1/2}P_iF^{1/2}/\operatorname{Tr}(FP_i)$ conditionally on classical spectral labels. Use data processing and lower semicontinuity. For the second inequality compare both arguments of $W$ in the squared kernel of $F^{1/2}$ and apply Cauchy–Schwarz. In the kinetic eigenbasis $(\sqrt{p_i}-\sqrt{p_j})^2\le\beta(E_j-E_i)(p_i-p_j)/4$ for Gibbs probabilities. The Dirichlet double commutator gives
$$
 \|[W,F^{1/2}]\|_{\rm HS}^2\le
 \frac{\beta}{4d^2}\mathbb E_F\sum_i M_i^{-1}|\nabla_i W|^2=O_{R,l,\beta,M_+}(d^{-2}).
$$
The signed derivative of each $Z_j$ costs $O_{R,l}(\nu^{-1/2})$ per particle and the Gaussian weight has bounded derivative. Truncation permits square-integrable real multiplication tests invariant under permutations within each label.

By Hadamard on each of four determinants and the no-repeat estimate, the ideal position law is dominated by $\exp(C_{\beta,M_+}m^2/B^3)$ times the product of normalized heat diagonals. This gives $o(1)$ total variation from that product. Each diagonal has density at most $1+O_{\beta,M_+}(1/B)$ relative to uniform. Thus the ideal law is dominated by a constant depending on $R,\beta,M_+$ times the independent uniform law. For the heat product the nonconstant signed modes have mean $O_{R,l,\beta,M_+}(\sqrt\nu/B)=o(1)$ even with unequal masses. Their covariance tends to identity since $\sigma_i^2=1$ and $r/\nu\to V$. The bounded triangular-array central limit theorem gives independent standard normals for each fixed collection of nonconstant modes. Also $\nu^{-1}\sum_a\phi_i(x_a)\phi_j(x_a)\to\delta_{ij}$ in probability. Both statements transfer by total variation. Therefore $\mathbb E_F W\to\det(I+A)^{-1/2}$, and the tilted covariance in the first $l$ nonconstant modes tends to $(I+A)^{-1}$, using bounded fourth moments by domination.

## 3. Attractive and repulsive singularities

For symmetric $K_0\in L^2(D^2)$ write $K_0=a_0+g(x)+g(y)+K_c(x,y)$ using its overall mean and centered row means under uniform probability, so $K_c$ has zero row means. Then
$$
2\nu U_\nu(K_0)=\sum_{i\ne j}\sigma_i\sigma_j K_c(x_i,x_j)
 +2\sum_i(\sigma_i Q-1)g(x_i)+(Q^2-r)a_0. \tag{4}
$$
Under independent uniforms the centered pair sum has variance $2r(r-1)\mathbb E K_c^2$ by vanishing singleton indices. The linear term has variance $4\sum_i(\sigma_i Q-1)^2\mathbb E g^2=O(m^2)\mathbb E g^2$. The constant has size $O(m)|a_0|$. By domination,
$$
 (\mathbb E_F |U_\nu(K_0)|^2)^{1/2}\le C_{R,\beta,M_+}\|K_0\|_{L^2(D^2)}.
$$
This includes the Coulomb kernel in three dimensions, with both signs and no diagonal self-energy.

Compress $H$ to modes $0,\ldots,j$ for fixed $j\ge l$. Each matrix entry $i,k$ pairs with $(Z_i Z_k-\nu^{-1}\sum_a\phi_i(x_a)\phi_k(x_a))/2$. The preceding bound gives uniform integrability. By (3) and the Gaussian limit, the constant mode contributes $H_{00}(s^2-1)/2$, mixed terms vanish, and nonconstant modes outside the tilt contribute zero in the limit. The tilted contribution is $\operatorname{Tr}(A((I+A)^{-1}-I))/2$. Pass $j\to\infty$ by the uniform kernel bound and (3). The right side of the entropy inequality tends to $[\log\det(I+A)-\operatorname{Tr}(A(I+A)^{-1})]/2$. Thus with $G(v)=v-\log(1+v)$, the cell entropy plus intra-cell energy in temperature units is bounded by
$$
 -\tfrac12\operatorname{Tr}G(A)+\tfrac12 H_{00}(s^2-1)+o(1). \tag{5}
$$
Here $4\pi\beta\nu/d\to1$ in the iterated limit. Taking subsequences along which $s$ converges justifies uniform error with actual $s$ retained.

## 4. Long-range interaction of the mobile cells

Let $g_\gamma$ be the mean signed density for $\Gamma_\gamma$ divided by $\sqrt\nu$. It is uniformly bounded in $L^2(D)$ at fixed $R,l$: under independent uniforms the second moment of $\sum_i\sigma_i\phi(x_i)/\sqrt\nu$ is bounded by $C_R\|\phi\|_2^2$ using $Q^2=O(m)$. Apply domination, the operator bound on $\Gamma$ and duality. Equation (3) and the centered tilted Gaussian limit give vanishing mean for each fixed nonconstant mode. By the global assignment constraint $\int\bar g=0$ exactly, even for finite volumes and unequal masses. Hence $\bar g$ tends weakly to zero, and $\langle\bar g,(-\Delta_{\rm Neu})^{-1}\bar g\rangle=o(1)$ by compactness on the mean-zero subspace.

Let $H_{ab}$ be the block of the Coulomb operator from cell $b$ to cell $a$. By conditional independence and uniform sampling of the histogram without replacement, the mean pairing for distinct cells is
$$
 \langle\bar g,H_{ab}\bar g\rangle
 -\frac{\overline{\langle g_\gamma-\bar g,H_{ab}(g_\gamma-\bar g)\rangle}}{P-1}.
$$
For the first term, adding its diagonals only increases the sum. Per cell the full sum is at most the preceding Neumann form: in the variational formula for the free-space Coulomb energy, drop the exterior gradient cost and allow separate potentials in every tile. Each repeated tile density has mean zero. For the second term the full Coulomb sum for any repeated $g_\gamma-\bar g$ is nonnegative even if its integral is nonzero. Thus the negative of the off-diagonal sum per cell costs at most $\overline{\langle g_\gamma-\bar g,H(g_\gamma-\bar g)\rangle}/(P-1)$. This vanishes in the first limit. These bounds use no independence assumption for the unconditional net charges.

Divide by $\kappa^3 B^3\to c^3R^3$ in the volume limit, then dilute at fixed $R,l$. Since $H_{00}=O(R^2)$, (2) and (5) yield an upper bound
$$
 -\operatorname{Tr}G(A)/(2R^3)+O_{\beta,M_+}(R^{-1}+R^{-3})
$$
for the left side of (1). Send $l\to\infty$. Finite compressions exhaust the mean-zero space and $0\le G(v)\le v^2/2$ for $v\ge0$ with $H$ Hilbert–Schmidt. By interlacing, removing one dimension loses at most $\|H\|=O(R^2)$. Restriction of the Coulomb variational formula to zero-boundary potentials bounds $H$ below by the Dirichlet inverse. The Dirichlet trace per volume tends to
$$
 (2\pi)^{-3}\int_{\mathbb R^3}G(|k|^{-2})\,dk=1/(6\pi)
$$
by the sine spectrum and radial integration by parts. The summand is bounded by $|k|^{-2}$ near zero and $|k|^{-4}/2$ at infinity, so the Riemann sum tails vanish uniformly by shell counts. Sending $R\to\infty$ proves (1).

## Reproduction

[Exact checks](check.py) cover signed pair centering, histogram remainders and cross-cell sampling. They do not verify the operator or limiting arguments. [Output](check_output.txt) · [Research record](log.md). OpenAI Codex assisted with research, drafting and checks.
