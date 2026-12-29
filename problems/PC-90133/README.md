# A symmetry gap and the first correction to three-pursuer survival

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90133](https://openrsi.foundation/openrsi-physics/commons/p/PC-090133/) · Research extension · Not independently refereed

## Result and relation to the question

The [proposal #1683](https://github.com/OpenRSI-Foundation/physics-commons/issues/1683) asks about irrationality. [A-rated #3656](https://github.com/OpenRSI-Foundation/physics-commons/issues/3656) gives finite denominator and algebraic exclusions. I use the radial representation in section 1 of its [proof](https://github.com/hmyuuu/OP/blob/main/problems/PC-090133-brownian-pursuit-exponent-bounds/proof.md) and give a spectral argument that isolates a second term. **Irrationality stays open.** The separate [proposal #9206](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206) concerns a different pursuit limit.

For the initial condition in the question I obtain
$$
 \Pr(\tau>t)=C t^{-\beta}
 \left[1-\frac{3\beta}{4(4\beta+3)t}+O(t^{-1.07})\right].
$$
More generally, project any fixed strict-lead configuration orthogonally off the translation line to $r\theta$ in three dimensions. With $u_1$ the positive unit angular ground state, replace $C$ by $C_* r^{2\beta}u_1(\theta)$ for a universal positive $C_*$ and replace $3/4$ in the coefficient by $r^2$. Thus two configurations with the same projected radius have survival ratio $u_1(\theta)/u_1(\theta')+O(t^{-1.07})$, even for nonsymmetric starting directions. The estimates are uniform on compact interior sets. The key issue is exclusion of competing angular modes. Taylor expansion of the leading radial function alone would leave that unresolved.

## Angular comparison

Let $T$ be the question's spherical triangle and $c$ the equal-gap direction, the unit vector along the projection of $e_0$. In the zero-sum hyperplane put $v_i=\mathbf{1}/4-e_i$, $1\le i\le3$. A leader configuration $x$ in this hyperplane is $\sum_i(x_0-x_i)v_i$. Each generator has $c\cdot v_i=|v_i|/3$, so the triangle is inside the cap $c\cdot\theta>1/3$. We restrict to the subspace invariant under permutations of the pursuers. Survival as a function of the starting point is invariant there, since the terminal payoff is constant. The first eigenfunction is invariant by simplicity. By zero extension and min-max, the second invariant Dirichlet eigenvalue on $T$ is at least that on the cap.

Write eigenvalues as $\nu(\nu+1)$. I claim the second invariant cap degree exceeds $397/100$. Rotation by $2\pi/3$ allows only azimuthal indices divisible by three. For $|m|\ge3$ even the enclosing hemisphere has first Dirichlet degree $|m|+1\ge4$ in that sector, by odd reflection across its equator and the parity of spherical harmonics. For $m=0$ consider the normalized regular solution $P_\nu(\cos\psi)$, with polar angle $\psi$ from $c$. Its value at the cap rim is $\sum_{j\ge0}a_j$, where
$$
 a_0=1,\qquad a_j/a_{j-1}=(j-1-\nu)(j+\nu)/(3j^2).
$$
At $\nu=397/100$ the terms from $j=4$ are positive with subsequent ratios below $1/3$. Exact arithmetic gives $\sum_{j=0}^{13}a_j+a_{13}/2<-1/1000$. The regular solution therefore has an odd number of zeros in the cap interior, counted radially. It has at most two by Sturm comparison with $P_4(x)=(35x^4-30x^2+3)/8$, which has only two positive zeros. Here the regular pole boundary condition is shared, equivalently the radial equation is $(\sin\psi\,u')'+\nu(\nu+1)\sin\psi\,u=0$ with $u(0)=1$ and vanishing flux at zero. Sturm oscillation now puts the second radial eigenvalue strictly above the tested one. This proves the claim.

For the ground degree $\nu_1=2\beta$ I use only $\lambda_1<5.16$ from the certified $T_8$ entry of [Dahne and Salvy, Table 3](https://arxiv.org/pdf/2003.08095v2#page=17), implying $\nu_1<1.826$. No high-precision pursuit computation is required here.

## Radial expansion

Let $W$ be survival to time one. Brownian scaling evaluates it at $s\theta$ with $s=r/\sqrt t$. The equation $\Delta W+x\cdot\nabla W=0$ with absorbing sides gives radial coefficients in the orthonormal invariant eigenbasis
$$
 f_j(s)=A_j s^{\nu_j}\mathbb E e^{-s^2 U_j/2},
 \qquad U_j\sim{\rm Beta}(\nu_j/2,(\nu_j+3)/2).
$$
Indeed, substitution in $f''+(2/s+s)f'-\lambda_j f/s^2=0$ reduces to integration by parts in the beta density, and the other branch is unbounded. As in #3656, $|f_j(s)|\le e^{1/2}s^{\nu_j}|f_j(1)|$ for $0<s\le1$. Parseval gives angular $L^2$ remainder $O(s^{3.97})$ after the first mode. This bound holds pointwise on compact interior angular sets. Rescale the remainder to $y\mapsto R(sy)$ on $1/2<|y|<2$ inside the cone. The equation has drift $s^2y$ and its interior supremum bound by the annular $L^2$ norm is uniform for small $s$.

The positive first projection has $A_1=C_*>0$. It can be normalized without fitting a survival curve. As $s\to\infty$, $W(s\theta)\to1$ for every interior $\theta$, hence $f_1(s)\to\int_Tu_1\,d\theta$ by dominated convergence. In the beta integral substitute $v=s^2 U_1/2$ and bound by the integrable gamma density times a constant. With $\nu=\nu_1$ this gives
$$
 C_* = 2^{-\nu/2}\frac{\Gamma((\nu+3)/2)}{\Gamma(\nu+3/2)}
       \int_T u_1(\theta)\,d\theta .
$$
The first mode's relative quadratic term is $-s^2\nu_1/[2(2\nu_1+3)]$, with next radial error $O(s^4)$. The relative angular error decays at least as $t^{-(3.97-\nu_1)/2}$, proving the formula. In the original configuration $r^2=3/4$.

For background see [Ratzkin and Treibergs](https://arxiv.org/abs/math/0505274) on the cone formulation and [Biroli](https://arxiv.org/abs/2611.35079) on the ground degree. This calculation does not certify a new decimal expansion or a rationality test. Run `python -B check.py` to check the rim sign, gap arithmetic and radial coefficient using rational numbers.

Research, derivation, drafting and checks were carried out with OpenAI Codex. See the [research record](log.md), [check program](check.py) and [recorded output](check_output.txt).
