# A proposed sharp lower bound for the hard-sphere Huang–Yang term

**Partial result for PC-3303.** Write $e_{\rm hc}$ for the energy per volume in the balanced periodic model of the question, with hard distance $a$. I obtain the candidate one-sided bound
$$
 \liminf_{\rho\downarrow0}
 \frac{e_{\rm hc}(\rho)-\frac35(3\pi^2)^{2/3}\rho^{5/3}-2\pi a\rho^2}
 {a^2\rho^{7/3}}
 \ \ge\ C_{\rm HY},\qquad
 C_{\rm HY}=\frac4{35}(11-2\log2)(9\pi)^{2/3}.
$$
The matching upper bound remains open here. **Status.** The exact source identity below is independent of the transfer step. Treat the sharp liminf as conditional on the uniform kinetic estimates in Section 3 until the norm dependence of all contractions in GHNS Lemmas 5.3–5.6 has been checked independently. The argument uses substantial estimates of [Giacomelli, Hainzl, Nam and Seiringer, arXiv:2505.22340, v2 (GHNS)](https://arxiv.org/pdf/2505.22340). It requires checking the dependence of their **kinetic** square on the source. Section 3 below gives the transfer of those estimates, the main technical point for review. I do not assume uniformity of their final energy theorem, which applies to fixed $L^2$ potentials, or reprove their fermionic contraction estimates from scratch.

The idea is to put a positive smooth **source** just inside the forbidden region. On any admissible state the pair field vanishes there. This gives an exact relation between the pair-creation, mixed and high-high terms. One can dispense with the potential-square estimate in §4 of GHNS, where a bare potential norm could become large.

## 1. Definitions and the hard-core identity

Take the thermodynamic limit at each fixed density first. Use completely filled free Fermi balls as in GHNS (2.4), which suffice for the thermodynamic energy in the question. Set $\mathcal V=L^3$, $d=\rho/2$ and $k_F=(6\pi^2d)^{1/3}$. At finite $L$ use the actual free densities and Fermi radii in the corresponding discrete expressions. Terms tending to zero per volume as $L\to\infty$ at fixed density are denoted by $o_L(1)$, with no uniformity in $\rho$ required.

Use the particle-hole transform $R$ of GHNS (2.5)–(2.9), $\psi=R^*\Psi$, and their $u,v$ for the projections outside and inside the Fermi balls. Write $u_{\sigma,x}=a_\sigma(u_x)$ and $v_{\sigma,x}=a_\sigma(v_x)$ for particle and hole annihilation fields. The physical annihilation field becomes $u_{\sigma,x}+v_{\sigma,x}^*$. The kinetic energy less the free kinetic sum is exactly $\langle H_0\rangle$, with $H_0$ the sum of $||r|^2-k_F^2|$ times the excitation occupations. This uses balance of hole and particle counts separately for each spin. Expectations are in $\psi$. Denote by $\mathcal N$ the excitation number and by $\mathcal N_b$ its restriction to $||r|-k_F|>k_F^{1+b}$, as in (2.14).

Let $W\ge0$ be smooth, radial and supported strictly inside $|x|<a$, periodized on the box. Write $g=\int_{\mathbb R^3} W$ for the mass before periodization. For fields use the squared norm obtained by applying to $\psi$ and integrating $dx\,dy\,W(x-y)$. For the unlike-spin pair write
$$
 A=u_{\downarrow,y}u_{\uparrow,x},\quad
 B=v_{\downarrow,y}^*v_{\uparrow,x}^*,\quad
 D=u_{\downarrow,y}v_{\uparrow,x}^*+v_{\downarrow,y}^*u_{\uparrow,x}.
$$
In this norm $A+B+D=0$, directly from the wave function support. The three interactions $Q_j[W]$ in GHNS (2.12) have expectations $2\operatorname{Re}(A,B)$, $2\operatorname{Re}(A,D)$ and $\|A\|^2$ for $j=2,3,4$, respectively. Thus
$$
 \langle Q_2[W]+Q_3[W]\rangle=-2\langle Q_4[W]\rangle,\qquad
 \langle Q_4[W]\rangle=\|B+D\|^2
 =\mathcal V d^2g+\langle E_{\rm corr}[W]\rangle. \tag{1}
$$
The last equality is precisely normal ordering the unlike-spin terms of GHNS (2.12). The number terms cancel by (2.8). No same-spin exchange energy enters. All field identities with $W$ can be read as integrated forms on fixed finite-particle sectors, since $W$ is bounded for each density and the low projections have finite rank.

Set $n=\langle\mathcal N\rangle/\mathcal V$, $n_b=\langle\mathcal N_b\rangle/\mathcal V$. In the proof of GHNS (2.13) the coefficient is proportional to $\|W\|_1=g$. Hence
$$
 |\langle E_{\rm corr}[W]\rangle|/\mathcal V
 \le Cg(\rho^{1+b/6}n+\rho\sqrt{n n_b}),\quad 0\le b<1. \tag{2}
$$
We also need $|\langle Q_3[W]\rangle|/\mathcal V\le Cg\rho n$. Indeed replace $A$ by $-B-D$. The mixed norm $\|D\|^2$ is bounded by $Cg\rho\langle\mathcal N\rangle$ using $\|v_{\sigma,x}\|\le\sqrt d$ and integration of the high field. In $(B,D)$ the single contraction of the repeated low-spin pair gives zero after integration by $uv=0$. In each remaining normal-ordered term there are three low fields and one high field. Move one annihilator to each side of the inner product (one side uses the adjoint of a creator), retaining the high annihilator on the right and two low fields bounded by $\sqrt d$ each in between. Cauchy–Schwarz with weight $W$ and (2.9) give the same bound. This is also the mixed calculation following GHNS (6.5) with weight $W$.

## 2. Source and scalar integral

In fixed units take $h\downarrow0$ with $h=o(\rho^{1/3})$, for example $h=a(\rho a^3)^{1/2}$. Use any smooth radial nonnegative bump in $a-h<|x|<a-h/2$, of mass $g=8\pi(a-2h)$. Define
$$
 \phi_\infty(x)=\frac1{8\pi}\int\frac{W(y)}{|x-y|}\,dy,\qquad
 J=2\int |\nabla\phi_\infty|^2=\int W\phi_\infty.
$$
Newton's shell formula gives $0\le\phi_\infty\le(a-2h)/(a-h)<1$ and $J\le g$. In fact $0\le g-J\le C h$ since $\phi_\infty\ge (a-2h)/a$ on the support. This is a genuine scattering source for the auxiliary smooth potential $W/(1-\phi_\infty)$, but we will not need its norm.

Let $I_L$ be the **positive** scalar sum subtracted in GHNS Proposition 2.10, divided by $\mathcal V$, with $2|p|^2\widehat\phi(p)=\widehat W(p)$ at $p\ne0$ and regularizer $\varepsilon=\rho^{2/3+\delta}$, $\delta=1$. The $p=0$ summand is excluded by the projection constraints. Its thermodynamic limit is
$$
 I=\frac1{(2\pi)^9}\int_{|r|,|s|\le k_F}dr\,ds\int_{\mathbb R^3}dp\
 \frac{|\widehat W(p)|^2{\bf1}_{|r+p|,|s-p|>k_F}}
 {|r+p|^2-|r|^2+|s-p|^2-|s|^2+2\varepsilon}.
$$
The Riemann limit is taken with a smooth fixed source and positive regularizer. Then
$$
 d^2 J-I=C_{\rm HY}a^2\rho^{7/3}+o(\rho^{7/3}). \tag{3}
$$
Indeed Plancherel gives the first term by replacing the indicator and reciprocal denominator by $1/(2|p|^2)$. Rescale all momenta by $k_F$ and average $p$ with $-p$. In scaled variables the difference outside $|p|>5$ is uniformly $O(|p|^{-4})$ before multiplying by the bounded squared transform, by cancellation of the linear term. For bounded $p$, use $1/(2|p|^2)$ and the integrable majorant $[(1-|r|^2)+(1-|s|^2)]^{-1}$ on the unit balls. The transform at $k_F p$ tends pointwise to $8\pi a$ by bounded mass and support. The resulting subtracted integral is exactly GHNS (1.4), with value (1.5) at equal densities, giving (3). In particular $I=d^2 g+O(\rho^{7/3})$.

## 3. What is used from the kinetic square, and why the constants survive

Use the operators $T_\sigma(r),S_\sigma(r)$ in GHNS Definitions 2.7–2.8 with the same momentum cutoffs and periodic zero-mean $\phi$ defined by
$$
 -2\Delta\phi=W-g/\mathcal V.
$$
Here and below $W$ on the box denotes its periodization. We use GHNS §5 and the counting argument (6.9)–(6.17) **with $W$ in the source positions**. To spell out the transfer, the following is the list of kernel bounds and changes in those calculations.

1. **Lemma 3.2 bounds.** Uniformly, $\|\Delta\phi\|_1+\|\phi\|_\infty+\|\nabla\phi\|_2\le C$. The first follows from the equation. The periodic zero-mean Green kernel for $-2\Delta$ is bounded in absolute value by $C(\operatorname{dist}(x,0)^{-1}+L^{-1})$, by scaling the unit torus kernel and subtracting its local fundamental singularity. Convolution with $W$ is uniformly bounded by the shell formula (at most a bounded number of relevant images). Integration by parts gives the gradient bound. For a smooth high pass at $P\asymp\rho^{1/3-\gamma}$ the low-pass projection is convolution with a uniformly $L^1$-bounded kernel by periodizing the rescaled Schwartz function. This gives the same bounds on either part. On a smooth dyadic band of scale $Q\ge cP$, the inverse Laplacian multiplier with zero or one derivative has convolution $L^1$ norm at most $C Q^{-2}$ or $C Q^{-1}$ by the same scaling. Summing against the mass of $W$ yields
$$
 \|\phi_>\|_1\le C P^{-2},\qquad
 \|\nabla\phi_>\|_1\le C P^{-1},\qquad
 \|\phi_>\|_2\le C P^{-1/2}.
$$
The last follows by summing the squared Fourier bound $|\widehat\phi(p)|\le g/(2|p|^2)$ with the volume normalization when $LP$ is large. These estimates include the shifted cutoff of GHNS (5.90).

2. **Lemmas 5.1–5.2, the linear terms.** In the first term of (5.13) the factor $2|p|^2\widehat\phi(p)$ gives exactly $\widehat W(p)$ on the allowed modes. Thus the periodization error (5.16) vanishes, and similarly $I_d$ in (5.23) vanishes, since terms with zero transfer contain disjoint projections. No estimate using the bare potential is needed at (5.16) or (5.32). For $I_e$ in (5.23) keep $W$ itself in (5.33), without majorizing by the bare potential. In absolute value the expectation is bounded by a constant times
$$
 \rho^{1/2}\sqrt{g\langle Q_4[W]\rangle}
 \left(\sum_\sigma\int\|a_\sigma(u_y^{>\alpha})\psi\|^2dy\right)^{1/2}
 \le C\rho^{1/6+\alpha}\sqrt{\langle Q_4[W]\rangle\langle H_0\rangle}.
$$
This uses Cauchy–Schwarz in $W(x-y)\,dx\,dy$ and kinetic cost at least $c\rho^{2/3-2\alpha}$ on the indicated modes. All remaining terms of those two lemmas use the kernels in item 1 or the projection estimates of §3.

3. **Quadratic terms.** Use GHNS Lemmas 5.3–5.6 with their proofs in §§5.4 onward. The definitions of $T,S$ only involve the source through $\phi$. The kernel estimates used there are the bounds of item 1 and $|p|^2|\widehat\phi(p)|\le g/2$. In particular the two-Laplacian convolution costs $\|\Delta\phi_>\|_1^2$, not $\|\Delta\phi_>\|_2^2$, and the pointwise product $(\Delta\phi_>)\phi_>$ costs at most $\|\Delta\phi_>\|_1\|\phi_>\|_\infty$. Time integrals use the potential-independent projections of §3. The quadratic terms proportional to $\|\nabla\phi\|_2^2$ in (5.4) and (5.8) still cancel by (2.8). The counting argument in (6.12)–(6.16) uses these same bounds on the $T$ contractions, with the scalar term in (6.15) needing only the Fourier bound above. Smoothness needed to perform the expansions is available for each fixed density.

Thus the applications below invoke the cited estimates **at the level of their proofs** with uniformly bounded input norms. Applying Theorem 1.2 as a black box to the density-dependent auxiliary potential would be insufficient. In particular we do not use their Proposition 2.9.

## 4. A priori control without a matching trial state

For a liminf lower bound it suffices to treat states with
$$
 t=\langle H_0\rangle/\mathcal V\le 8\pi a d^2+C_0\rho^{7/3}+o_L(1)
$$
for any fixed $C_0>C_{\rm HY}a^2$ since higher energies already suffice. This is a case split, with no assumption about an upper bound for hard spheres. One can work on a hypothetical violating sequence of thermodynamic energies and use sufficiently large boxes at each density. The free kinetic Riemann sum error can be made arbitrarily small there. In all bounds below one takes $L\to\infty$ first, suppressing $o_L(1)$ terms.

The Pauli shell count gives $n\le C\rho^{7/6}$ by splitting at radial distance $\rho^{1/2}$ from $k_F$, with cost at least $c\rho^{5/6}$ per excitation outside. Also (1)–(2) at $b=0$ give $\langle Q_4[W]\rangle/\mathcal V\le C\rho^2$. Write $\widetilde t$ for the expected kinetic square per volume replacing the excitation annihilators by $\widehat a_{r,\sigma}+T_\sigma(r)$, as in GHNS (2.26). Use $\gamma=1/10,\ \delta=1$ and $\kappa=1/10000$. Lemmas 5.1 and 5.3 as in GHNS (6.2) give
$$
 t+\langle Q_2[W]\rangle/\mathcal V
 \ge\widetilde t-I-C(\rho n+\rho^{7/3}).
$$
Indeed the error (5.4) at $b=0$ costs $O(\rho n+\rho^{2/3+\gamma}t)$ and (5.2) is smaller at these parameters. By (1), the rough mixed-term bound and (2), the left side is $t-2d^2g+O(\rho n)$. Hence (3) gives
$$
 \widetilde t\le C(\rho n+\rho^{7/3}).
$$
This recovers the input (6.8) without (6.3). For $1\le\eta\le C\rho^{-1/3}$ use (6.17) to bound excitation density outside radial width $\eta\rho^{2/3}$ by
$$
 C\eta^{-1}(\rho^{-1}\widetilde t+n+\rho^{4/3}).
$$
Inside the shell Pauli gives $C\eta\rho^{4/3}$. First take $\eta$ a large fixed constant to absorb $n$ and then take $\eta=k_F^{1+b}/\rho^{2/3}$. This yields
$$
 n\le C\rho^{4/3},\qquad n_b\le C_b\rho^{(5-b)/3},\qquad 0\le b<1.
$$

## 5. Final bound

Use the full kinetic completion, GHNS Proposition 2.10 with Section 3 above, at the parameters in (2.42), namely $\gamma=1/10,\ \alpha=7/40,\ b=1/20,\ \delta=1$. Drop the nonnegative kinetic square. With the preceding estimates, (2.43) becomes
$$
 t+\langle Q_2[W]+Q_3[W]\rangle/\mathcal V
 \ge -I-O(\rho^{7/3+1/120}).
$$
For example (5.33) costs $O(\rho^{2+1/6+\alpha})$, and $\rho^{1-3\gamma/2}\sqrt{n n_b}=O(\rho^{7/3+1/120})$. The accompanying script checks the exponent arithmetic in the other error terms. Now (1)–(2) show
$$
 t\ge 2d^2g-I-O(\rho^{7/3+1/120})
 =d^2(2g-J)+C_{\rm HY}a^2\rho^{7/3}+o(\rho^{7/3}).
$$
Since $2g-J\ge g=8\pi(a-2h)$ and $h=o(\rho^{1/3})$, this proves the proposed liminf bound. The argument only uses the unlike-spin exclusion, which every state of the question obeys.

The [cluster-expansion upper estimate, Theorem 1.2](https://arxiv.org/pdf/2301.08005) allows a hard core but its error at fixed scattering length is $O_\epsilon(\rho^{7/3-\epsilon})$. It does not close the limsup. Related proposals [#5704](https://github.com/OpenRSI-Foundation/physics-commons/issues/5704) and [#7198](https://github.com/OpenRSI-Foundation/physics-commons/issues/7198) ask about different observables.

## Research record

[PC-3303](https://openrsi.foundation/openrsi-physics/commons/p/PC-003303/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational checks cover the kinetic-square error exponents, the pre-normal-ordering support identity in a two-site model and the shell energy comparison. They do not certify the transfer of the analytic estimates.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
