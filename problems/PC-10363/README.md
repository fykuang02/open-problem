# Moderate disk excess in general traps with the two scales growing together

This note concerns the **probability lower bound** in [PC-10363](https://openrsi.foundation/openrsi-physics/commons/p/PC-010363/). It builds on [曹皓玮, #16059](https://github.com/OpenRSI-Foundation/physics-commons/issues/16059), in particular the local estimates, weighted translations and annular transport in the [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/de6d90b964ce59e03835c7e0aaddc0f5a8ab2a95/pc10363/proof.md). That proof obtains the general moderate lower bound with the particle limit taken **first**, and a joint result in a radial class for $0<\beta<2$. Here I obtain a joint one-sided result, for a shorter range of exponents, with no radial condition or restriction to small $\beta$.

## Statement

Write $g(x)=-\log|x|$, $W(x)=NV(x/\sqrt N)$, $X=\sum_i\delta_{x_i}$. Use the Gibbs density proportional to $\exp(-\beta H_N)$ with $H_N=\sum_{i<j}g(x_i-x_j)+X(W)$. Adopt the regular droplet hypotheses of #16059 §1: smooth $V$ of at least positive-power growth, equilibrium probability $\mu$ supported on $S$ with $C^{1,1}$ boundary, $\Delta V>0$ on a neighborhood of $S$ and effective potential $g*\mu+V-\mathrm{const}$ zero on $S$ and bounded below by $c\min(1,\operatorname{dist}(\cdot,S)^2)$. Let $b$ be the microscopic equilibrium background, of mass $N$, equal to $\Delta W/(2\pi)$ in the bulk. Put $\sigma=X-b\,dx$.

For any fixed $\beta>0$, $3/4<\alpha<1$, every $\delta>0$ and disks $B=B(z,R)$ with $z/\sqrt N$ in a fixed compact subset of the open droplet,
$$
\Pr\{\sigma(B)\ge R^\alpha\}\ \ge\
\exp(-C_{\delta}R^{2\alpha-1+\delta})
\qquad (R\to\infty,\ R=o(\sqrt N)).
\tag{1}
$$
All constants can also depend on the fixed trap, bulk set, temperature and exponent. This gives the predicted upper bound on the log-cost exponent. It leaves the opposite probability inequality open in the general model. In particular the argument does not deduce rare-event asymptotics from convergence on fixed windows.

The idea is to average the *location* of a slightly expanded disk in coordinates preserving the actual equilibrium density. A single configuration typically admits a favorable location. A polynomial-sized list of deterministic transformations suffices to move the favorable disk back and then compress its collar. The key cost is the interaction of these two operations. An expectation bound on relative entropy alone would not permit choosing a rare location from the list.

## Local input and notation

For a map $T$ acting on all particles put
$$
\mathcal C_T(X)=\beta(H_N(TX)-H_N(X))-\sum_i\log\det DT(x_i).
$$
For a smooth compactly supported vector field $v$ write $L_v=\sum_i v(x_i)\cdot\nabla_i$ and $S_v=\beta L_vH_N-X(\operatorname{div}v)$. Then $E L_v F=E FS_v$. Differentiating along simultaneous flows at fixed $N$ is justified even for powers of $S_v$ since relative velocities cancel the pair singularity. Write $H=g*\sigma$. We use #16059 (6), (7), (11), (13), (14) and (15) at **zero tilt**, relying on the [Armstrong–Serfaty local laws](https://arxiv.org/pdf/1906.09848v3) and [thermal approximation](https://arxiv.org/pdf/1912.13018v5) as applied there. The original problem excludes the determinantal temperature. The zero-tilt inputs in §§2 and 4 of that proof also apply at β = 2, since the local laws, moment estimates and field identities there need only a fixed positive inverse temperature. Here are the inputs needed, with constants uniform in the joint limit.

* On any bulk unit square $U$, $X(U)+\int_U|\nabla H|$ is bounded in each fixed finite $L^p$. On a ball of radius comparable to $l\ge1$, for a smooth exterior cutoff $k$ vanishing on a larger concentric ball and equal to one beyond a further fixed enlargement, the supremum of $|\nabla^j g*(k\sigma)|$ is $O_{L^p}(l^{1-j})$ for $j\ge1$. All fixed enlargements used below lie in the bulk. The latter estimate follows by smoothing the harmonic interior potential at scale $l$ and integrating by parts on the cutoff region.
* For a field $v$ of size one supported on scale $l$, with derivatives of order $j$ bounded by $C_j l^{-j}$, define
$$
A_v=\tfrac12\iint_{x\ne y}\nabla g(x-y)\cdot(v(x)-v(y))\,d\sigma(x)d\sigma(y).
$$
Then $\|A_v\|_2\le C l\log(2l)$ and $L_v H_N=A_v+\int b v\cdot\nabla H$. If $\operatorname{div}(bv)=0$, $\|S_v\|_2\le C\sqrt{\log(2l)}$. These are local estimates on a scale with room for the fixed enlargements, without taking a stationary limit.

A useful generalization is $\|S_v\|_{2p}\le C_p l\sqrt{\log(2l)}$ for a general such field, for positive integers $p$. For a field supported on a bounded-width collar of length $O(R)$ inside a ball of radius $O(R)$, with all derivatives uniformly bounded, the corresponding bound is $C_p\sqrt{R\log(2R)}$. Indeed
$$
 E S_v^{2p}=(2p-1)E[S_v^{2p-2}L_v S_v].
$$
The $L^p$ norm of $L_v S_v$ is $O_p(m\log(2l))$ where $m$ counts support squares ($O(l^2)$ or $O(R)$ using $l\asymp R$ in the collar case). For the acceleration $a=Dv\,v$, bound $L_a H_N$ using the same local/far split as follows. For pairs within a fixed distance the acceleration difference cancels the gradient singularity. At longer distances the **first** derivative terms must be centered: at a moving particle combine the trap gradient with the background using $\nabla W=-\nabla g*b$. The field of other particles at distance above one with a smooth cutoff minus that background is bounded locally in all $L^p$ by the exterior estimate at unit scale, with the remaining local background integrable. Use the supremum on each square and Hölder with its count. For the Hessian term on pairs, the velocity difference squared cancels the singularity near zero. Up to distance $O(l)$ each dyadic shell of radius $s\ge1$ costs $O_p(1)$ per moving square by $O(s^2)$ squares times $O(s^{-2})$. Beyond a fixed enlargement use the exterior estimate at scale $l$ for the centered field. For the background part use $D^2(g*b)=-D^2W$ and subtract the interior cutoff background, moving one derivative onto its density at cost $O(l^{-1})$ against a kernel with integral $O(l)$. The trap Hessian and differentiated divergence are bounded per moving particle. Hölder in the displayed identity proves both bounds.

## Finding a favorable translate

Let $Q=R^\alpha$, $\lambda=K Q/R$, and $t=R^{1-\alpha+\epsilon}$ with $0<\epsilon<2\alpha-3/2$. Then $t^2=o(Q^2/R)$ and $R/t=o(Q)$. Choose $K$ large enough that the background mass between radii $R$ and $R+\lambda/2$ exceeds $3Q$.

Here and below translate the origin to $z$. On the enlarged disk use the coordinates
$$
F(x_1,x_2)=\left(x_1,\int_0^{x_2} b(x_1,s)\,ds\right).
$$
They have determinant $b$, bounded derivatives and inverse first derivative, and higher derivatives of order $j$ bounded by $C_j R^{1-j}$. For $|a|\le t$ let $\Phi_a$ be a compactly supported $b$-preserving diffeomorphism equal to $F^{-1}(F(x)+a)$ near the disk. For example in $F$ coordinates use the time-one divergence-free flow of a linear stream function giving constant velocity $a$, multiplied by a cutoff equal to one on the image of $B_{2R}$ and supported inside the image of $B_{3R}$. Such cutoffs at scale $R$ are obtained by composing radial cutoffs with $F^{-1}$. Its pullback has size $O(t)$ at scale $R$. Displacements are $O(t)$ and the Jacobian matrices are $I+O(t/R)$. Parameterize it also as a flow $\Phi(s)$ for time $s=|a|$ with generator of size one.

Average $1_{B_{R+\lambda/2}}(\Phi_a(x))$ against a smooth probability bump of radius $t$ in $a$, obtaining $\chi$. This convolution in $F$ coordinates equals the disk indicator away from an $O(t)$ collar and has derivatives $O_j(t^{-j})$. By preservation, $\int\chi b=\int_{B_{R+\lambda/2}}b$. We have
$$
 E|\sigma(\chi)|\le C(R/t)\log(2t).
$$
In fact for $v=\nabla\chi/b$ the energy derivative formula gives $2\pi\sigma(\chi)=\beta^{-1}(S_v+X(\operatorname{div}v))-A_v$. Partition the collar by a smooth grid partition at scale $t$. There are $O(R/t)$ fields of size $O(1/t)$, each costing at most $C\log(2t)$ in first moment by the local bounds, including the count of its divergence by area.

Consequently with probability tending to one some $a$ yields at least $\int_B b+Q$ particles in the expanded disk under $\Phi_a$. Replace $a$ by a point in a deterministic net of mesh $c\lambda$ on the parameter disk. Near the target the parameter Lipschitz constant is bounded, so a sufficiently small $c$ retains these particles in $B_{R+\lambda}$. The net size is $O((1+t/\lambda)^2)$, polynomial in $R$. Let $T=\operatorname{Id}+\lambda v_0$ for a smooth inward unit radial field on the width-one collar of the circle, tapered to zero by width two. It maps $B_{R+\lambda}$ to $B_R$. We still need to control the cost of $T\Phi_a$ on configurations for which $a$ was selected.

## Cost of a finite weighted translation

For every fixed $p<\infty$, uniformly over deterministic $|a|\le t$, we claim
$$
\|\mathcal C_{\Phi_a}\|_p\le C_p(t+t^2)\log(2R),\qquad
\|L_w\mathcal C_{\Phi_a}\|_p\le C_p t\log(2R),
\tag{2}
$$
where $w$ is any smooth field with bounded size and first derivative supported on $O(R)$ unit squares in $B_{2R}$. The second estimate is what permits an annular compression after a configuration-dependent choice of translation.

Here are details of the finite-displacement estimates. Since $\Phi=\Phi_a$ preserves $b\,dx$ and the equilibrium effective potential is constant on the moved region, the energy change is exactly
$$
\tfrac12\iint_{x\ne y}K_\Phi(x,y)\,d\sigma(x)d\sigma(y),
\qquad K_\Phi=g(\Phi x-\Phi y)-g(x-y).
$$
In fact the background-background term vanishes by change of variables, and the mixed term gives the trap change. For the time-parametrized flow put $K^{(j)}=\partial_s^j K_{\Phi(s)}$ for $j=1,2$. For a near or intermediate pair off the diagonal with $r=|x-y|\lesssim R$ we have
$$
|\partial_x^a\partial_y^b K^{(j)}|\le C R^{-j} r^{-|a|-|b|}
\quad (|a|,|b|\le 1)
$$
where the exponents here are multiindices. Indeed the velocities have differences $O(r/R)$ and material accelerations have differences $O(r/R^2)$. Their spatial derivatives cost $O(1/R)$ and $O(1/R^2)$ respectively, and transformed distances are comparable to $r$. The corresponding bound for $K_\Phi$ itself has prefactor $Ct/R$ by integrating the first derivative.

For the second time derivative of the cost, the kernel $K^{(2)}$ on pairs within distance two costs $O_p(1)$ after summing local moments over $O(R^2)$ squares. On dyadic shells up to $O(R)$ insert smooth cutoffs and integrate once by parts in **each** variable using $\sigma=-\Delta H/(2\pi)$. The mixed derivative bound $C/(R^2 r^2)$ on $O(R^2 r^2)$ pairs of squares costs $O_p(1)$ per shell. The notation $O_p$ here and below means a bound in $L^p$, for any fixed finite $p$, using the unit-square field bounds and Hölder. For a smooth exterior cutoff beyond the moving region, only the inner point moves. Write $h_e=g*(k\sigma)$ for this far field. The twice differentiated kernel after the exterior integration is
$$
D^2 h_e(\Phi x)[\dot\Phi x,\dot\Phi x]
 +\nabla h_e(\Phi x)\cdot\ddot\Phi x.
$$
Its first spatial derivative is $O_p(R^{-2})$ in supremum by the exterior bounds, so one integration by parts over $O(R^2)$ squares suffices. The cutoff for this splitting may be chosen zero up to $8R$ and one beyond $16R$, and all derivative bounds for local kernels survive the complementary cutoffs. The time-second derivative of the log Jacobian is $O(R^{-2})$ per moved particle. This proves a uniform $O_p(\log(2R))$ bound on the cost second derivative at any deterministic flow time in $[0,t]$, evaluated at the *original* random sample. In particular at zero it bounds $L_v S_v$ for the translation generator $v$. The even-moment identity above gives $\|S_v\|_p\le C_p\sqrt{\log(2R)}$. Taylor's integral formula proves the first part of (2).

To differentiate the cost along the collar field $w$, only **particles** move in $\sigma$. At separation at most two combine the two particle derivatives first. They act on the pair kernel by
$$
\nabla g(\Phi x-\Phi y)\cdot(D\Phi(x)w(x)-D\Phi(y)w(y))
-\nabla g(x-y)\cdot(w(x)-w(y)).
$$
This is $O(t/R)$ by $D\Phi-I=O(t/R)$, $D^2\Phi=O(t/R^2)$ and Lipschitz differences. In the particle-background term the bound $Ct/(Rr)$ is integrable against $b$. Thus the local cost is $O_p(t)$ on the $O(R)$ support squares. For the dyadic shells at $r\ge1$ use the one-particle derivative against the remaining signed measure and integrate by parts in its variable only. Its derivative including cutoffs is $O(t/(Rr^2))$. There are $O(Rr^2)$ pairs of squares, giving $O_p(t)$ per shell. These cutoffs partition the differentiated kernel, so we need no derivative of the collar field in the integrated variable. For the exterior use
$$
D\Phi(x)^T\nabla h_e(\Phi x)-\nabla h_e(x)=O_p(t/R)
$$
uniformly on the support. The log-Jacobian gradient costs $O(t/R^2)$ per particle. This proves (2).

## Composition and the probability estimate

The derivative of the compression cost at zero, evaluated on the translated configuration, is $S_{v_0}(\Phi X)$. For $w=(D\Phi)^{-1}v_0\circ\Phi$ the exact identity is
$$
S_{v_0}(\Phi X)=S_w(X)+L_w\mathcal C_{\Phi}(X).
$$
It follows by differentiating $\mathcal C_{T\Phi}=\mathcal C_\Phi+\mathcal C_T\circ\Phi$ and also factoring $T\Phi=\Phi(\Phi^{-1}T\Phi)$. The preimage collar meets $O(R)$ unit squares by uniform bi-Lipschitz bounds, and $w$ has bounded derivatives. The preceding estimates give $O_p(\sqrt{R\log(2R)}+t\log(2R))$ for this score.

For $T_u=\operatorname{Id}+u v_0$, $0\le u\le\lambda$, the second derivative of $\mathcal C_{T_u}(\Phi X)$ costs $O_p(R\log(2R))$. Indeed there is no acceleration in this map. Trap and log-Jacobian derivatives cost a bounded amount per support particle. Pair Hessians at distances up to a constant are canceled by the squared velocity difference. Up to distance $O(R)$ use the same absolute dyadic count estimate as for the collar above, in the original coordinates by uniform bi-Lipschitz control. Beyond the fixed enlargement the exterior particles have not moved under either map. Use the exterior Hessian estimate for $kX$ including the background as above, uniform over all inner evaluation points. This argument does not transfer a local law through a potentially costly translation.

Combining the bounds and integrating the remainders gives
$$
\|\mathcal C_{T\Phi_a}\|_p\le C_p\log(2R)
\big[t+t^2+\lambda(\sqrt R+t)+\lambda^2 R\big]
\le C'_p R^{2\alpha-1}\log(2R).
$$
For any fixed $\delta>0$ take a sufficiently large fixed $p$. Markov's inequality and the polynomial net size imply that with probability tending to one **all** listed costs are at most $R^{2\alpha-1+\delta}$. On the intersection with the favorable-location event at least one map succeeds. Some deterministic map therefore succeeds with that cost bound on a set of probability at least half the reciprocal of the net size. Integrating $e^{-\mathcal C_{T\Phi_a}}$ on this set and using injectivity proves (1), absorbing the logarithm of the net size.

**Scope.** The requirements $R/t\ll Q$ and $t^2\ll Q^2/R$ here mean vanishing ratios. They are compatible above $3/4$. This proof gives no all-temperature conclusion for smaller moderate exponents, no matching probability upper bound and no sharp coefficient. The input estimates of #16059 are used as stated, not independently reproved in full.

## Research record

[PC-10363](https://openrsi.foundation/openrsi-physics/commons/p/PC-010363/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. On twelve point configurations the program tests a nonuniform chart, density preservation and the score pullback by independent differentiation. Rational arithmetic checks the scale conditions at 249 exponents. The local probability estimates are analytic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
