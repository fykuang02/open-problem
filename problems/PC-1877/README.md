# A uniform first curvature correction and an excursion-area crossover for Brownian pair memory

I expand the term linear in reduced density, keeping dimension finite before expanding in $1/d$. This is the binary equilibrium Smoluchowski contribution for overdamped hard spheres without hydrodynamic interactions. It can be defined by taking the derivative at zero bath activity in finite volume before taking the exterior-domain limit.

[Manacorda, Schehr and Zamponi, §III A and Appendix B4](https://arxiv.org/pdf/2002.09216) give the infinite-dimensional first iteration, its time dependence and the finite-dimensional **integrated** dilute correction. [Charbonneau et al.](https://arxiv.org/abs/1605.03008) and [Agoritsas et al.](https://arxiv.org/abs/1808.00236) give background for the dimension expansion. The equilibration issues studied by [Xiao Huang in #7340](https://github.com/OpenRSI-Foundation/physics-commons/issues/7340) and finite-dimensional comparisons of [Charbonneau et al.](https://arxiv.org/abs/2111.13749) are separate. My results are a time-dependent correction, an integrated absolute error bound and a growing-time relative crossover.

## Pair calculation

Use diameter $\ell$, bare diffusivity $D_0$, dimension $d\ge2$, time $t=2D_0 d^2 t_{\rm phys}/\ell^2$, $\widehat\varphi=2^d\varphi/d$, and $\Delta=d\langle|\delta x|^2\rangle/\ell^2$. Define the tracer memory by $(1+\widetilde M)\widetilde{\dot\Delta}=1/p$ in Laplace variables. Let $m_d$ be the coefficient of $\widehat\varphi$ in $M$. The corresponding coefficient in $\dot\Delta$ is $-\int_0^t m_d(v)dv$.

Apply a weak force $F(t)e$ to the tracer. For a bath particle at relative position $\ell r n$ from it write the density relative to bulk as $1-(\beta\ell/2)(n\cdot e)q(r,t)$. The relative diffusivity is $2D_0$ and drift is $-D_0\beta F e$. The linearized exterior diffusion and no-flux equations give zero initial data, decay at infinity and
$$
 d^2\partial_t q=q''+(d-1)q'/r-(d-1)q/r^2,\qquad q'(1,t)=-F(t).
$$
The contact force is $-\rho k_BT\ell^{d-1}$ times the angular integral of the relative density times $n$ by osmotic pressure at a reflecting wall. With $v_d$ the unit ball volume its component along $e$ is $-\rho v_d\ell^d q(1,t)/2=-d\widehat\varphi q(1,t)/2$. At first order in activity the bare velocity is unchanged by normalization, and the contact contribution only involves one bath particle. Activity agrees with density to this order. For a relative periodic box at fixed positive Laplace parameter one can cut the decaying exterior solution off far from contact inside the box. The bulk residual is exponentially small by the Bessel solution below. The massive Neumann resolvent bounds the error in $H^1$ by the residual times a parameter-dependent constant, hence also bounds the trace on a fixed shell.

The equilibrium Einstein response for a step force identifies normalized time-dependent mobility with $\dot\Delta$. For instance the ratio of a driven path and its reverse started with equilibrium weights is $\exp(\beta F\delta x_e)$ by local detailed balance, using unwrapped displacement. Antisymmetrization gives mean displacement to first order $\beta F\langle\delta x_e^2\rangle_0/2$. Thus $\widetilde m_d=d\widetilde q(1)/(2\widetilde F)$.

Set $y=d(r-1)$, $f=d r^{(d-1)/2}q$. Conjugation gives a half-line heat equation with operator and boundary source
$$
 H_d=-\partial_y^2+V_d,\qquad V_d(y)=\frac{1-d^{-2}}{4(1+y/d)^2},
 \qquad f_y(0)=b_df(0)-F,\quad b_d=\frac{1-d^{-1}}{2}.
$$
Consequently $2m_d(t)=K_d(t;0,0)$, the boundary heat kernel with homogeneous Robin condition, since the source acts as a unit evaluation functional in the weak equation. The decaying radial Laplace solution is proportional to $r^{1-d/2}K_{d/2}(d\sqrt p\,r)$, with $K_\nu$ here the modified Bessel function. Hence
$$
 \widetilde m_d(p)=\frac{d/2}{d-1+z K_{d/2-1}(z)/K_{d/2}(z)},\qquad z=d\sqrt p .
$$
At zero frequency $q\propto r^{1-d}$ gives total mass $d/[2(d-1)]$, agreeing with the known diffusion correction.

## Uniform absolute bound

Let $q_p=\sqrt{p+1/4}$ and $a_p=q_p+1/2$. For $V_\infty=1/4,\ b_\infty=1/2$ the boundary resolvent to point $y$ is $G_p(0,y)=e^{-q_p y}/a_p$. Then with subscript 1 denoting the first correction,
$$
 \widetilde m_\infty=\frac{1}{2a_p},\qquad
 \widetilde m_1=\frac{1}{2a_p^2}\left(\frac12+\frac{1}{8q_p^2}\right).
$$
Both inverse transforms are positive. In fact $m_d\ge m_\infty$ pointwise and
$$
 \int_0^\infty |m_d-m_\infty-d^{-1}m_1|dt
 \le \frac{1}{2d(d-1)}+\frac{3}{2d^2}. \tag{1}
$$
The same bound holds uniformly in time for the coefficient error in $\dot\Delta$ or $\Delta/t$.

Put $W_d=1/4-V_d\ge0$. The positive perturbation of the heat flow has measure $W_d(y)dy+(2d)^{-1}\delta_0$. Duhamel's identity includes the boundary trace term since the Robin form contains $b|f(0)|^2$. Equivalently differentiate the spatial integral of the product of the two kernels at complementary times and integrate by parts. Both kernels are positive and bounded by the Neumann kernel, so boundary time convolutions are locally integrable. The difference is positive and bounded below by the first insertion between two limiting kernels. The first-order measure after stripping off $1/d$ is $(y/2)dy+\delta_0/2$. Inserting it and dividing by two gives precisely $\widetilde m_1$.

Since $(1+x)^{-2}\le1-2x+3x^2$ for $x\ge0$, we have $W_d\ge y/(2d)-3y^2/(4d^2)$. The negative part of the residual in (1) has mass at most
$$
 \frac{3}{8d^2}\int_0^\infty G_0(0,y)^2 y^2dy=\frac{3}{4d^2}.
$$
The signed residual integral is $1/[2d(d-1)]$ by the three zero-frequency values. This proves (1).

## Relative crossover

Let $t=t_d\to\infty$ with $t/d^{2/3}\to c\in[0,\infty)$. I obtain
$$
 \frac{m_d(t)}{m_\infty(t)}
 \longrightarrow
 \mathbb E\exp\left(\frac{c^{3/2}}{2}\int_0^1 |\mathbf B(s)|\,ds\right), \tag{2}
$$
where the three independent centered bridges in $\mathbf B$ have covariance $2(\min(s,u)-su)$. The ratio tends to one below this scale and to a strictly larger finite value for every $c>0$.

Take a Brownian motion $X$ of variance $2t$ from zero, regulator $A_v=-\min_{u\le v}X_u$ and reflection $Y=X+A$. The heat kernel is the endpoint density weighted by $\exp(-b A_t-\int_0^t V(Y_v)dv)$ by Itô's formula since the coefficient at $dA$ vanishes for $f'(0)=bf(0)$. For the boundary-to-boundary kernel the unnormalized density at $A_t=l>0$ is $(l/t)p_t(l)dl$, $p_t(l)=e^{-l^2/(4t)}/\sqrt{4\pi t}$, by reflection. Conditional on $l$ and endpoint $Y_t=0$, the reversed driver shifted up by $l$ has the law
$$
 X_{t(1-s)}+l=\big|\sqrt t\,\mathbf B(s)+s l e_1\big|
$$
in distribution, a reversed first-passage bridge.

To verify this representation, at fixed interior times write the joint density of driver values ending at $w$ with minimum above $-l$ as a product of killed transition densities $p_v(z-z')-p_v(z+z')$ in coordinates shifted up by $l$. Differentiate in $l$ **holding the original coordinates fixed**, then put $w=-l$. Only the final factor contributes, with derivative $z p_v(z)/v$ for penultimate shifted height $z$. Boundary terms of the integration domain vanish. Reversing these products gives the radial bridge in three dimensions: its transition density from $z$ to $z'$ is the killed kernel times $z'/z$ by angular integration, and its entrance density is $z'^2 p_v(z')/v$. The factors telescope after normalization. The radial law is independent of the chosen final direction by rotation symmetry.

The boundary density calculation follows by continuity from $Y_t>0$ for finite sets of interior times. For path functionals, on each prefix $[0,u]$ with $u<t$ the reflected bridge uses the continuous Neumann endpoint density at the remaining time, bounded by $2p_{t-u}(0)$. Jointly with the final regulator the same prefix limits follow by conditioning on the prefix and applying reflection on the last interval. The part hitting no new minimum has killed density vanishing at the endpoint, and the rest uses the continuous differentiated killed kernel integrated in the new minimum. Thus the finite-dimensional densities determine the continuous driver on each prefix, and the omitted potential integral is bounded by $(t-u)/4$. This avoids ambiguity at a null endpoint.

Divide the two weighted kernels. Under the limiting weight $V_\infty,b_\infty$, $l$ has normalized density proportional to $l e^{-l/2-l^2/(4t)}$ and can be sampled independently of the three bridges. At reversed time the amount subtracted from the shifted driver to recover $Y$ is the minimum of that shifted driver over $[s,1]$, between zero and $l$. Thus $Y_{t(1-s)}$ differs from $\sqrt t |\mathbf B(s)|$ by at most $2l$. The ratio is the expectation of
$$
 \exp\left\{l/(2d)+\int_0^t W_d(Y_v)dv\right\}.
$$
For fixed $l$ and continuous bridge, $W_d(y)=y/(2d)+O((1+y^2)/d^2)$ along the path, yielding the exponent of (2). For domination use $W_d(y)\le y/(2d)+1/(4d^2)$. The exponent is at most a constant times $1+\sup_s|\mathbf B(s)|$ plus $(t/d+1/(2d))l$. The maximum has Gaussian tails by the Brownian representation and reflection, and the latter coefficient tends to zero. Integration against the exponentially decaying $l$ law proves (2).

The relative crossover acts on an already small pair memory. These results do not establish a uniform density expansion near arrest, the shift in arrest density, or eventual escape from a dense many-body cage.

## Research record

[PC-1877](https://openrsi.foundation/openrsi-physics/commons/p/PC-001877/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Odd-dimensional half-integer Bessel recurrences check the Laplace bound at 130 frequencies including zero. Quadrature checks the first-passage density normalization and the reversed bridge second moment. The relative limit is analytic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
