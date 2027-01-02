# A stress identity and a transverse diffusion criterion allowing nonstationary startup

I use the sheared dynamical mean-field equations of [Agoritsas, Maimbourg and Zamponi](https://arxiv.org/pdf/1903.12572) (AMZ), Eqs. (41), (46)–(49). The [stability map](https://doi.org/10.1103/PhysRevE.100.032140) and [quasistatic shear comparison](https://arxiv.org/abs/2009.08944) concern states followed up to their instability. Here the question is what kernel information *after* startup suffices to infer stress and diffusion without assuming a stationary particle displacement or a fluctuation–dissipation relation.

I give a finite-time identity relating the instantaneous virial to a weighted response history, and a sufficient criterion for positive transverse diffusivity that allows order-one initial memory. The latter uses a lag envelope, with neither a smallness bound on its integral nor a prescribed rate at which the kernel settles. All conclusions about hard spheres are conditional on the specified limits. I do not solve the nonlinear closure.

## Two response identities

Use dimensionless time $t=t_{\rm phys}d^2 D_0/\ell^2$ and put $Z=T/2$ ($k_B=1$). This is the AMZ friction in these time units. Use retarded and covariance kernels with the time differential transformed accordingly. Start with a smooth rescaled radial pair potential $v$ and the isotropic pair weight $G(h_0)$ of the initial preparation. Denote by $[\,\cdot\,]_w$ integration against
$$
 (\widehat\varphi/2)\,e^{h_0}G(h_0)\,dh_0\, Dg_1 Dg_2\,w
$$
including expectation over the effective noise. The two $g$ are independent standard normals, $w=1$ or $g_2^2$. The effective gap is
$$
 h_t=h_0+\gamma_t g_1g_2+\gamma_t^2 g_2^2/2+y_t+\Delta_r(t).
$$
The history $y_t$ depends on $h_0,g_1,g_2$ through this driving gap in the pair force. The kernels and noise law are held fixed when differentiating a pair trajectory. Define
$$
 \kappa_w(t)=[v''(h_t)+v'(h_t)]_w,\quad
 R_w(t,s)=\left[\frac{\delta v'(h_t)}{\delta P_s}\right]_w,\quad
 K_w(t,s)=\kappa_w(t)-\int_s^t R_w(t,u)\,du .
$$
Here $P_s$ enters the dynamics by replacing $v'(h_s)$ with $v'(h_s-P_s)$. The measured final $v'$ has no direct $P_t$ shift, so $R$ includes only the retarded part. Assume differentiability, integrable derivatives and vanishing boundary terms. For a discontinuous initial weight use the weak derivative $dG$ by approximation.

For any additive perturbation $b_t$ of the driving gap, the variation of the measured force is $v''(h_t)b_t$ minus the retarded response applied to $b$. Taking $b=1$ and integrating by parts in the initial gap gives
$$
 K_w(t,0)= -\frac{\widehat\varphi}{2}\int e^{h_0}dG(h_0)\,Dg_1Dg_2\ w\,\mathbb E v'(h_t). \tag{1}
$$
For $G=e^{-\beta_0 v}$ this is $\beta_0[v'(h_t)v'(h_0)]_w$. For a shifted hard preparation $G=\mathbf1_{h_0>a}$ the sole source in (1) is the initial contact at $a$. This matters if density changed between preparation and driving.

Define the reduced **current-position** interaction virial, in AMZ units and sign, by
$$
 S(t)=\beta[(g_1+\gamma_t g_2)g_2 v'(h_t)]_1 .
$$
The distinction of conventions is important. The preprint's Eq. (49) displays $g_1g_2$. With $g_i$ the **initial** projections of Eq. (46), the instantaneous off-diagonal pair virial uses the affinely advected first projection $g_1+\gamma_t g_2$. Indeed for each fixed time and finite accumulated strain, scaled projections of the current separation are those of the sheared initial separation plus $o(1)$, since individual nonaffine displacements are $O(1/d)$ in AMZ's reduction. Equivalently differentiate the affine gap shift in $\gamma_t$ at fixed current nonaffine displacement. For the initial-projection observable one must subtract $\beta\gamma_t[v'(h_t)]_{g_2^2}$ from $S$ below. This term can be large at long times.

Differentiate in $g_1$, so $b_s=\gamma_s g_2$. Gaussian integration by parts gives for $\gamma_0=0$
$$
 \frac{S(t)}{\beta}
 =\gamma_t\kappa_{g_2^2}(t)-\int_0^t\gamma_s R_{g_2^2}(t,s)ds
 =\int_0^t\dot\gamma_s K_{g_2^2}(t,s)ds. \tag{2}
$$
These are response identities at a fixed imposed history, not derivatives of an independently re-solved system. A contact limit should be taken in **combined** $K$, since instantaneous and retarded terms can separately become singular. For the hard problem assume a regularization converges in the combined kernel, virial and transverse equation below, with enough local integral control to pass (2). Equation (1) is then interpreted as a limiting preparation contribution at positive times.

## Sufficient criterion

Write $K=K_1$ and $C(t,s)=[v'(h_t)v'(h_s)]_1$. In AMZ Eq. (41) the transverse covariance is the covariance of a centered scalar displacement $X_0=0$ obeying
$$
 Z\dot X_t+\int_0^t K(t,s)\dot X_s ds=\eta_t,\qquad
 \mathbb E\eta_t\eta_s=TZ\delta(t-s)+C(t,s)/2 . \tag{3}
$$
Indeed $\kappa_1 X_t-\int_0^t R_1(t,s) X_s ds=\int_0^t K(t,s)dX_s$ by parts. The factor one half in the force covariance, relative to the pair equation, matches the impulse $\delta/2$ of the single-particle response in (41). Thus $\mathbb E(X_b-X_a)^2$ gives the reduced transverse MSD with the two shear coordinates excluded in the high-dimensional limit. With no interactions (3) gives slope 2 as required. The derivative in (3) may be generalized, tested by integration over time intervals.

Suppose, after taking the large-dimensional limit, that:

* The rate is a constant $q>0$ and $K_{g_2^2}(t,t-u)$ tends to $k_2(u)$ at fixed positive lag, dominated in absolute value by an integrable function of lag.
* $K(t,t-u)$ tends to an integrable nonnegative nonincreasing $k(u)$, with the same type of domination. $C(t,t-u)$ tends to $c(u)$ with an integrable lag envelope, with $C$ symmetric and positive semidefinite. These statements can all be taken almost everywhere in lag. The kernels are ordinary measurable functions away from the diagonal. The white part is given explicitly in (3).
* The high-dimensional description persists in the stated order of limits. No transient data have been replaced by stationary data.

Then for **any** $a\ge0$ even varying with $H\to\infty$,
$$
 \lim_{t\to\infty} S(t)=\beta q\int_0^\infty k_2,\qquad
 \frac{\mathbb E(X_{a+H}-X_a)^2}{H}\longrightarrow
 \frac{TZ+\int_0^\infty c}{(Z+\int_0^\infty k)^2}\in(0,\infty). \tag{4}
$$
In particular the weights of the two memory integrals differ. A plateau in only the stress history cannot by itself verify the transverse criterion. The conditions admit an integrable short-lag singularity such as the equilibrium hard-core one in [Manacorda et al.](https://arxiv.org/abs/2002.09216).

## Why a slowly vanishing transient suffices

The stress limit follows by dominated convergence. To show (4) for displacements, first invert $A_\infty=ZI+k*$ on causal $L^2(0,\infty)$. Its Laplace symbol is bounded away from zero on $\operatorname{Re}p\ge0$. In fact with $k(u)=\mu((u,\infty))$ up to null sets for a positive measure, $\int v\,d\mu(v)<\infty$, we have
$$
 p(Z+\widetilde k(p))=Zp+\int (1-e^{-pv})d\mu(v).
$$
This has positive real part in the open half-plane. On the imaginary axis a zero real part requires $\cos(\omega v)=1$ almost everywhere for $\mu$, leaving $i Z\omega$. At zero the original symbol is positive. The transform vanishes at infinity uniformly in the closed half-plane by $L^1$ approximation with compact step functions. By the [half-plane Paley–Wiener theorem for $L^2$](https://arxiv.org/pdf/2401.16091) (see §3), multiplication by the bounded analytic reciprocal therefore gives a bounded causal inverse. Causality also follows from the support shift of the Laplace transform of delayed inputs.

Set $A=ZI+K$ with $K$ acting by causal time integration. Both $A$ and the covariance operator $Q=TZ I+C/2$ are bounded by the integrable envelopes. On the time tail $s,t\ge T_0$ the difference $K-k*$ has operator norm tending to zero: dominate it by convolution with
$$
 \sup_{v\ge T_0+u}|K(v,v-u)-k(u)|
$$
at lag $u$ (or its essential supremum), which tends to zero in $L^1$ by domination. Use a Neumann series on this tail. On an initial finite interval divide time into pieces so small that the envelope integral over each piece is below $Z/2$. Forward solution piece by piece gives a bounded inverse there. The coupling between the two intervals is bounded, proving that $A$ has a bounded causal inverse on the whole half-line.

Put $f=H^{-1/2}\mathbf1_{[a,a+H]}$ and $D=Z+\int k$. Then $\|A^*f-D f\|_2\to0$. For the convolution part this follows by integrating the shift error bounded by $\min(\sqrt{2u/H},\sqrt{2})$ against $k$. For the difference use the above tail estimate. On the initial fixed interval the adjoint acting on $f$ is $O(H^{-1/2})$ pointwise by the same envelope. Thus $A^{-*}f=f/D+o_{L^2}(1)$ uniformly in $a$. The normalized variance is $\langle A^{-*}f,Q A^{-*}f\rangle$. Finally
$$
 \frac12\langle f,Cf\rangle=\int_0^H\frac1H\int_{a+u}^{a+H} C(v,v-u)\,dv\,du\ \longrightarrow\ \int_0^\infty c .
$$
This follows by lag domination and averaging, uniformly in the starting time. The limit is nonnegative by covariance positivity. This proves (4).

It remains to derive the required envelope and convergence from the nonlinear driven hard-contact problem on the yielding side, or find a persistent violation. All models in the check are tests of the identities or the conditional linear theorem only.

## Research record

[PC-11088](https://openrsi.foundation/openrsi-physics/commons/p/PC-011088/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Gaussian quadrature compares the current virial with a discrete history identity for an exponential gap potential. A nonstationary exponential memory with colored and thermal noise tests the diffusion formula using its covariance ODE.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
