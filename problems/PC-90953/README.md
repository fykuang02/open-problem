# PC-90953 · Stretched exponential entropy decay

The [rate proof](rate/README.md) quantifies the convergence argument below and uses estimates (4), (6), (11) and (14) in the [completion](completion/theorem.md). It compares with the qualitative proof in [#9098](https://github.com/OpenRSI-Foundation/physics-commons/issues/9098). The original scope statements below refer to the earlier parts only.

---

# PC-90953 · Entropy convergence of unregularized kinetic ABP

**Proposed full proof.** The [completion](completion/theorem.md) uses the dissipation inequality and projected balances proved below. It removes the window condition (1) by controlling marginal entropy through a space-time tensor and conditional entropy through derivatives in the unbiased coordinates. Read the initial analysis below through the weak convergence of positions, then the [second part](completion/theorem.md). Neither part assumes existence of a solution for arbitrary initial data.

[Additional checks](completion/check.py) · [Output](completion/check_output.txt) · [Work log](completion/log.md)

---

# PC-90953 · Spatial equilibration and a necessary blow-up for failure of entropy decay

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090953/) · [Problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8110)

Consider exactly the unmollified kinetic adaptive biasing **potential** in the statement, with finite positive $\alpha,\beta$. For every admissible global solution I obtain weak convergence of the full position marginal and time-window convergence of the phase law. Moreover, the requested relative entropy tends to zero if
$$
 \liminf_{T\to\infty}\int_T^{T+1} I(m_t)\,dt<\infty,\qquad
 I(m)=\int |\nabla\log m|^2m,\quad m_t=\nu_t^{x,1}.
 \tag{1}
$$
Thus a counterexample would require this window integral to tend to infinity. Smoothness on compact time intervals alone does not establish (1). The result does not assume an $\epsilon$-uniform rate for [Lelièvre, Lin and Monmarché's regularized dynamics](https://arxiv.org/pdf/2501.17979).

## Dissipation with no uniform force bound at infinity

Write $f$ for the density, $\rho$ for the position law, $M$ for the Maxwellian of covariance $\beta^{-1}I_d$ and $B=-\nabla U-(\alpha/\beta)\nabla\log m$ with the last gradient extended by zero. Let
$$
 \mathcal E=H(f\mid f_*)+\alpha H(m\mid m_*),\qquad
 D=\int f|\nabla_v\log(f/M)|^2 .
$$
Use the lower semicontinuous convention at zeros. For $0<a<b<\infty$,
$$
 \mathcal E(b)+\beta^{-1}\int_a^b D\,dt\le\mathcal E(a).
 \tag{2}
$$
Here are details of the integration. On this slab $B$ and its spatial derivatives are bounded by smoothness and strict positivity on the compact marginal domain. The weak equation bounds $\sup_t\int |v|^2f$ on the slab by testing smooth increasing concave truncations of $|v|^2$, constant past twice the cutoff. The generator on them is bounded above by a slab constant from $2v\cdot(B-v)+2d/\beta$. Constants are allowed by conservation of mass.

For $g=f/M$, use convex approximations of $g\log g-g+1$ based at 1 with second derivative increasing to $1/g$, supported in $[1/n,n]$ and bounded by $1/g$ for $g>0$. For each approximation $\Phi$ integrate its equation against $M$, first with a smooth radial velocity cutoff expanding to infinity. The velocity diffusion and friction are the symmetric OU operator on $g$. They give $-\beta^{-1}\int M\Phi''(g)|\nabla_v g|^2$. The force term after integration by parts gives $\beta\int M v\cdot B(g\Phi'(g)-\Phi(g))$. The transport in position integrates to zero. Cutoff errors put the OU operator or one force derivative on the cutoff, bounded on its escaping annulus, times at most $C_n(f+M)$, so vanish. Use $|g\Phi'-\Phi|\le|g-1|$ and monotone convergence of the convex and dissipation terms. The resulting work is $\beta\int v\cdot B f$. The continuity equations give its cancellation against the changes of $\beta\int U\rho+\alpha\int m\log m$. This functional plus $H(f\mid dx\,M)$ equals $\mathcal E$ up to a constant by the equilibrium formulas. This proves (2).

On $t\ge1$, (2) yields a uniform second moment by the entropy inequality against $f_*$ and a small multiple of $|v|^2$. Put $j=\int vf\,dv$ and $P=\int vv^\top f\,dv$. Velocity integration by parts and Cauchy–Schwarz give
$$
 \|j\|_1+\|P-\rho I_d/\beta\|_1\le C\sqrt D.
 \tag{3}
$$
Indeed the corresponding moments pair $1$ and $v$ against $f\nabla_v\log(f/M)/\beta$. The second moment justifies the cutoffs. All errors in (3) thus vanish in time integral along any late unit window.

## Two projections bypass the singular product

Along any $T_n\to\infty$ take a subsequence with $\rho_{T_n}\Rightarrow r$. The continuity equation and (3) give this same weak limit uniformly on $T_n+[0,1]$. Use the momentum equation
$$
 \partial_t j+\operatorname{div}P=-j+B\rho
$$
tested with any smooth time weight of integral one supported inside this window (translated from a fixed test). For components in $x_2$ the bias vanishes. For components in $x_1$ integrate out $x_2$ **before** taking limits, so that the bias contains $m\nabla\log m=\nabla m$. With $r_1$ the first marginal, (3) yields distributionally
$$
 \nabla_2 r=-\beta r\nabla_2 U,\qquad
 (1+\alpha)\nabla_1 r_1=-\beta\int r\nabla_1 U\,dx_2.
$$
The first says $e^{\beta U}r$ is constant in the fibre, even for measures, by testing nonconstant fibre Fourier modes. Thus the second expectation is $r_1\nabla A$ where $A=-\beta^{-1}\log\int e^{-\beta U}dx_2$. The second identity now forces $r_1\propto e^{-\beta A/(1+\alpha)}$ and $r=\rho_*$. All subsequences agree.

Whenever $t_n\to\infty$ and $D(t_n)\to0$, $f_{t_n}\Rightarrow f_*$ with second moments converging. In fact any weak limit satisfies $\nabla_v f=-\beta vf$ against compact tests by Cauchy–Schwarz, and (3) gives the second moments. This proves, in particular, convergence in probability in the quadratic Wasserstein metric at a uniformly selected time on any late unit window, by (2).

## From one short smoothing interval to entropy

Suppose the integrals in (1) are bounded by $K$ along a subsequence of unit windows. Fix any $0<h<1/2$. On each window choose $t$ in its first half so that $D(t)+D(t+h)\to0$ and
$$
 \int_t^{t+h}\!\!\int |B|^2 f\,dx\,dv\,du\le C_K h.
$$
This is possible by Fubini and Markov's inequality on the first half, retaining at least half its measure for the force bound, and using (2) on what remains.

Let $q$ be the law at $t+h$ obtained by running the **free** kinetic OU process from the same $f_t$. Then
$$
 H(f_{t+h}\mid q)\le (\beta/4)C_K h.
$$
For an explicit proof take any bounded smooth terminal test $\phi$ of compact velocity support. Propagate $\exp\phi$ backwards by the free semigroup and take its logarithm $w$. Writing $L_0$ for the free backward generator gives $(\partial_u+L_0)w=-|\nabla_v w|^2/\beta$. Testing the actual equation adds $B\cdot\nabla_v w$, so the derivative of the integral is at most $\beta\int |B|^2 f/4$. Derivatives of $w$ are bounded by the free linear flow on this interval, so cutoffs are justified. Jensen at the start gives $\int w(t)f_t\le\log\int e^\phi q$. Taking the entropy variational supremum proves the bound.

At fixed $h$ the free kernel is a wrapped nondegenerate Gaussian. In each coordinate the noise integrands are proportional to $1-e^{-u},e^{-u}$ on $(0,h)$ and are linearly independent. Consequently $q$ tends locally uniformly to $q_h^*$, the free evolution of $f_*$ over time $h$, by boundedness and equicontinuity of the kernel and weak convergence at the chosen starts. Uniformly on this sequence $q$ is bounded above and bounded below by $c_h\exp(-C_h|v|^2)$, by retaining a fixed positive starting mass in a compact set. Hence $\log(q/f_*)$ grows at most quadratically. Second-moment convergence at the chosen endpoints gives
$$
 \lim \int f_{t+h}\log(q/f_*)=\int f_*\log(q_h^*/f_*)\le0.
$$
It follows that $\limsup H(f_{t+h}\mid f_*)\le\beta C_K h/4$. By marginalization $\mathcal E\le(1+\alpha)H(f\mid f_*)$. Its monotone limit is thus at most $(1+\alpha)\beta C_K h/4$ for **every** such $h$, which proves the entropy assertion.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
