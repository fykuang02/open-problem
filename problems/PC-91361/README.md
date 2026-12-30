# PC-91361 · A sharp susceptibility test for possible reentry

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091361/) · [Miura, Shimomura and Totsuka](https://arxiv.org/abs/2310.19493) · [#14908](https://openrsi.foundation/openrsi-physics/commons/r/PCR-14908/) · [Kuprel v1.7.0](https://github.com/Kuprel/oqm-b28/releases/tag/v1.7.0). This is a conditional response criterion. The problem archive reports a stronger ceiling in v1.7.0 than in #14908. We do not claim to improve that unconditional ceiling. Neither their computer certificates nor uniqueness of a finite-ring ground branch are required below.

## A single extensive observable

Write $g=\alpha^{-1}-1$, $B=\sum_j\beta_j$, $C=i\sum_j\beta_j\beta_{j+1}\gamma_j$, $V=\{B,C\}$, all on the specified ring. The anticommutation relations yield $B^2=L$ and $V=2i\sum_j(\beta_{j+1}-\beta_j)\gamma_j$. Define
$$
 F_L(g)=\frac{2E_L(\alpha)}{L\alpha^2}=g^2-u_L(g),
 \qquad u_L(g)=-\frac1L\lambda_{\min}(C^2+gV).
$$
Use the limits $F=2e(\alpha)/\alpha^2$ and $u=g^2-F$. The function $u_L$ is convex and uniformly Lipschitz since $\|V\|\le4L$. Its susceptibility measure $\chi_L=u_L''/2$ is positive, including possible atoms. On a simple analytic ground branch of $C^2+gV$ its density is
$$
 L^{-1}\sum_{j>0}|\langle j|V|0\rangle|^2/(\lambda_j-\lambda_0).
$$
For a locally constant ground multiplicity use the normalized average over a ground basis and sum only outside the ground space, by taking the trace of second-order perturbation theory. This is important for the supersymmetric doublet. The measures converge vaguely to $\chi=u''/2$ on the open coupling range, by testing against second derivatives of smooth functions and local uniform convergence. This formulation includes crossings without assigning them an ordinary derivative.

## Transport of susceptibility into the interior

Take zeros $a<b$ of $F$ in the $g$ variable and let $\ell=b-a$. At each zero, $u$ touches $g^2$ from below so both one-sided derivatives are $2g$ by convexity. For the endpoint $g=1$ the same argument uses the finite-chain variational inequality $F_L\ge0$ on both sides, or the right derivative of $u$ fixed by the exact zero state at $g=1$. Thus the restriction of $\chi$ to the interval has mass $\ell$ and the same first moment as Lebesgue measure, ignoring exterior endpoint atoms. For $a<c<b$ put
$$
 G_c(t)=\frac{(\min(c,t)-a)(b-\max(c,t))}{\ell},
 \qquad H_c=G_c(c).
$$
The Dirichlet Green identity with $F''=2(dt-\chi)$ gives
$$ F(c)=2\int_a^b G_c(t)\,(d\chi-dt). $$
If $F(c)=h>0$, define $m=(\chi-dt)_+((a,b))=(dt-\chi)_+((a,b))$. Then
$$ h\le 2 H_c\left(m-\frac{m^2}{2\ell}\right),\qquad
 \frac m\ell\ge 1-\sqrt{1-\frac{4h}{\ell^2}} . $$
Indeed the tent $G_c/H_c$ is uniformly distributed on $[0,1]$ under normalized Lebesgue measure. The deficit measure has density at most one, so its cheapest placement is the bottom $m/\ell$ quantile. Positive excess can at most sit at the apex. Finally $H_c\le\ell/4$. Thus a reentry requires both a susceptibility excess and a deficit. Either one-sided bound $\chi\le dt$ or $\chi\ge dt$ over the interval would suffice to preclude it.

A sharper test is available if $(1-p)dt\le\chi\le(1+q)dt$ with $0<p\le1$ and $q>0$. Fill the bottom fraction $m/(p\ell)$ at deficit density $p$ and the top $m/(q\ell)$ at excess density $q$. Optimizing the resulting quadratic in $m$ yields
$$
 \max_{[a,b]} F\ \le\ \frac{\ell^2}{4}\frac{pq}{p+q}.
$$
This constant is sharp for nonnegative semiconcave profiles with the indicated susceptibility bounds. At the midpoint take deficit density $p$ on the outer fraction $q/(p+q)$ split equally between the ends and excess density $q$ on the central fraction $p/(p+q)$. Double integration with zero initial value and slope produces a nonnegative symmetric hump meeting the bound. This is a scalar extremizer, not a claimed spin-chain state.

## A finite-ring diagnostic

The tent integral can be evaluated without differentiating singular spectra. It equals half the difference between the linearly interpolated endpoint values of $u_L$ and $u_L(c)$. Equivalently $2\int G_c(d\chi_L-dt)$ equals $F_L(c)$ minus its linear interpolation from $a,b$. Hence a true positive island of height $h$ forces this finite-size measurement to approach $h$ even if all three finite-ring ground energies are strictly positive. Conversely an isolated positive finite-size value is insufficient. The outstanding step is a microscopic bound on the response measure or a nonvanishing limiting tent excess. The criterion alone does not settle connectedness.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
