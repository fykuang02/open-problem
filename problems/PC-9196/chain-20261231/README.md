# PC-9196 · Forbidden separations and the time fraction of very high peaks

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Partial result for [PC-9196](https://openrsi.foundation/openrsi-physics/commons/p/PC-009196/), extending [our fixed-delay estimate](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5375/). Fix $|\lambda|\le1/32$. For either fixed sign $\sigma$ let $E_\sigma=\{t\ge0:\sigma m_\lambda(t)\ge0.95\}$. No two of these times have separation in $[0.46,3.2]$. Consequently for every $s,T\ge0$,
$$
 |E_\sigma\cap[s,s+T]|\le \frac{23}{183}(T+3.2).
$$
In particular the upper time fraction is at most $12.57\%$ for either sign separately.

Write $z=\sigma m_\lambda$. The exact acceleration and pair-count inequalities in sections 2–3 of our preceding work give
$$ z''+\nu^2 z\le\nu^2 c_\nu,\qquad
 a=2\sqrt{1+\lambda^2},\ b=2\sqrt{1/3+\lambda^2},\quad
 \nu\in\{a,b\},\quad c_\nu=\tfrac12+2\sigma\lambda^2/\nu^2 .
$$
They hold on every sufficiently large even ring. Forward and backward integration from the midpoint $u$ with a nonnegative sine kernel cancel the unknown velocity. For $0\le d\le2\pi/\nu$,
$$ \tfrac12(z(u-d/2)+z(u+d/2))
 \le c_\nu+(z(u)-c_\nu)\cos(\nu d/2). $$
This passes pointwise to the thermodynamic limit.

* For $0.46\le d\le\pi/a$ the right side with $a$ is at most $0.501+0.499\cos(0.46)<0.95$.
* For $\pi/a\le d\le\pi/b$, use $a$ when $z(u)\ge c_a$, obtaining at most $c_a$. Otherwise use $b$ to get at most $\max(c_b,c_a)\le0.502$.
* Up to $d=3.2$ from $\pi/b$ use $b$ and $z(u)\ge-1$. Since $1.6b<1.852$ and $\cos(1.852)>-0.28$, this gives at most $0.502+1.502(0.28)<0.95$. The two numerical cosine inequalities follow by alternating Taylor bounds through degrees four and ten respectively.

Thus two high values would contradict the midpoint bound. On a compact interval the high set splits into clusters of diameter below 0.46 separated by more than 3.2. Indeed distance below 0.46 defines an equivalence relation there, as two such distances add to less than 3.2. For $k$ nonempty clusters their total measure is at most both $0.46k$ and $T-3.2(k-1)$, giving the claim by elimination. This constrains the whole recurrence set but does not prove it is unbounded. Small persistent oscillations and convergence are both compatible.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
