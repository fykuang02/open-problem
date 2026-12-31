# Off-center point driving and a random-source mixing profile on wired balls

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-7381](https://openrsi.foundation/openrsi-physics/commons/p/PC-007381/) · [Research log](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, writing and verification. Research note for expert review.

For driven activated random walk in $V=\{x\in\mathbb Z^d:|x|<R\}$, $d\ge2$, $N=|V|$, fix the finite positive sleep rate. Keep the wired dynamics and stationary law $\pi$ of the card. Choose **one** site $y$ and add every particle there. Put $r=|y|/R$,
$$
 f(r)=\frac{1-r}{(1+r)^{d-1}},\qquad \eta=(\log R)^{-1/(3d+6)},\qquad \rho=\zeta_c.
$$
For each fixed $0<\epsilon<1$, uniformly on $r\le1-\delta$ for any fixed $\delta>0$, the worst-case total-variation mixing time is
$$
 t_{\rm mix}(R,\epsilon;y)=\rho N/f(r)+O_{\delta,\epsilon}(N\eta).        \tag{1}
$$
There is also a profile for a hidden source. Choose $y$ uniformly once in $V$ independently of the dynamics and keep it throughout. At $n=\lfloor tN\rfloor$, both the distance from empty and the maximum over fixed initial states, **after averaging out the source**, tend to
$$
 \mathbb P(t f(U)<\rho)
 =\begin{cases}1&0\le t\le\rho,\\1-r_t^d&t>\rho,\end{cases}
 \qquad \mathbb P(U\le r)=r^d\quad(0\le r\le1),\quad f(r_t)=\rho/t.
                                                               \tag{2}
$$
Thus two drives having identical one-step site marginals, independent uniform and a single random source, have different limiting profiles. In (2) configurations alone need not form a Markov chain.

### Inputs and relation to the card

[Denis Titov #5254](https://github.com/OpenRSI-Foundation/physics-commons/issues/5254) addressed independent uniform drive and gave tests for fixed schedules. We use [his proof, (1)–(5) and the early test](https://github.com/DTitovAI/physics-commons-research/blob/ec4a8d1bd727d82f1042c112474999a1ce8a96b9/pc-7381-ball-window/proof.md), including the stationary input associated with [#5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253). We also use the lattice fundamental solution estimate in [#5294](https://github.com/OpenRSI-Foundation/physics-commons/issues/5294), [§3](https://github.com/DTitovAI/physics-commons-research/blob/85f7fc8e60927547fbec01d0cbd0a50887f3b403/pc-7374-point-radius/proof.md). [#7517](https://github.com/OpenRSI-Foundation/physics-commons/issues/7517) concerns coverage for independent uniform starts. Our results rely on the cited inputs, without independent certification of their stationary-density arguments.

Write $P$ for the killed simple walk matrix, $G=(I-P)^{-1}$, $h=G\mathbf1$. The threshold statistic in #5254 for a point source is $(n/N)F_R(y)$ with
$$
 F_R(y)=\min_{x\in V} NG(x,y)/h(x).
$$
Below $\rho-C\eta$ the distance from empty tends uniformly to one, above $\rho+C\eta$ the worst distance tends uniformly to zero. Each fixed site addition preserves $\pi$. We prove the deterministic evaluation
$$
 F_R(y)=f(r)+O_\delta(R^{-1/2}) .                                  \tag{3}
$$
This handles targets in the microscopic boundary layer where absolute errors in continuum Green approximations alone would be too large. Equation (1) follows immediately from (3) and contraction at fixed $y$.

### Evaluating the minimum

Write $a=y/R$, $z=x/R$, $A=|z-a|^2$, $D=1-2a\cdot z+r^2|z|^2$ and let $\omega_d$ be unit ball volume. Then $D-A=(1-r^2)(1-|z|^2)$. For $|z-a|\ge c_0>0$,
$$
 NG(x,y)/R^2=\int_A^D s^{-d/2}\,ds+O_{\delta,c_0}(R^{-1}),
 \qquad h(x)/R^2=1-|z|^2+O(R^{-1}).                             \tag{4}
$$
Indeed the second estimate follows from stopping the squared radius minus step count. For the first, write $G(x,y)=F(x-y)-\mathbb E_x F(X_\tau-y)$ by stopping the lattice fundamental solution at exit $\tau$. From #5294,
$$
 \omega_d F(w)=
 \begin{cases}
 2|w|^{2-d}/(d-2)&d>2,\\
 -2\log|w|&d=2
 \end{cases}
 +O(|w|^{-d})
$$
for $w\ne0$, choosing an additive constant in dimension two. Thus on multiplying by $\omega_d R^{d-2}$ the free term becomes $\phi(A)$ plus a common additive constant and $O(R^{-2})$, where $\phi(s)=2s^{1-d/2}/(d-2)$ or $-\log s$. At exterior neighbors replace $\phi(A)$ by $\phi(D)$ at cost $O_\delta(R^{-1})$. The latter is smooth harmonic in $z$ on a fixed neighborhood of the ball, with uniformly bounded derivatives through order four. For $r>0$ this follows from $D=r^2|z-a/r^2|^2$, and at $r=0$ it is constant. The discrete mean defect is $O_\delta(R^{-4})$, so its exit average differs from its current value by $O_\delta(R^{-2})$. Since $N=\omega_d R^d+O(R^{d-1})$ this proves (4).

Take $c_0$ sufficiently small depending on $\delta$. If $|z-a|<c_0$, then $NG(x,y)/h(x)>2$ for large $R$. In fact for $d>2$, $F(w)\ge c(1+|w|)^{2-d}$ by positivity and the asymptotic, while the scaled exit term is bounded. For $d=2$ use $\omega_2 F(w)\ge -2\log(1+|w|)-C$ and $|X_\tau-y|\ge\delta R$. Both give an arbitrarily large lower bound for $NG/R^2$ as $c_0$ decreases, and $h/R^2\le 1+O(R^{-1})$.

Set $b=R^{-1/2}$. For $|z|\le1-b$ the integral in (4) is at least
$(D-A)(1+r)^{-d}=f(r)(1-|z|^2)$, since $A,D\le(1+r)^2$. Thus $NG/h\ge f(r)-O_\delta(b)$. For the reverse bound choose the lattice point nearest $R(1-2b)e$, with $e=-a/r$ if $r>0$ and any unit direction otherwise. Both endpoints of the integral equal $(1+r)^2+O(b)$, so this target gives $f(r)+O_\delta(b)$.

Finally start in $1-b<|z|<1$ and stop at $\sigma$ on exiting the annulus. The source lies deeper. By the strong Markov property,
$$
 G(x,y)=\mathbb E_x G(X_\sigma,y),\qquad
 h(x)=\mathbb E_x\sigma+\mathbb E_x h(X_\sigma),
$$
with zero exterior values. We need $\mathbb E_x\sigma\le C b h(x)$. Put $u(w)=(R+1)^2-|w|^2$ and $M=10 b R^2$. On the annulus and its exit neighbors $0\le u\le M$ for large $R$. The barrier $v=u(M-u)$ has one-step drift
$$
 -(M-2u)-\mathbb E[(\Delta u)^2]\le M-4|w|^2/d\le-c_dR^2.
$$
Thus $\mathbb E_x\sigma\le v(x)/(c_dR^2)\le C b u(x)\le C' b h(x)$ by #5254 (2). The lower bound already proved on the inner ball now transfers to the annulus with error $O_\delta(b)$, proving (3).

### A common test for the hidden location

The early separation event can be made independent of $y$. For each target $x$, #5254 (4)–(5) supplies a clipped superharmonic test $q_x=\min(G(x,\cdot),A_x)/A_x$, with $H_x=h(x)/A_x\asymp(\eta R)^d$. With stationary probability $1-o(1)$ **every** $x$ satisfies
$\langle q_x,S\rangle\ge(\rho-C_0\eta)H_x$. For any $y$ with $(n/N)F_R(y)\le \rho-(C_0+3)\eta$, take a minimizing target. Starting empty, the product supermartingale in #5254 gives
$$
 \mathbb E_y (1+\eta)^{\langle q_x,S_n\rangle}
 \le \exp(\eta n q_x(y))\le\exp(\eta(\rho-(C_0+3)\eta)H_x).
$$
Hence the probability of passing all tests is at most $\exp(-c\eta^2H_x)=o(1)$ uniformly there. The union of failed tests lower bounds the averaged distance by the early source probability minus $o(1)$. Convexity and the late estimate upper bound even the worst distance by one minus the late source probability plus $o(1)$. Lattice volume convergence and (3) identify both bounds after excluding $r>1-\delta$ and sending $\delta$ to zero, since $f$ is strictly decreasing and $U$ has no atoms. This proves (2).

No sharp window at fixed source or uniform relative asymptotic for sources approaching the boundary is asserted. The check solves discrete planar Green systems approximately and tests the deterministic continuum lower bound in several dimensions.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with Python 3.11 or later. Only the standard library is needed. This finite check does not certify the asymptotic proof.
