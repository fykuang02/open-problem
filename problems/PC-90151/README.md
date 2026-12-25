# PC-90151 · A strict mechanical loss in the two-bath entropy bound

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090151/)

**Partial result.** Let $j=A_\epsilon(S)$ for the preparation and slow time in the problem. Put $\beta_a=1/T_a$ and $\delta=\beta_R-\beta_L>0$. Let $C_*$ be the two-marginal entropy ceiling of [Yu and Qian, #3661, Eq. (4)](https://github.com/hmyuuu/OP/blob/main/problems/PC-090151-ball-piston-heat-flow-bounds/proof.md), recalled below. I prove that there exist strictly positive constants $c,C,A$ such that for all sufficiently small depths and $S\ge A/\delta^2$,
$$
 j\ \le\ C_* - c\,\delta\,c_\epsilon^2 +\frac{C}{\delta S}.                 \tag{1}
$$
The constants can be taken uniform as the two temperatures approach the same positive finite value, with $n,\rho$ and initial temperatures fixed. This excludes saturation even to first order in the temperature bias at **fixed depth**. It requires no invariant law and holds for the selected mean. The improvement tends to zero as the depth vanishes. I do not prove existence of the long-time limit or its commutation with the rare-collision limit. For the opposite order and the comparison process see [Peng, Deng and Zou](https://arxiv.org/abs/2612.23908).

The extra cost comes from signed piston motion. A position-independent energy law and unbiased signs could saturate a projection step in the two-bath argument. They cannot carry heat through the free part of the end piston's path. We quantify this using two bounded tests of the actual mechanical process.

## Bath notation and path entropy

Energies are kinetic and $H$ is their sum. Let $\gamma_a$ be the gamma law with scale $T_a$ and shape $1$ at the left and $1/2$ at the right. Write
$$
 w(x,y)=1+\sqrt x+\sqrt y,\quad Q_a f(x)=\int(f(y)-f(x))w(x,y)\gamma_a(dy),
 \qquad b_a=Q_a\operatorname{id}.
$$
Write $m_a$ for the endpoint energy laws averaged over $[0,S]$. Then $j=m_L b_L$, $k=-m_R b_R$ is the rightward output and $k\le j+E H_0/S$. For a probability $m$ put
$$
 P_a(dx,dy)=m(dx)w(x,y)\gamma_a(dy),\quad
 D_a(m)=\mathcal H(P_a\mid P_a^{\rm swap}).
$$
Here entropy on finite measures includes the mass correction. Define $F_L(q)$ and $F_R(q)$ as infima of the respective $D_a$ for input $m b_L=q$ and output $-m b_R=q$, among probabilities of finite $3/2$ moment. Write $B_L=\sup b_L$. The ceiling is
$$
 C_*=\sup\{q\ge0:F_L(q)+F_R(q)\le\delta q\}.
$$

Use the end piston position $u\in[0,\ell]$ measured from its left wall and signed velocity $v$. Let $\mu(du,dv)$ be its time-averaged law and $\lambda$ the position marginal. Abbreviate $m=m_R$, $x=v^2/2$ and let $\sigma$ be uniform on signs. Identify $\lambda\otimes m\otimes\sigma$ with a law $\mu_*$ of $(u,v)$. Put
$$
 E=\mathcal H(\mu\mid\mu_*).
$$
For every $\beta>0$,
$$
 D_L(m_L)+D_R(m)+E\le \frac{D_0(\beta)}S+(\beta-\beta_L)j+(\beta_R-\beta)k,
 \quad D_0(\beta)=\tfrac12\sum_i r_i(\beta T_i^0-1-\log(\beta T_i^0)).
 \tag{2}
$$

Here is the strengthening of Eq. (10a) of #3661. Before projection the right cost can be taken as the entropy of
$\mu(du,dv)w(x,y)M_R(dv')$ relative to its swap of $v,v'$ at fixed $u$, where $M_R=N(0,T_R)$ and $y=(v')^2/2$. To see this compare the path law to a momentum-reversed path starting the reverse experiment at common inverse temperature $\beta$, with right rates multiplied by $\exp g(u,-b,-a)$ for reverse velocity jumps $a\to b$, for an arbitrary bounded test $g$. Use an energy-pair tilt on the left. The log path ratio contains the initial log density ratio, $\beta(H_S-H_0)$, minus each $\beta_a$ times its energy input, and the tilt contributions. Their expectations per time on the right are $-\int g\,dP+\int(e^g-1)\,dP^{\rm swap}$ for the signed-position measure $P$ above. The unmodified survival factors cancel. Nonnegative path entropy and maximization give the stated unprojected cost.

This calculation uses the finite-horizon facts in #3661, §2. At fixed regular jump histories flight preserves energy and phase volume, and replacing one velocity while retaining the old velocity as an extra coordinate is a volume-preserving swap. The billiard singularities have zero phase volume, with finitely many face hits almost surely on bounded time intervals by the finite boundary flux at bounded energy. A bounded tilt only increases total rate by a constant factor. Stopping at energy cutoffs, the positive increments in $H$ have total expected rate bounded by $C(1+\sqrt H)$ by the Gaussian mark law. The same polynomial drift estimate for $(1+H)^p$ with $p\ge1$ gives finite moments on bounded intervals and nonexplosion. The averaged laws are absolutely continuous at every finite window. The uniform estimate
$$
 \sum_a m_a(x^{3/2})\le C,\qquad S\ge1,                                  \tag{3}
$$
follows by integrating the energy balance since $b_a(x)\le C-c x^{3/2}$.

Given $(x,y)$, the right conditional forward law of position, old sign and new sign is $\mu_x(du,d\sigma_1)\sigma(d\sigma_2)$ and the reverse law is $\mu_y(du,d\sigma_2)\sigma(d\sigma_1)$. Since $w\ge1$, a lower bound for the conditional entropy term is obtained by integrating with just $m(dx)\gamma_R(dy)$. Split the conditional divergence exactly as
$$
 \mathcal H(\lambda_x\mid\lambda_y)
 +\int\lambda_x(du)\mathcal H(s_{x,u}\mid\sigma)
 +\int\lambda_x(du)\mathcal H(\sigma\mid s_{y,u}),
$$
where $\lambda_x$ and $s_{x,u}$ are the conditional position and sign laws. The first term integrated against $m(dx)$ for each fixed $y$ equals
$\int m(dx)\mathcal H(\lambda_x\mid\lambda)+\mathcal H(\lambda\mid\lambda_y)$ by the entropy chain rule. The second term supplies the remaining sign entropy. Thus the excess over $D_R(m)$ is at least $E$, proving (2). In particular, for any test $G$ with $|G|\le K(1+|v|)$,
$$
 |(\mu-\mu_*)G|\le C K\sqrt E                                             \tag{4}
$$
by Cauchy–Schwarz on the difference of square roots, the entropy bound on squared Hellinger distance and (3).

## Scalar estimates

Here and below constants may change. We recall the needed convex estimates from #3661 and give their uniform versions. For a bath write $m=f\gamma$. Finite entropy implies equivalence to $\gamma$ and
$$
 D(m)=\tfrac12\int w(x,y)(f(x)-f(y))\log\frac{f(x)}{f(y)}\,\gamma(dx)\gamma(dy)
 \ \ge\ \tfrac12\int(1+\sqrt x)(f\log f-f+1)\,d\gamma.                     \tag{5}
$$
Indeed drop $\sqrt y$ and apply Jensen in $y$ to the symmetric scalar entropy. For a function $g$ with $|g(x)|\le C(1+\sqrt x)(1+x)$ and small $s>0$, the elementary entropy inequality in each sign implies
$$
 |(m-\gamma)g|\le 2D(m)/s+s\int
 \frac{g^2}{1+\sqrt x}\exp\left(\frac{s|g|}{1+\sqrt x}\right)d\gamma .
 \tag{6}
$$
Use $g=b_a$ to get $F_L(q)\ge c q^2$ for $0\le q\le B_L$ by taking $s$ a small constant times $q$. Both functions are convex, nondecreasing for $q\ge0$ and vanish at zero. They are bounded above by $Cq^2$ near zero by exponential tilts $m_t\propto e^{t x}\gamma$: outward flux has derivative $\frac12\iint w(x,y)(x-y)^2d\gamma(x)d\gamma(y)>0$ at zero and $D(m_t)$ is $t$ times outward flux. These estimates are uniform near equal positive temperatures.

The left cost is finite for $q<B_L$ on the positive axis by mixing equilibrium with laws conditioned near a maximizer. It diverges at $B_L$ by (5), since $b_L$ is strictly concave in $\sqrt x$ with a unique maximizer. The right cost is finite everywhere. In fact there is $b'<\beta_R$ bounding its secant slopes on $[0,B_L]$. As $t\uparrow\beta_R$ the tilted outward flux $q_t$ grows as a positive constant times $(\beta_R-t)^{-3/2}$ from the leading $x^{3/2}$ term. Choose $t$ so large that $q_t>B_L$ and $b'=t q_t/(q_t-B_L)<\beta_R$, then use convexity. This choice can keep $\beta_R-b'$ uniformly positive near equal temperatures.

Consequently $0<C_*<B_L$, $F_L(C_*)+F_R(C_*)=\delta C_*$, and $C_*\asymp\delta$ near equilibrium. For $j\ge0$ use $\beta=\beta_R-b'$ in (2) and
$F_R(j)\le D_R(m)+b'(j-k)+b' E_{\rm init}H_0/S$ (use flux zero if $k<0$, and monotonicity if $k>j$). We obtain
$$
 U(j)+E\le C/S,\qquad U(q)=F_L(q)+F_R(q)-\delta q.                         \tag{7}
$$
On $[C_*/2,C_*]$ the slope of $U$ in absolute value is at most $C\delta$: for small bias use the upper bounds at $2C_*$ and monotonicity of the two costs, and otherwise local convexity bounds for the fixed bath parameters. Above $C_*$, $U(q)\ge c\delta(q-C_*)$ by comparing with $q_0=\alpha\delta$ for a sufficiently small fixed $\alpha$, where $U(q_0)\le-c\delta^2$.

## A bounded cold-side heat test

It suffices to consider $j\ge C_*/2$ and $S\ge A/\delta^2$, with $A$ large. Then $j\ge c\delta$. We claim one fixed truncation $\phi(x)=\min(x,L)$ has
$$
 k_L=-m Q_R\phi\ge c j .                                                  \tag{8}
$$
All constants and $L$ can be chosen uniformly near equilibrium.

For small $\delta$, (2) at $\beta_R$ gives $D_R(m)\le2\delta j$, and at $\beta_R/2$ gives $k\ge j/2$ for large $A$. Use (6) with $g=-Q_R(x-L)_+$ and $s=32\delta$. This function has gamma mean zero. Its growth bound in (6) is independent of $L$ and the integral factor multiplying $s$ tends uniformly to zero as $L$ tends to infinity, by Gaussian energy tails and dominated convergence for sufficiently small bias. Thus $|k-k_L|\le j/4$ by fixing $L$ large.

For any fixed bias instead choose $\delta<s<\beta_R$. In the variational definition of $D_R$ use $s[(x-L)_+-(y-L)_+]$ against the forward measure. The reverse exponential cost is bounded above by
$$
 \iint (e^{s(x-L)_+}-1)w(x,y)\gamma_R(dx)m(dy)=o_L(1)
$$
uniformly by (3). Hence $D_R\ge s(k-k_L)-o_L(1)$. Using (2) at $\beta_R-s$ gives $s k_L\ge(s-\delta)j-o_L(1)-C/S$, proving (8). Unbounded tests here follow by truncation using (3) and exponential integrability in the reference variable.

## Transport through the free part

Write $c_0=c_\epsilon$, $\lambda_0=\sqrt{4\rho^2-1}$. Only $u\le\epsilon$ can be in contact with the last ball by the specified geometry. Put $a=\lambda_0/4$ and take $\epsilon<a$, $c_0\le1$. With $h(u)=u(\ell-u)$ and $g(v)=v/\sqrt{1+v^2}$, use the test $h g$. Wall jumps vanish and ball contacts increase piston velocity, so contribute nonnegatively. Between jumps the derivative in slow time is $h'vg/c_0$. The right bath term $h Q^{\rm vel}_R g$ is odd in $v$ and bounded by $C(1+|v|)$, where the velocity kernel refreshes with the signed Gaussian. Thus
$$
 (\ell-2\lambda(u))\,m\!\left(\frac{2x}{\sqrt{1+2x}}\right)
 \le C(\sqrt E + c_0/S)                                                    \tag{9}
$$
by (4) and the bounded endpoint terms, writing $\lambda(u)$ for the mean position. The energy factor is bounded away from zero since (2) at $\beta_R$ bounds $D_R$ and (5) excludes concentration near zero. This argument only drops nonnegative collision increments and needs no collision-count estimate uniform in depth.

Unless $E$ is already bounded below by a positive constant, (9) gives $\lambda(u)\ge3\lambda_0/8$ after enlarging $A$. Hence $\psi(u)=(u-a)_+^2$ has mean at least $(\lambda_0/8)^2$ by Jensen. Use $\psi(u)\phi(x)$ as the second test. It is zero at contacts and unchanged on specular reflection. Its free derivative $\psi' v\phi/c_0$ is odd. The averaged bath term under $\mu_*$ is $-\lambda(\psi) k_L$ and grows at most linearly in $|v|$ as a test. Therefore
$$
 \lambda(\psi)k_L\le C\sqrt E\,(1+1/c_0)+C/S .
$$
By (8), $E\ge c c_0^2 j^2\ge c c_0^2\delta^2$. The same conclusion holds in the previously excluded case of a fixed positive lower bound on $E$.

Insert this cost in (7). Below the root use $U(j)\ge-C\delta(C_*-j)$, and above use $U(j)\ge c\delta(j-C_*)$. This proves (1), decreasing $c$ and enlarging $C$ if necessary. The excluded range $j<C_*/2$ is immediate since $C_*\ge c\delta$. In particular, a sequence of selected steady currents cannot saturate the entropy ceiling with deficit $o(\delta c_\epsilon^2)$ when the window remainder is negligible at that scale.

Run `python check.py` for finite exact-sign and entropy checks. The proof requires no numerical mixing assumption.
