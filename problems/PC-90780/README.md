# A free-current comparison and a stronger backscattering bound

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90780](https://openrsi.foundation/openrsi-physics/commons/p/PC-090780/). Related threads include [#5798](https://github.com/OpenRSI-Foundation/physics-commons/issues/5798) · [#13296](https://github.com/OpenRSI-Foundation/physics-commons/issues/13296).

Use the Lorentzian dot and spin convention of #5798 with $a=eV/2>0$, $u=U/2\ge0$. Take any subsequential Cesàro mean at finite bandwidth and temperature, any successive cluster limits as $D\to\infty$ and then $T\downarrow0$, and denote the resulting current by $I_*$. Put
$$
 b=65536\Gamma+8u,\quad M=6250\Gamma b,\quad m=1-M/b^2,\quad
 A(\eta)=1+\frac{u^2 m^2}{M+\eta^2}.
$$
For every $\eta>0$, set $q=\min(1,(1+a^2/\eta^2)/A(\eta))$. Then
$$
 \frac{hI_*}{2e}\le 2\Gamma q\arctan\frac{a}{\Gamma q}
 \le 2\Gamma\arctan\frac{a}{\Gamma}.
$$
The last expression is the free value. The comparison with the free value is **strict for every $a,u>0$**, even when the displayed cap is one, by the edge estimate below. Moreover
$$
 \liminf_{a\downarrow0}
 \frac{2a-hI_*/(2e)}{2a^3/(3\Gamma^2)}
 \ge (1+u^2m^2/M)^2.
$$
This improves the lower coefficient $(1+u^2/(65536\Gamma b))^2$ of #13296 at every $u>0$.

## Spectral averaging

I rely on sections 1–3 of [the cluster-current proof in #13296](https://github.com/yuema137/physics-commons-tasks/blob/16d2fa074716be8eba8539e7dd7c3dfcd08002da/results/pc-090780-anderson-current-deficit/anderson-deficit.md). They give $hI_*/(2e)=\pi\Gamma\mu([-a,a])$ and the upper half-plane transform
$$
 G(z)=\int\frac{d\mu(x)}{z-x}=\frac1{P(z)+i\Gamma},\quad
 P(z)=z-u^2\int\frac{d\nu(x)}{z-x},
$$
where $\nu$ is a positive subprobability. At finite parameters their sinc estimate gives $\int\min(x^2,b^2)d\nu\le M$ for the then probability measure. Thus at least $m$ lies on $[-b,b]$. Cauchy–Schwarz on this interval gives $\int(x^2+\eta^2)^{-1}d\nu\ge m^2/(M+\eta^2)$. This last kernel vanishes at infinity so the inequality survives both vague limits. Hence $\Im P(i\eta)\ge\eta A(\eta)$.

For real $y$ let $\theta_y$ be the probability measure with transform $(P(z)-y)^{-1}$. Explicitly take the spectral measure at the scalar coordinate on $\mathbb C\oplus L^2(\nu)$ for the diagonal operators $y$ and multiplication by $x$, coupled by the bounded column $u\,1$ and its adjoint. This also gives measurability by resolvent continuity. Integrating the transform against $w(y)=\Gamma/[\pi(y^2+\Gamma^2)]$ by closing below gives $G$. Thus $\mu=\int w(y)\theta_y\,dy$.

Write $F(y)=\theta_y([-a,a])$. The negative imaginary part of its transform at $i\eta$ bounds $\eta F(y)/(a^2+\eta^2)$ above and is at most $1/\Im P(i\eta)$. Therefore $F\le q$. Also $\int F(y)dy\le 2a$. Indeed the integral over $y$ of $-\Im(P(x+i\epsilon)-y)^{-1}$ equals $\pi$ for every $x$ and $\epsilon>0$. Integrate this normalized Poisson transform over the interval enlarged by $\delta$ on both sides. Tonelli and Fatou as $\epsilon\downarrow0$ give the bound $2a+2\delta$, then send $\delta\downarrow0$.

Because $w$ decreases with $|y|$, moving mass up to the cap on $[-a/q,a/q]$ only increases the integral. Formally integrate $(F-q\,1_{[-a/q,a/q]})(w-w(a/q))\le0$ and use the mass bound. Integrating the capped profile gives the first assertion, with strict improvement for $q<1$ by strict decrease. For the small-bias claim choose $\eta=\sqrt{a\Gamma}$ for the zero-temperature result. Then $q\to1/A(0)>0$, so expanding the elementary arctangent bound gives the cubic assertion without expanding the interacting current itself.

## A strict deficit at arbitrary bias

The mass cap can be improved near the window edges. For $a,u>0$ take
$$
 \rho=\sqrt{\max(0,a^2-u^2m^2/2)},\qquad
 D_\eta=\eta^2 A(\eta)+\frac{(\rho-u^2/(2\eta))_+^2}{1+u^2/\eta^2}.
$$
Since $\nu$ has mass at most one, $|\Re P(i\eta)|\le u^2/(2\eta)$ and $\Im P(i\eta)\le\eta+u^2/\eta$. The exact Poisson-kernel bound before dropping the real part gives, for $|y|\ge\rho$,
$$
 F(y)\le\frac{a^2+\eta^2}
 {\eta\Im P(i\eta)+\eta(y-\Re P(i\eta))^2/\Im P(i\eta)}
 \le \frac{a^2+\eta^2}{D_\eta}.
$$
Now $D_\eta-\eta^2-a^2\to u^2m^2+\rho^2-a^2\ge u^2m^2/2$. Choose any sufficiently large finite $\eta$ so that $\Delta=1-(a^2+\eta^2)/D_\eta>0$. In the cap-one rearrangement the deficit on $\rho<|y|<a$ alone yields
$$
 2\Gamma\arctan(a/\Gamma)-\frac{hI_*}{2e}
 \ \ge\ 2\pi\Gamma\Delta\int_\rho^a(w(y)-w(a))\,dy>0.
$$
Indeed subtract $w(a)$ under the integral against $1_{[-a,a]}-F$ using the total mass inequality, then discard nonnegative contributions elsewhere. This bound is uniform in the choice of cluster state.

The strict comparison also holds at positive temperature after the wide-band limit. For fixed bias the current uses the same transform with a possibly different $\nu$ obeying the same estimates. The even Fermi difference $g$ is strictly decreasing on the positive half-line. Superpose centered windows of half-width $r$ under the weight $-g'(r)\,dr$. For each $r>0$ the edge argument applies to the **same** measure at the fixed physical bias, with $a$ replaced by $r$ in the window bound. Integrating gives strict comparison with the free thermal current.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 using the standard library. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The test covers limited steps only.
