# Varying the phonon frequency raises the averaged threshold-excess bound to 3s/(2C)

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91274](https://openrsi.foundation/openrsi-physics/commons/p/PC-091274/) · Partial result for review

## Bound in the original units

Use $t=\alpha^2$, $G(t)=-E_{\sqrt t}(0)$, $S(t)=\sqrt{2m_{\rm eff}(\sqrt t)}$ and $D(t)=p_c(\sqrt t)-S(t)$. Write $G(t)/t\to C>0$, $S(t)/t\to s>0$. For each fixed $\lambda>1$ I get

$$
 \liminf_{T\to\infty}\frac1{(\lambda-1)T}\int_T^{\lambda T}D(t)\,dt
 \ \ge\ \frac{3s}{2C}.
$$

The subtraction uses the actual mass at each coupling. This bounds the limsup from below and constrains any finite limit. It does not establish convergence.

## Dilation and an affine parameter

Replace $N$ by $\omega N$ at fixed bare vertex and coupling $\sqrt t$, $\omega>0$. Denote the new energy by $E_{t,\omega}^{*}(p)$. Dilating $k=\sqrt\omega\,q$ gives

$$
 E_{t,\omega}^{*}(p)=\omega E_{\sqrt{t/\omega^3}}(p/\sqrt\omega).
$$

Indeed the normalized change on the one-particle space supplies $\omega^{3/4}$, the inverse momentum supplies $\omega^{-1/2}$, and division by $\omega$ leaves the vertex multiplied by $\omega^{-3/4}$. Squaring the vertex strength rescales $\alpha$ by $\omega^{-3/2}$, so its square scales by $\omega^{-3}$. The identity passes from dilated cutoffs to the form limit.

For fixed $t$ let $F(\omega,y)$ be the limsup as $L\to\infty$ of $L^{-1}$ times the logarithm of the vacuum matrix element of $\exp(-L H^*_{t,\omega}(\sqrt y\,\mathbf e))$ for a fixed unit vector $\mathbf e$. As in [#12413](https://github.com/OpenRSI-Foundation/physics-commons/issues/12413), use the unnormalized vacuum expansion. At frequency $\omega$ each interval $(u,v)$ carries $e^{-\omega(v-u)}$ from free phonon propagation. Equivalently dilate the unit-frequency formula above and change Brownian time back to $[0,L]$. In the Coulomb action the two time factors give $\omega^2$, the Brownian distance contributes $\omega^{-1/2}$ and the coupling contributes $\omega^{-3/2}$, canceling exactly.

More explicitly, expand the Brownian exponential of
$\sqrt t\int_{0<u<v<L}e^{-\omega(v-u)}|B_v-B_u|^{-1}du\,dv$
with coordinate variance $2u$ at time $u$. Represent each inverse length as $\sqrt{2/\pi}\int_0^\infty e^{-a^2|B_v-B_u|^2/2} da$. For fixed intervals and auxiliary variables this is a Gaussian tilt independent of $\omega,y$. Integration of the endpoint phase leaves a factor $e^{-y V/2}$ for a nonnegative tilted coordinate variance $V$. All expansions with phase are dominated by the zero-momentum integral. Thus the vacuum element is a positive mixture of
$\exp(-\omega\sum(v-u)-yV/2)$, with mixing measure independent of both variables. Hölder gives joint log convexity. The free term and spectral upper bound give $-y\le F\le-E^*_{t,\omega}(\sqrt y)$ and the convexity inequality survives the limsup.

Near $y=0$ equality with the spectral upper bound follows by dilation and vacuum overlap. Hence with $u=t/\omega^3$,

$$
 f(\omega)=F(\omega,0)=\omega G(u),\qquad
 F(\omega,y)=f(\omega)-y/S(u)^2+o(y).
$$

At a differentiability point of $f$, convexity gives
$F(1,y)\ge f(\omega)+(1-\omega)f'(\omega)-y/S(u)^2$.
Indeed with $b=1-\omega$ sandwich $F(\omega+hb,hy)$ between
$2F(\omega,hy/2)-f(\omega-hb)$ and $(1-h)f(\omega)+hF(1,y)$ and pass to $h\downarrow0$. No differentiability at the band edge is needed.

## The cost of a fixed shift

Convexity of $\omega G(1/\omega^3)$ gives local absolute continuity of $G$. This convex function is asymptotic to $C/\omega^2$ at zero. Comparing derivatives to secants at $(1\pm\delta)\omega$ and then taking $\delta\downarrow0$ gives $\omega^3 f'(\omega)\to-2C$ here for $t=1$, wherever differentiable. Since $f'=G(u)-3uG'(u)$, this implies $G'(u)=C+o(1)$ in essential supremum on tails.

Fix $d>0$, choose $u=t+d$ and $\omega=(t/u)^{1/3}$. The support just obtained implies, for almost all $t$,

$$
 E_{\sqrt t}(p)-E_{\sqrt t}(0)\le B(t)+p^2/S(t+d)^2,\qquad
 B(t)=G(t)-G(t+d)+3u(1-\omega)G'(u)\ge0 .
$$

The nonnegativity follows at $p=0$. The key change from logarithmic coupling is
$3u(1-\omega)=d+d^2/(3t)+O_d(t^{-2})$.
Consequently $B=o(1)$ essentially uniformly. Writing angle brackets for the stated mean,

$$
 \langle tB\rangle\longrightarrow Cd^2/3 .
$$

To check the only cancellation, put $r=G'-C$. Besides the quadratic term and $o(1)$ one must average
$\int_0^d t(r(t+d)-r(t+v))\,dv$. For fixed $v$ translate both integrals. On the overlap their weights differ by at most $d$, and the endpoint intervals have length at most $d$ with weights $O_\lambda(T)$. After division the error is bounded by a constant times the essential tail supremum of $|r|$, uniformly in $v$.

For large $t$ with $B<1$, every $p<S(t+d)\sqrt{1-B}$ is below threshold, so

$$
 D(t)\ge S(t+d)-S(t)-\frac{S(t+d)B}{1+\sqrt{1-B}} .
$$

Measurability follows from the common-core variational formula, continuity in momentum by concavity after subtracting $p^2$ on a line, and countable momentum approximations for the threshold and curvature. Nonnegative extended integrals suffice by the tangent bound. Averaging the first difference gives $sd+o(1)$ by the two endpoint intervals. The last term has mean tending to $sCd^2/6$ by nonnegativity of $tB$ and uniform convergence of its multiplier to $s/2$ off a null set. Maximization of $sd-sCd^2/6$ at $d=3/C$ proves the claim.

## Attribution and checks

[#12413](https://github.com/OpenRSI-Foundation/physics-commons/issues/12413) proves the averaged bound s/C via logarithmic coupling. I follow its support and averaging method with a different parameter, improving the constant. The leading edge law in [#11135](https://github.com/OpenRSI-Foundation/physics-commons/issues/11135) does not enter.

Inputs are the vacuum formula and near-origin spectral facts in [Polzer](https://arxiv.org/abs/2206.14425) and the strong-coupling energy and mass limits in [Brooks](https://arxiv.org/abs/2409.08835), in the units of the problem.

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The exact rational check tests the dilation, cost expansion and optimization. The spectral steps rely on the references and the written argument.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
