# A stability inequality for the full log-amplitude profile at the revival exponent

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91633](https://openrsi.foundation/openrsi-physics/commons/p/PC-091633/). Related threads include [#15977](https://github.com/OpenRSI-Foundation/physics-commons/issues/15977) · [#16069](https://github.com/OpenRSI-Foundation/physics-commons/issues/16069).

Use the laws of [Shen's manuscript](https://github.com/Brandon3555-ops/pc91633-revival-exponent/blob/8a27fa374dc097be018fc96131455de736b156c7/proof.md), including general width $w>2$. Let $Y\ge0$ have mean $x>0$ and support diameter at most $wx$. Set $G(t)=\mathbb E e^{-itY}$, $f=-x^{-1}\log|G|$, $\delta=1-2/w$, and for $0<B<1$ put
$$
F_B(t)=\frac w2\int_B^{\min(1,\max(t,B))}\sqrt{\frac{u^2-B^2}{1-u^2}}\,du,\qquad t\ge0.
$$
The probability exponent of #16069 is $2F_\delta(1)$. The following stability result uses its [two-arc lemma, Sections 1–3](https://github.com/Brandon3555-ops/pc91633-revival-exponent/blob/8a27fa374dc097be018fc96131455de736b156c7/lattice.md). It holds even without imposing $G(1)=0$.

Suppose $\delta<B<1$ and $\inf_{t\ge1} f(t)\ge F_B(1)$. Then
$$
 f(t)\ge F_B(t),\qquad
 \int_0^\infty |f(t)-F_\delta(t)|\frac{dt}{t^2}
 +\frac{\pi\,\inf\operatorname{supp}Y}{2x}
 \le \frac{w\pi}2(B-\delta).
$$
Indeed the spectral-floor term alone is at most $w\pi(B-\delta)/4$. Thus if the late probability exponent approaches the sharp value, the profile converges in this weighted space, including on the initial interval. For the question take $w=3$, $\delta=1/3$. The continuous strictly decreasing function $B\mapsto F_B(1)$ makes the estimate invertible.

## Keeping the interior of the gap

First assume strict inequality in the hypothesis. Shift $Y$ down by its spectral floor $y_0$ and round $(Y-y_0)/h$ randomly to its two adjacent integers preserving its conditional mean. The generating polynomial $P$ has degree at most $d=\lceil wx/h\rceil$ and modulus at most one on the circle. On $h\le|\theta|\le\pi$,
$$
|P(e^{-i\theta})|\le \sup_{t\ge1}|G(t)|.
$$
Indeed the interpolation identity (4) of #16069 expresses the rounded characteristic function as a sum of the shifted law's characteristic functions at $(\theta+2\pi k)/h$, with nonnegative weights $\operatorname{sinc}^2((\theta+2\pi k)/2)$ summing to one. All these frequencies have absolute value at least one.

Choose $\sin(b/2)=B\sin(h/2)$. For the logarithmic potential $U$ of the probability measure in the two-arc lemma, $U-U(1)$ is zero on the central arc $|\theta|\le b$, constant $-M$ on the outer arc, and on $b\le|\theta|\le h$ equals
$$
 -\frac12\int_b^{|\theta|}\sqrt{\frac{\cos b-\cos v}{\cos v-\cos h}}\,dv .
$$
Here $M$ is the positive integral including the factor $1/2$ at $h$. Scaling $v=hu$ gives $dM/x\to F_B(1)$, since $b/h\to B$ and the integrand extended by zero is bounded by $C(1-u^2)^{-1/2}$ by the sine product formula. Strict slack therefore yields $\log|P|\le d(U-U(1))$ on both arcs for all small $h$. The difference is subharmonic on their complement including infinity, where the degree bound makes it bounded above with removable upper extension. The maximum principle gives the comparison throughout.

Take $\theta=ht$ for fixed $t$. The rounding error in energy is at most $h$, so the moduli converge to $|G(t)|$. The same dominated limit for the partial integral gives $f(t)\ge F_B(t)$. The weak hypothesis follows by first increasing $B$ slightly and then decreasing it to its stated value.

## Logarithmic integral

The shifted characteristic function $H$ is analytic and bounded by one in the lower half-plane. At $-iy$ for $y>0$, Jensen's inequality and the Poisson bound give
$$
 (x-y_0)y\ge-\log H(-iy)\ge
 \frac{2xy}{\pi}\int_0^\infty\frac{f(t)}{t^2+y^2}\,dt .
$$
For the second inequality map the disk center to $-iy$ and apply the submean inequality for $\log|H|$ on smaller circles, then Fatou to its nonnegative negative. This also covers real zeros. Let $y\downarrow0$. In contrast, integration by parts gives
$$
 \int_0^\infty F_B(t)t^{-2}dt=\frac w2\int_B^1\sqrt{\frac{u^2-B^2}{1-u^2}}\frac{du}{u}=\frac{w\pi}4(1-B).
$$
With $u^2=B^2+(1-B^2)\sin^2\theta$ the last integrand becomes $(1-B^2/u^2)d\theta$, evaluated by the tangent substitution. At $\delta$ the budget is exactly $\pi/2$. Both $F_\delta$ and $f$ dominate $F_B$, so bounding their absolute difference by the sum of their excesses proves the assertion. The result concerns integrated logarithms, allowing isolated times of exact orthogonality.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
