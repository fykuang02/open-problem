# Fast energy relaxation forces persistent initial overlap and a fixed marginal amplitude

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-5440](https://openrsi.foundation/openrsi-physics/commons/p/PC-005440/) · Partial result for review

## Result

Set $f(q)=[\lambda q^p+(1-\lambda)q^s]/2$, $p=2,3$, integer $s>p$, $0<\lambda<1$, $a=f''(1)$ and $b=2\sqrt a$. For the random-start zero-temperature spherical descent with $\dot\sigma=-\nabla H-\mu\sigma$, take the size limit first. Assume the power laws in the question for $E,\mu,C(t,0)$ with nonzero leading coefficients. Then throughout this domain
$$
 \alpha_E>3/2\quad\Longrightarrow\quad
 C(\infty,0)>0,\qquad \mu(t)=b-3/(2t)+o(1/t).
$$
In particular, if the initial overlap vanishes, $\alpha_E\le3/2$ irrespective of the overlap exponent. I work within the physical dynamical mean-field equations (DMFT).

## A uniform late-interval comparison

Write $\alpha=\alpha_E$. Use the following facts from the equations and #7093. On $t\ge u$ the response and correlation satisfy $0<R(t,u)\le C(t,u)\le1$ and $C(t,0)=R(t,0)$. The response with the multiplier removed,
$$
 G(t,u)=R(t,u)\exp\left(\int_u^t\mu(v)\,dv\right),
$$
is the sum over noncrossing pairings of any even number of ordered integration times on $[u,t]$, with weight $f''(C(y,x))$ per arc $x<y$. This follows by the latest-arc split in the integrated response equation. The constant-weight series is
$$
 B(h)=\sum_{n\ge0}\mathrm{Cat}_n a^n h^{2n}/(2n)!
 \asymp e^{bh}(1+h)^{-3/2}.
$$
It is the Laplace transform of the probability semicircle on $[-b,b]$ with density $\sqrt{4a-z^2}/(2\pi a)$, by the even moments. The two-sided estimate follows by integrating near the upper edge.

For $\alpha>3/2$ I claim
$$
 0\le1-G(t,u)/B(t-u)\le K u^{3/2-\alpha}
 \qquad(t\ge u\ge u_0). \tag{1}
$$
Energy dissipation gives
$2(1-C(y,x))\le(y-x)(E(x)-E(y))$
by Cauchy–Schwarz on the trajectory. For $\alpha>1$, applying this distance bound on dyadic intervals from x to y and adding chord lengths also gives $1-C(y,x)\le Kx^{1-\alpha}$. The chord distance is $\sqrt{2(1-C)}$ by normalization. For $l>0$ put $D(x,l)=a-f''(C(x+l,x))$. The polynomial and the preceding inequalities give
$$
 0\le D(x,l)\le K\min\{l(E(x)-E(x+l)),x^{1-\alpha}\}.
$$
Replacing a product of normalized arc weights by one costs at most the sum of single-arc deficits. Mark one arc at $x,x+l$. Inside the arc the other pairings sum to $B(l)$. Outside the arc delete its entire interval and glue the remaining two intervals together. All noncrossing pairings there are allowed, including arcs surrounding the marked interval. Their sum integrated over all possible outside points is $B(h-l)$ for $h=t-u$. Thus
$$
 1-G/B\le K\int_0^h\int_u^{t-l}
 \frac{(1+h)^{3/2}D(x,l)}{(1+l)^{3/2}(1+h-l)^{3/2}}\,dx\,dl .
$$

For $l\le h/2$, divide x into shells $[X,2X]$ with $X=2^j u$. On each shell the integral of D in x is at most $K l^2 X^{-\alpha}$ for $l\le X$. Indeed the shifted energy integrals cancel except on the two end intervals of length l, and the energy tail is $O(X^{-\alpha})$. For $l>X$ the bound is $K X^{2-\alpha}$. Integrating against $(1+l)^{-3/2}$ costs $O(X^{3/2-\alpha})$, summable over shells.

For $l>h/2$ the integrand is bounded by $K x^{1-\alpha}(1+h-l)^{-3/2}$. Since $h-l\ge x-u$, integrating first in l and then x costs at most
$$
 K\int_u^\infty x^{1-\alpha}(1+x-u)^{-1/2}\,dx
 \le K' u^{3/2-\alpha}.
$$
This proves (1). It uses no differentiation of a power equivalent.

## Excluding zero memory

For fixed sufficiently large $u_0$, (1) and concatenating disjoint matchings at $u_0$ imply
$$
 B(t)\ge G(t,0)\ge G(t,u_0)G(u_0,0)\ge c B(t)\quad(t\to\infty).
$$
Put $Z(t)=\exp\int_0^t(b-\mu(v))\,dv$. Thus $C(t,0)\asymp Z(t)(1+t)^{-3/2}$. If the limiting overlap is zero, let $\gamma=\alpha_C>0$. Then $Z(t)\asymp(1+t)^{3/2-\gamma}$, forcing $\mu_\infty=b$. For $0\le u\le t/2$,
$$
 R(t,u)\le Kt^{-\gamma}(1+u)^{\gamma-3/2}.
$$
Its integral there tends to zero for every $\gamma>0$, including the logarithm at $\gamma=1/2$. On $t/2\le u\le t$ the ratio $Z(t)/Z(u)$ is bounded, so $R(t,u)\le K(1+t-u)^{-3/2}$. At fixed lag h we have $C(t,t-h)\to1$ and $R(t,t-h)\to e^{-bh}B(h)$ by (1).

Now use the multiplier equation
$$
 \mu(t)=\int_0^t [C(t,u) f''(C(t,u))+f'(C(t,u))]R(t,u)\,du.
$$
It follows also by taking the diagonal of the zero-temperature correlation equation, where the single-time derivative of the normalized trajectory against itself vanishes. The early part disappears by the previous bound. Dominated convergence on the late half would force
$$
 b=(a+f'(1))\int_0^\infty e^{-bh}B(h)\,dh
 =\frac{a+f'(1)}{\sqrt a}<b.
$$
The integral is the semicircle resolvent at its edge (substitute $z=b\cos\theta$), and $f'(1)<a$ since the mixture includes a degree strictly above two. This contradiction proves positive limiting overlap.

Consequently $\log Z(t)=\tfrac32\log t+O(1)$. Integrating the assumed leading power of the multiplier now forces $\mu_\infty=b$, exponent one and the stated signed coefficient.

## Scope, sources and attribution

These are necessary constraints in the physical zero-temperature dynamical mean-field equations. They do not prove that any particular mixture has a fast energy tail or determine all exponents.

Qian [#7093](https://github.com/OpenRSI-Foundation/physics-commons/issues/7093) uses a marked arc on a selected short interval to bound the approach to marginality. I integrate the marked arc with its full outside factor. The resulting relative comparison is uniform even for unbounded ratios of the two times and constrains the nonlocal part of the multiplier equation.

The input equations are those of [On weak ergodicity breaking in mean-field spin glasses](https://arxiv.org/abs/2303.00026). The positive expansion and speed estimate are from [the prior proof](https://github.com/QingyunQian/OpenProblemHunter/blob/99780d8cc7ac29e439164211b8a82ab8d5c6bed3/problems/PC-005440-result/proof.md).

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 (standard library). Compare with [the saved output](check_output.txt). An exact combinatorial test checks the outside matching factor at fixed positions and independent moment identities. No fitted aging law enters the result.

OpenAI GPT-6 via Codex assisted with literature and prior-work searches, derivation, writing and checks. A [selected work record](log.md) accompanies this result.
