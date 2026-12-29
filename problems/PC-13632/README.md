# An attractive Kirkwood endpoint with a Gibbs kernel of infinite Palm entropy

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-13632](https://openrsi.foundation/openrsi-physics/commons/p/PC-013632/) · Research extension · Pending independent review

The GNZ notion of Gibbsianness and the hierarchy of *all* factorial densities are as in the card. [Bo Chen, #9595](https://github.com/OpenRSI-Foundation/physics-commons/issues/9595) already gives a general criterion, the stable strict-interior theorem, the repulsive endpoint, and a smooth-outside-core attractive non-Gibbs endpoint. For the original setting see [Kuna, Lebowitz and Speer](https://arxiv.org/abs/math-ph/0612075) and [Frommer](https://arxiv.org/abs/2506.08242). Here a limiting member of Chen's renewal construction still has a GNZ kernel at the maximum density, but that kernel has infinite Palm entropy and no $L^{1+\delta}$ moment for any $\delta>0$. We compute the entropy blowup for the entire interpolating family.

## The result

Use the one-dimensional hard core 1 and $\rho=1/128$. For $0\le j\le3/32$ we construct $g_j$ smooth, nonincreasing and in $[1,16]$ on $(1,\infty)$, identically one after $7/4$, with maximum realizable density exactly $\rho$. Let $\mathbb P_\varepsilon$ be its Kirkwood law at density $\lambda=(1-\varepsilon)\rho$ and $P^!_\varepsilon$ its reduced Palm law at zero. As $\varepsilon\downarrow0$ through positive values, using natural logs,
$$
D(P^!_\varepsilon\Vert\mathbb P_\varepsilon)
=\rho j\log(1/\varepsilon)+\frac3{16}\log\log(1/\varepsilon)+O_j(1).
$$
For $j>0$ the first coefficient is also the singular mass at the endpoint. For $j=0$ the endpoint is absolutely continuous with infinite relative entropy. These statements concern insertion weights and do not claim a continuous specification.

## Renewal construction

We adapt [#9595, SIMPLE §§1–3](https://github.com/bochencs/pc13632-kirkwood-closure-gibbsianness-dichotomy/blob/0c9a38133dfa1935285bbfafe959bfa1f887afc1/SIMPLE.md) by letting the plateau length shrink to zero. Write $A=1/8$, $c=17/32$, $d_1=1/16$, $d_2=1/8$. Let $L_d(x)$ be the normalized integral up to $x$ of $\mathbf1_{(0,d)}(v)\exp[-1/(v(d-v))]$, constant outside the transition interval. Define
$$
 w(x)=A-\frac A2 L_{d_1}(x-c+d_1)
          -\left(\frac A2-\rho\right)L_{d_2}(x-c-j),
\qquad
 \psi(t)=\mathbf1_{1<t<2} w(t-1).
$$
Put $u(t)=\psi(t)+\rho\mathbf1_{t\ge2}$ and $g_j(t)=u(|t|)/\rho$. Nonadjacent allowed points never interact. Stability follows since each point has at most two interacting neighbors. The case $j=3/32$ uses exactly the two smooth steps of the earlier example with these choices of shape.

Let $H(s)=(\psi*\psi)(2+s)$. Up to $s=15/16$ we have $H'=A(2w-A)$ since the two arguments cannot both exceed $15/32$. Thus $H$ increases to $H(c)=A^2(c-d_1/2)=\rho$, by symmetry of the step, is constant on $[c,c+j]$ and decreases thereafter up to $15/16$. Beyond that point the larger argument in the convolution of the two $w$ factors lies between $15/32$ and one. Bound $w$ there by $A$ up to $c$, $A/2$ up to $3/4$ and $\rho$ subsequently, using $c+j+d_2\le3/4$. Doubling this larger-argument integral gives
$$
 H\le2(A^2/16+7A^2/64+A\rho/4)=3\rho/4.
$$

For completeness solve $f=u-u*f$ by the locally finite alternating convolution expansion. Up to two $f=\psi$, and on $(2,3)$ it is $\rho-H(t-2)$. Set $S(t)=1-\int_0^t f$ on $t\ge0$, $m=\int\psi<A$. For $t\ge2$,
$$
 f(t)=\rho S(t-2)-(\psi*f)(t).
$$
On $(3,4)$ the convolution costs at most $3\rho/4+m\rho$, so $f\ge\rho(1/4-2m)>0$. Also $f(t)\le\rho S(t-2)$ from two through four and $S(t)>1/2$ there. Induct over unit intervals above four. The previous bounds $S(t-2)\ge S(t-4)/2$ and $f(y)\le\rho S(y-2)$ for the arguments $y=t-v$, $1<v<2$, give
$$
 \rho(1-2m) S(t-2)\le f(t)\le \rho S(t-2).
$$
Then $S(t-2)-S(t)\le2\rho S(t-4)\le4\rho S(t-2)$ closes the induction. In particular $f(t)\ge c_0 e^{-C_0t}$ above three. The Laplace transform $\widehat f=\widehat u/(1+\widehat u)$, with $\widehat u=\rho/s+O(1)$ near zero, proves normalization and mean $1/\rho$.

The stationary renewal law with gaps $f$ has ordered factorial densities $\rho\prod_i u(x_{i+1}-x_i)$ by successive renewal, giving the Kirkwood hierarchy. For any realizable density $\lambda$ compare the density of pairs separated by $2+s\in(2,3)$ to the density of those pairs with a point between them. At most one intervening point is possible. Hence $\lambda^2\ge\lambda^3 H(s)/\rho^2$ almost everywhere. The essential supremum of $H$ is $\rho$ even for the isolated maximum at $j=0$, giving $\lambda\le\rho$. Independent thinning realizes the rest, and bounded local counts give uniqueness by inclusion-exclusion.

## Palm likelihood

Write $p=1-\varepsilon$. The thinned renewal gap density is $f_\varepsilon=p\sum_{k\ge1}\varepsilon^{k-1}f^{*k}$. Let $a,b$ be distances to the nearest points left and right of zero. Under the stationary law their joint density is $\lambda f_\varepsilon(a+b)$ by length bias and uniform location within the gap. Under the reduced Palm law it is $f_\varepsilon(a)f_\varepsilon(b)$. In either case the remaining outward gaps are independent with the same law. Thus wherever absolutely continuous the GNZ kernel at the test point is
$$
\kappa_\varepsilon=\frac{f_\varepsilon(a)f_\varepsilon(b)}{f_\varepsilon(a+b)}
$$
by multiplying the likelihood by $\lambda$, with zero on irrelevant null sets and translation to other insertion sites. For $\varepsilon>0$ the denominator is positive for $a+b>2$. At zero thinning the only possible obstruction is $a+b\in[2+c,2+c+j]$, of reduced Palm mass $\rho j$ because $f*f=H(\,\cdot\,-2)$ there. In particular this obstruction disappears at $j=0$.

## The two divergent terms

For $\varepsilon>0$ the entropy is
$$
 2\int f_\varepsilon\log f_\varepsilon-\log\lambda
 -\int (f_\varepsilon*f_\varepsilon)(t)\log f_\varepsilon(t)\,dt .
$$
The first integral stays bounded by $f_\varepsilon\le\sum f^{*k}=u\le A$ and comparison with the unit exponential density using the bounded first moment for $p\ge1/2$. The portion of the last integral above three is bounded since $f_\varepsilon\ge p f$ and $-\log f(t)\le C(1+t)$ there. On $(2,3)$ the two densities in the last integral are $p^2 H(s)$ and $p(\rho-H(s)+\varepsilon H(s))$ respectively, $s=t-2$. The plateau contributes $\rho j\log(1/\varepsilon)+O(1)$. Outside the plateau only the two shoulders can be singular.

Write $v>0$ for distance from the nearest plateau edge and $G(v)=\rho-H(s)$ on that side. For small $v$, integrating $H'$ and using step symmetry gives, with a positive constant depending on the side,
$$
G(v)=C_i\int_0^v(v-y)e^{-1/[y(d_i-y)]}\,dy,\qquad
-\log G(v)=\frac1{d_i v}+O(1+|\log v|).
$$
The upper bound on the integral follows by monotonicity of the exponential near zero. For a lower bound restrict to $v-2v^2<y<v-v^2$, costing only a factor of order $v^4$ and a bounded change in the exponent. On either shoulder $H$ is bounded away from zero. With $L=\log(1/\varepsilon)$ the negative log in the integral is therefore
$\min(L,1/(d_i v))+O(1+|\log v|)$.
Replacing $p^2 H$ by $\rho$ produces a bounded integrated error since $\varepsilon L$ is bounded and $G(v)/v$ is integrable. Integration up to a small fixed distance gives $(\rho/d_i)\log L+O(1)$ per shoulder. Their sum gives $3/16$. At $j=0,\varepsilon=0$ the uncapped shoulder integral diverges, while the numerator logs remain integrable by the same entropy bound. This proves infinite endpoint entropy, and $x\log x=O(1+x^{1+\delta})$ at infinity excludes every higher positive moment of the kernel.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. Uses SciPy for quadrature. Rational arithmetic checks the plateau, mass and coefficients, and a scaled change of variable checks the inverse-distance logarithmic singularities. No finite quadrature is used to infer divergence. See [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with derivation, checks and writing. This note has no assigned grade.
