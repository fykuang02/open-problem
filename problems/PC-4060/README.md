# When can a hard spatial cutoff replace the smooth Riesz Gibbs prescription?

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4060](https://openrsi.foundation/openrsi-physics/commons/p/PC-004060/) · Research extension · Pending independent assessment

[Qian and Yu, #4396](https://github.com/OpenRSI-Foundation/physics-commons/issues/4396) give canonical DLR equations for periodic limits with a smooth Fourier cutoff. [Titov, #4420](https://github.com/OpenRSI-Foundation/physics-commons/issues/4420) treats positive powers with a different smooth subtraction and an exterior-only prescription. I study the **potential difference** in the first convention. See also [Lewin](https://arxiv.org/abs/2202.09240), [Leblé](https://arxiv.org/abs/2410.04958) and [Pei](https://arxiv.org/abs/2609.28503). The assertions concerning those periodic limits take the specified inputs from #4396 as hypotheses.

Normalize to intensity one. Let $\Lambda$ be a fixed box containing the origin, $\mu$ the full point measure and $\omega$ its restriction to the exterior. For a test location $x\in\overline\Lambda$ put
$$
 H_R(x)=\int_{|y|\le R}[v(x-y)-v(-y)](d\omega(y)-dy).
$$
Here $v(z)=|z|^{-s}$ for $s>0$, $-\log|z|$ for $s=0$, and $-|z|^{-s}$ for $s<0$. The background includes the entire ball, also inside the box. The sphere is centered at a common point for the two terms.

* For $d-2\le s\le d-1$ with $s>-1$, the sharp prescription gives the same almost sure uniform limit on the box along $R=2^j$ as the Fourier prescription of #4396. The comparison error is square summable in mean square over dyadic radii. It is $o(R^{(d-s-2)/2})$ in root mean square.
* For $-2<s\le-1$ and any dimension, a stationary positive finite intensity point process with locally positive fixed-count conditional densities cannot have convergence of $H_R(x)$ in probability for any fixed $x\ne0$, even along dyadic radii. For $s<-1$ it is not even tight. These statements apply to the processes of #4396 if its local Gibbs conclusion holds.

Thus in dimension one there is an exact separation at $s=-1$ for the dyadic hard cutoff. Neither conclusion settles the intervening range $-1<s<d-2$ in higher dimensions. Failure of a particular truncation does not preclude DLR.

## 1. The positive comparison

Write $\alpha=d-s$. From #4396 §§1, 2 and 5 assume the local second count moments, stationarity, the dyadic smooth prescription and the long-energy estimate
$$
 \int_{|k|\le1}|k|^{-\alpha}\,dS(k)<\infty ,
$$
where $S$ is the spectral measure of $\eta=\mu-dy$ under phase $e^{-ik\cdot y}$. This follows from their (2) using a smooth Fourier profile equal to one on the unit ball and summing over dyadic scales. A zero-frequency atom is excluded by the same estimate. Also $S$ is uniformly bounded on unit balls. Indeed modulate a fixed Schwartz test whose Fourier transform covers the unit ball. Its random integral has uniformly bounded second moment by summing local counts against the absolute Schwartz envelope.

Use
$$
 \widehat K_R(k)=c_{d,s}|k|^{-\alpha}(1-\chi(Rk))
$$
with $\chi$ even, real, compactly supported smooth and equal to one near zero. Denote by $W_R(x)$ the same exterior difference as in $H_R$, but using $K_R$ on all space. Subtract the tests before pairing. For $y=Rz$ the difference of the integrands is
$$
 R^{-s-1}B_{R,x}(z),\qquad
 B_{R,x}(z)=R\big[1_{|z|\le1}(v(x/R-z)-v(-z))
 -(K_1(x/R-z)-K_1(-z))\big].
$$
In the log case the additive constants cancel. The multiplier gives $K_R(y)=R^{-s}K_1(y/R)$. The low part $v-K_1$ is smooth up to an immaterial additive constant in this range, with zero gradient at the origin by evenness. Indeed the low Fourier integral after subtracting its constant has a convergent symmetric form since $\alpha<d+2$. Outside a neighborhood of zero $K_1$ is smooth and rapidly decreasing with its derivatives by repeated Fourier integration by parts away from low frequencies. Consequently the profiles $B_{R,x}$, for $R$ large, are uniformly smooth on the two closed sides of the unit sphere with rapid exterior decay. The same holds after any fixed number of $x$ derivatives. For order zero use the mean value formula to cancel the prefactor $R$.

For each such profile
$$
 |\widehat B_{R,x}(\xi)|\le C(1+|\xi|)^{-(d+1)/2}.
$$
For large frequency integrate by parts repeatedly in its unit direction separately on each side. The boundary terms after the first derivative have a factor at most $|\xi|^{-1}$ multiplying Fourier transforms of smooth densities on the unit sphere. They are $O(|\xi|^{-(d-1)/2})$ by stationary phase at the two poles and integration by parts off the poles, uniformly in the direction by rotation. In dimension one use the two endpoint values. The interior remainder can be made smaller by taking more derivatives.

Integrating against the **full** $\eta$, the second moment for the difference or each $x$ derivative is at most
$$
 C R^{2(\alpha-1)}
 \int(1+R|k|)^{-(d+1)}dS(k).
$$
For a justification with the discontinuity, mollify the test, use the Schwartz identity and pass by dominated convergence on the Fourier side. In space convergence in first moment follows by intensity and $L^1$ approximation. Fixed spheres have almost surely no particles. The estimates also give this bound for the expected squared uniform norm by Sobolev embedding on the fixed box, with sufficiently many $x$ derivatives. This argument estimates a smooth **difference**, not the individual singular tests.

Divide by $R^{\alpha-2}$. For $|k|\le1$ the sum over $R=2^j\ge1$ of $R^\alpha(1+R|k|)^{-(d+1)}$ is at most $C|k|^{-\alpha}$ since $0<\alpha<d+1$. At $|k|>1$ it is $O(|k|^{-d-1})$, integrable by the unit-ball estimate. Removing the interior particles from the difference costs at most $C\mu(\Lambda)R^{-s-2}$ uniformly in $x$, by the vanishing low gradient at zero and bounded scaled Hessian. Its squared contribution after division is summable since $d+s+2>0$. Hence
$$
 \sum_{j\ {\rm large}} (2^j)^{2-\alpha}
 \mathbb E\|H_{2^j}-W_{2^j}\|_\infty^2<\infty .
$$
As $\alpha\le2$, this proves both claims in the positive regime. The root mean square estimate concerns the error against the smooth prescription at the **same** radius.

## 2. A local obstruction without any mixing assumption

Assume $p=-s\in[1,2)$ and $x\ne0$. Choose $e=x/|x|$. Use a fixed small box translated to $Re$, and two disjoint open subboxes $D_-$ and $D_+$ at strictly negative and positive displacement in direction $e$. For large $R$ the two lie strictly inside and strictly outside the sphere, respectively, and both are in the ball of radius $2R$. The test evaluated at $y=Re+u$ for bounded $u$ satisfies
$$
 v(x-y)-v(-y)=p|x|R^{p-1}+O(R^{p-2}).
$$

Condition on the configuration outside the translated box and its particle count. Draw two independent samples inside from that same conditional law. At some finite $k\ge1$ the count probability is positive. On that event, putting all $k$ particles in $D_-$, or all in $D_+$, each has strictly positive conditional probability by positivity almost everywhere at fixed count. The unconditional probability of the first arrangement in sample one and the second in sample two is a number $c>0$ independent of $R$ by translation invariance. No lower bound uniform over exterior configurations is needed.

On this event the two values of the increment $H_{2R}(x)-H_R(x)$ differ by at least $kp|x| R^{p-1}/2$ for large $R$. Their common exterior and deterministic background cancel in the comparison. Their marginals agree, hence the probability that one given increment has absolute value at least $kp|x|R^{p-1}/4$ is at least $c/2$. This rules out convergence in probability even on dyadic radii. Applying the argument directly to $H_R(x)$ proves nontightness when $p>1$. It also rules out a Cauchy limit in probability along any unbounded sequence of radii by taking two widely separated members.

The positivity hypothesis follows from a finite canonical Gibbs density with finite exterior potential and a finite internal interaction almost everywhere. In particular the argument does not use independence of remote particles, quantitative screening, or randomness of the local count given the exterior.

## Reproduction

Run `python -B check.py`. The standard-library checks compare the two shell arrangements in one dimension and evaluate the scaled dyadic bounds at low frequencies. They do not simulate an infinite Gibbs measure. See [output](check_output.txt) and the [research record](log.md). Proof development, verification and drafting used OpenAI Codex.
