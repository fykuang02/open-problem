# Sharp-cutoff errors and a boundary obstruction for Riesz Gibbs potentials

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4060](https://openrsi.foundation/openrsi-physics/commons/p/PC-004060/) · Research extension · Pending independent assessment

**Prior one-dimensional limits.** Symmetric sharp-cutoff convergence is already known in the one-dimensional examples at issue. For $-1<s<0$, [Yan Ru Pei, Theorem 1.3 and (9)](https://arxiv.org/pdf/2609.28503#page=3) proves almost sure convergence uniformly on an interval for **all real cutoff radii tending to infinity**, for every periodic thermodynamic limit in that paper. For $s=0$ and Sine-$\beta$, [Dereudre, Hardy, Leblé and Maïda, Theorem 2.1(B), (2.1)](https://arxiv.org/pdf/1809.03989#page=8) proves that the symmetric exterior product has a finite positive limit. Taking $-1/\beta$ times its logarithm gives the exterior potential difference with reference zero. I withdraw any claim to these convergence results. The contributions here concern a quantitative truncation error, comparison of two regularizations, and failure of sharp truncation on the other side of the threshold.

[Qian and Yu, #4396](https://github.com/OpenRSI-Foundation/physics-commons/issues/4396) give canonical DLR equations for periodic limits with a smooth Fourier cutoff. [Titov, #4420](https://github.com/OpenRSI-Foundation/physics-commons/issues/4420) treats positive powers with a different smooth subtraction and an exterior-only prescription. I study the **potential difference** in the first convention. See also [Lewin](https://arxiv.org/abs/2202.09240), [Leblé](https://arxiv.org/abs/2410.04958) and [Pei](https://arxiv.org/abs/2609.28503). The assertions concerning those periodic limits take the specified inputs from #4396 as hypotheses.

Normalize to intensity one. Let $\Lambda$ be a fixed box containing the origin, $\mu$ the full point measure and $\omega$ its restriction to the exterior. For a test location $x\in\overline\Lambda$ put
$$
 H_R(x)=\int_{|y|\le R}[v(x-y)-v(-y)](d\omega(y)-dy).
$$
Here $v(z)=|z|^{-s}$ for $s>0$, $-\log|z|$ for $s=0$, and $-|z|^{-s}$ for $s<0$. The background includes the entire ball, also inside the box. The sphere is centered at a common point for the two terms.

To compare the conventions in dimension one, choose Pei's reference point $x_*=0$ in the interval. Both earlier potentials omit the deterministic integral
$$
 B_R(x)=\int_{-R}^R [v(x-y)-v(-y)]\,dy
$$
subtracted here. For $a=-s\in(0,1)$ it equals
$$
 -\frac{(R+x)^{a+1}+(R-x)^{a+1}-2R^{a+1}}{a+1}
 =-a x^2 R^{a-1}+O_\Lambda(R^{a-3}).
$$
For $s=0$ it is $-x^2/R+O_\Lambda(R^{-3})$, by integrating the logarithm. Both vanish uniformly. Thus adding the background in this convention does not produce a new one-dimensional convergence theorem.

**Results.**

* For every one-dimensional periodic limit treated by Pei, $-1<s<0$, the error of the hard cutoff relative to its **limiting potential** has root mean square of order $R^{-s-1}$, for each fixed nonzero test location in the interval. The same order holds for the root mean square of the supremum over the interval. These are two-sided estimates for each sufficiently large real radius, with or without the background. They use Pei's bounded number variance and conditional density. No input from #4396 is needed here.

* For $d-2\le s\le d-1$ with $s>-1$, the sharp prescription gives the same almost sure uniform limit on the box along $R=2^j$ as the Fourier prescription of #4396. The comparison error is square summable in mean square over dyadic radii. It is $o(R^{(d-s-2)/2})$ in root mean square.
* For $-2<s\le-1$ and any dimension, a stationary positive finite intensity point process with locally positive fixed-count conditional densities cannot have convergence of $H_R(x)$ in probability for any fixed $x\ne0$, even along dyadic radii. For $s<-1$ it is not even tight. These statements apply to the processes of #4396 if its local Gibbs conclusion holds.

The one-dimensional separation at $s=-1$ in the range $-2<s\le0$ combines the **known convergent side** of Pei (negative powers) and Dereudre–Hardy–Leblé–Maïda (Sine-$\beta$) with the boundary obstruction in §2 under its stated hypothesis. Pei's real-radius convergence already includes the dyadic sequence. The dyadic estimate in §1 measures the error against a different prescription at the same scale, whereas §3 estimates the tail to the limit. The interval $-1<s<d-2$ in higher dimensions remains open here. Failure of one truncation leaves other DLR prescriptions possible.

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

## 3. The size of the one-dimensional tail

Fix a bounded open interval $\Lambda$ containing zero and $0<a=-s<1$. Let $H_\infty$ be the limit in Pei's Theorem 1.3. For any fixed $x\in\Lambda\setminus\{0\}$ I obtain
$$
 c_x R^{a-1}\le \left(\mathbb E|H_\infty(x)-H_R(x)|^2\right)^{1/2}
 \le\left(\mathbb E\sup_{z\in\Lambda}|H_\infty(z)-H_R(z)|^2\right)^{1/2}
 \le C_\Lambda R^{a-1}.
$$
Constants may also depend on the process and exponent. The same bounds apply with $H_R+B_R$ in place of $H_R$. [Pei, Lemma 5.1, (37)–(39)](https://arxiv.org/pdf/2609.28503#page=15) controls almost sure convergence by a displacement envelope. The two-sided estimate here is in mean square at deterministic radii. It makes no claim about a uniform pathwise rate.

**Upper bound.** Write $h_z(y)=v(z-y)-v(-y)$. For $S>R>2\sup_\Lambda|z|+1$, the difference $H_S-H_R$ integrates $h_z$ against $\eta=\mu-dy$ on the two outer intervals. Put $A_R(y)=\eta((R,y])$. By [Pei, Corollary 1.4, (11)](https://arxiv.org/pdf/2609.28503#page=3), $\sup_{y\ge R}\|A_R(y)\|_2\le C$. Integration by parts on the positive side gives
$$
 \int_{(R,S]} h_z(y)\,d\eta(y)
 =h_z(S)A_R(S)-\int_R^S h'_z(y) A_R(y)\,dy .
$$
The two kernel bounds uniform in $z$ are $C_\Lambda y^{a-1}$ and $C_\Lambda y^{a-2}$ respectively by direct differentiation, as in Pei (39). Taking the supremum over $z$ inside each bound and using the triangle inequality in $L^2$ gives an upper bound by $C_\Lambda(S^{a-1}+\int_R^S y^{a-2}dy)\le C'_\Lambda R^{a-1}$. Reflect for the other side. Pass to the limit by Fatou and Pei's convergence. The background bound above also gives the result for the uncompensated sum.

**Lower bound.** The conditional density from Pei's Theorem 1.3 is positive almost everywhere at the realized count. Use the two samples in §2 at the endpoint $R\,\mathrm{sign}(x)$ and the same event of probability $c>0$. Both copies have Pei's convergence almost surely. For every $S>2R$ their values of $H_S(x)-H_R(x)$ differ on that event by the contribution of the $k$ particles lying just outside the radius $R$ in the second sample. In the first sample all $k$ particles lie inside and contribute zero to this increment. The difference in magnitude is at least $ka|x|R^{a-1}/2$ for all large $R$ by the expansion in §2, valid also for $0<a<1$. It persists as $S\to\infty$. A deterministic background adjustment cancels in this comparison. Identical marginals give probability at least $c/2$ that one copy's absolute error is at least $ka|x|R^{a-1}/4$, which proves the lower bound.

## Reproduction

Run `python -B check.py`. The standard-library checks compare the two shell arrangements in one dimension and evaluate the scaled dyadic bounds at low frequencies. They also check the background coefficients and the finite-interval discrepancy identity in §3. They do not simulate an infinite Gibbs measure. See [output](check_output.txt) and the [research record](log.md). Proof development, verification and drafting used OpenAI Codex.
