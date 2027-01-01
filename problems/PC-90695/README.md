# Exponential decay for the cubic random-field XY model at every temperature for H at least 11.5

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090695/) [PC-90695, #5345](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345).

**Correction to the [original certificate](https://github.com/fykuang02/open-problem/tree/6a0f278453b4ed8c56069011e8652b3eaee9b17c/problems/PC-90695).** The [review of #17999](https://github.com/OpenRSI-Foundation/physics-commons/issues/17999#issuecomment-8281316926) identified a missing factor of two in the program and suggested comparing the opposite angular deviation with the field direction. The earlier value $0.9553725$ did not certify (2). With the original density and the missing factor restored, the same upper sum is about $1.176$, which does not prove contraction. Equation (2) is unchanged. Section 3 now adds both signs at fixed local field before averaging. The new estimate gives $5c<0.988$ and retains the field threshold. A second, finer check gives $5c<0.984$.

## Statement and prior results

For each fixed $H\ge23/2$ there are $C,m>0$ independent of $L\ge3$ and $0<\beta<\infty$ such that

$$
|G_{\beta,H,L}(x)|\le C e^{-m\operatorname{dist}_\infty(0,x)} .
$$

This also holds for the disorder average of the ground-state correlation. Directions are independent and uniform on the unit circle, the exchange is one and $G$ is the **full** correlation.

For strong disorder see [Feldman's ground-state argument](https://arxiv.org/abs/cond-mat/0002109). [#5657](https://github.com/OpenRSI-Foundation/physics-commons/issues/5657) ([proof](https://github.com/QingyunQian/OpenProblemHunter/tree/74bc12d600898c1cc37e5af2da31433ba815ff81/problems/PC-090695-result)) gave the all-temperature threshold 12 and [#5989](https://github.com/OpenRSI-Foundation/physics-commons/issues/5989) ([proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90695/tree/e3c19c4d3940baf85c02f201640367f52b82f325)) reached 11.85, as well as 6.5 at sufficiently low temperature. On the other side [#6365](https://github.com/OpenRSI-Foundation/physics-commons/issues/6365) ([proof](https://github.com/Schuture/physics-commons-solutions/tree/cffaa2f99cf57da920998b82dc384f441bead586/PC-90695-random-field-xy)) proves order up to distances of order $H^{-a}$ for each $a<2$ in the weak-field low-temperature regime and [#13453](https://github.com/OpenRSI-Foundation/physics-commons/issues/13453) ([proof](https://github.com/yuema137/physics-commons-tasks/tree/f1a7b6c2bb8ba7c9141815e6339021e007dffb2b/results/pc-090695-rough-xy)) proves a Brownian increment limit and the asymptotic correlation deficit there on a specified mesoscopic range. I do not settle the weak-field alternatives or lower the 6.5 threshold.

I use the deterministic temperature tests and the path iteration of #5989. In its notation, only the range $11.5\le H\le12$, $\beta\ge5/4$ needs a new estimate. Indeed for $\beta\le1$ the test $q_0$ is strictly below one since $6\beta f(\beta(H-6))<6/(H-6+1/(2\beta))\le1$. For $1\le\beta\le5/4$ the condition $H\ge12-5/(8\beta)$ suffices there. These bounds are uniform by continuity on the compact intervals including $q_0\to0$ at zero. For fixed $H>12$ use $q_0\le6/(H-6)$.

## 1. An arc based at the field

Let $n_a=(\cos a,\sin a)$ and $v_a=n'_a$. In an arbitrary remaining set of vertices with fixed exterior spins, at a vertex $j$ fix every field except its direction $a$. Write $\mathbb P_a$ for its spin marginal and take two independent samples. **Lift both angles into $[a-\pi,a+\pi)$**, order them, and let $I$ be the intervening interval with midpoint $b$ and half-length $h$. Thus $h$ can exceed $\pi/2$. Put

$$
x=|b-a|,\quad D=x+h\le\pi,\quad
r=\operatorname{dist}(\theta-\phi,\pi\mathbb Z),\quad
s=\operatorname{dist}(b-\phi,\pi\mathbb Z).
$$

At finite temperature the marginals have densities, so coincident samples and samples on the cut have probability zero. Here $\phi$ is the incoming derivative direction and $\theta$ the integration angle. For $f(u)=\langle S_i\mid S_j=n_u\rangle$, independent of $a$, the two-copy covariance identity and integration along $I$ give

$$
|\beta\operatorname{Cov}(S_i,S_j\cdot v_\phi)|
\le\int_0^{2\pi}|f'(\theta)|\,\mathbb E_a K\,d\theta,\quad
K=\beta\sin h\cos s\,1_{\theta\in I}.
$$

Membership is modulo $2\pi$. For $B_\theta=(\theta,\theta+\pi)$ on the circle we also have the signed identity

$$
H^{-1}\partial_a\mathbb P_a(B_\theta)=\mathbb E_a J,\qquad
J=\beta\sin h\cos x\,(1_{\theta\in I}-1_{\theta+\pi\in I}).
$$

Indeed the two endpoint values of the indicator differ by its signed jumps across $I$. The transverse spin difference in direction $v_a$ is $2\sin h\cos x$. Differentiate the original Gibbs marginal before choosing lifts.

## 2. Charging only the excess

Take $\alpha=23/20$ and set

$$
g(r)=
\begin{cases}\cos r/\cos\alpha & r\le\alpha,\\
\cos(r-\alpha)&r>\alpha,\end{cases}
\qquad B(D)=\tfrac12+\tfrac12(D-\pi/2)_+ .
$$

The angular mean of $g$ is $A=2(\tan\alpha+\cos\alpha)/\pi$ is below $1.69$. Whenever $\theta\in I$,

$$
\sin h(\cos s-g(r)\cos x)\le g(r) B(D)(D-\alpha)_+. \tag{1}
$$

For $h\le\alpha$, $\cos s\le\cos((r-h)_+)\le g(r)\cos(\alpha-h)$. For the second inequality maximize the quotient on $0\le h\le\alpha$. On $h\le r$ the derivative is $\sin(r-\alpha)/\cos^2(\alpha-h)$, including the one-sided derivative at zero. On $h\ge r$ the quotient decreases. The maximum is attained at $h=0$ for $r\le\alpha$ and at $h=\alpha$ for $r>\alpha$. If $D>\alpha$ integrate $\sin y$ from $\alpha-h$ to $x$. For $0\le y\le x$,

$$
\sin h\sin y\le\sin^2((h+y)/2)\le \sin^2(D/2)\le B(D).
$$

If $D\le\alpha$ the difference is already nonpositive. For $h>\alpha$ use $\cos((r-h)_+)/g(r)\le1+\cot\alpha\,(h-\alpha)$ because for $r>\alpha$ that quotient has derivative at most $\tan(r-\alpha)\le\cot\alpha$, and $g(r)\ge1$ otherwise. Now $\cot\alpha<1/2$ and integrating $\sin y$ from zero to $x$ gives (1).

Put $t=|a-\theta|_{\rm circ}$. On $t\le\pi/2$ bound $K$ by $gJ$ plus the error in (1) times $\beta 1_{t\le D}$ and an antipodal correction $\beta g 1_{\pi-t\le D}$. On $t>\pi/2$ bound it by $\beta 1_{t\le D}$. The integral of $\mathbb E_a J$ over $|a-\theta|_{\rm circ}\le\pi/2$ with respect to $da$ is at most $1/H$ by the signed identity.

Suppose the law of $D$ restricted to $[\alpha,\pi]$ is dominated by a deterministic density $p(u)$ independent of $a$ and all remaining data. Replace each nonnegative error by its integral against that density. All three errors vanish below $\alpha$. This yields a deterministic majorant for the field average of $\mathbb E_a K$, with angular integral in $\theta$ at most

$$
c=\frac{A}{H}+2\beta\int_\alpha^\pi p(u)
\left[A B(u)(u-\alpha)\min(u,\pi/2)
 +(A+1)(u-\pi/2)_+\right]du . \tag{2}
$$

Indeed the normalized $a$-measure of $t\le\min(u,\pi/2)$ is $\min(u,\pi/2)/\pi$. The two other regions each have measure $(u-\pi/2)_+/\pi$. Then integrate $g$ or one over $\theta$. The normalized signed contribution at each $\theta$ is at most $g(r)/(2\pi H)$, hence $A/H$ after integration. This order of domination keeps the majorant independent of all boundary values. Denote the square bracket in (2) by $M(u)$.

## 3. Adding the two sides before averaging

Let $H_0=23/2$ and $\beta_0=5/4$. Work throughout with $H_0\le H\le12$, $\beta\ge\beta_0$. Condition on all spins except the one at $j$. Its angular density **with respect to radians** is

$$
 \rho_W(\theta)=Z_W^{-1} \exp[-\beta(|W|-W\cdot n_\theta)],
 \qquad W=Hn_a+z,\qquad |z|\le6 .
$$

Write $W_\parallel=W\cdot n_a\ge H_0-6$ and $W_\perp=W\cdot v_a$. We have $11/2\le |W|\le18$. Integrate about the direction of $W$ out to angular distance $2/\sqrt{\beta |W|}<\pi$ on each side. The inequality $1-\cos t\le t^2/2$ implies

$$
 Z_W\ge\frac{2}{\sqrt{\beta |W|}}\int_0^2e^{-v^2/2}\,dv
 \ge \frac{z_0}{\sqrt{\beta |W|}},\qquad
 z_0=4\sum_{k=0}^{5}\frac{(-2)^k}{k!(2k+1)}.
$$

The second inequality uses the degree-five Taylor lower bound for $e^{-x}$ at $x=v^2/2$, with nonnegative remainder. The check gives $z_0>0$ and $4z_0^2>18$, so $Z_W^{-1}<2\sqrt\beta$.

Choose $\sigma\in\{-1,1\}$ with $\sigma W_\perp\ge0$, using either sign in a tie. For $\alpha\le u\le\pi$, compare on the $\sigma$ side with $n_{a+\sigma/2}$. The distance from this vector to $n_{a+\sigma u}$ is $2\sin((u-1/2)/2)$, giving

$$
 \begin{aligned}
 |W|-W\cdot n_{a+\sigma u}
 &\ge W\cdot(n_{a+\sigma/2}-n_{a+\sigma u})\\
 &\ge H_0(\cos(1/2)-\cos u)-12\sin((u-1/2)/2)=:Q(u).
 \end{aligned}
$$

On the opposite side compare with $n_a$ itself. Since $\sin u\ge0$,

$$
 |W|-W\cdot n_{a-\sigma u}
 \ge W_\parallel(1-\cos u)+\sigma W_\perp\sin u
 \ge (H_0-6)(1-\cos u)=:R(u).
$$

Thus for a **single** sample the conditional density of its absolute lifted deviation $U$ is bounded by

$$
 \rho_W(a+u)+\rho_W(a-u)
 \le 2\sqrt\beta\big(e^{-\beta Q(u)}+e^{-\beta R(u)}\big).
$$

This sum is independent of which side was assigned to $Q$. The bound survives averaging over all other spins, even if the sign changes with the conditioning. For two samples, $D=x+h=\max(U_1,U_2)$. For every Borel set $E\subset[\alpha,\pi]$,

$$
 \mathbf 1_{\{D\in E\}}\le
 \mathbf 1_{\{U_1\in E\}}+\mathbf 1_{\{U_2\in E\}} .
$$

The endpoint $u=\pi$ has no atom at finite temperature. Consequently (2) permits the deterministic choice

$$
 p(u)=4\sqrt\beta\big(e^{-\beta Q(u)}+e^{-\beta R(u)}\big).\tag{3}
$$

In particular the factor multiplying the **sum** of exponentials in the integral for $c$ is $8\beta^{3/2}$. Its three factors of two come from the angular integration, the two samples and the bound on $Z_W^{-1}$. Both angular signs are included in the sum.

### Two exact upper sums

Set $\bar A=169/100$, $\pi_-=157/50$ and $\pi_+=1257/400$. The check bounds $\pi$ by the signs of the sine series at these two rational numbers, using $3<\pi<4$. Divide $[\alpha,\pi]$ into the intersections with $[x,y]=[k/400,(k+1)/400]$ for $460\le k\le1256$. The following bounds hold throughout each intersection.

* For each gap, use an upper bound for $\cos x$, a lower bound for $\cos(1/2)$ where present and an upper bound for $\sin((y-1/2)/2)$ where present. Cosine decreases up to $\pi$ and the sine argument remains in $[0,\pi/2]$ even at $y=\pi_+$. The Taylor sums use the sign of the first omitted term, since their omitted tails alternate with decreasing magnitude.
* Both lower gap bounds $d$ satisfy $\beta_0 d>3/2$. Thus $\beta^{3/2} e^{-\beta d}$ decreases for $\beta\ge\beta_0$ and is at most $(7/5)e^{-\beta_0 d}$. The code rounds $\beta_0 d$ down to a multiple of $10^{-4}$ and uses the reciprocal of the positive exponential series through degree 24 at that rounded argument.
* Bound $M$ from above at $y$ using $\bar A$, $\pi_-$ in the positive parts and $\pi_+$ in the minimum. Each product of this majorant and a reciprocal series is rounded **up** to a multiple of $10^{-10}$. The final cell contributes a full width $1/400$, although its integration stops at $\pi$.

The three terms below bound the contributions of the signed derivative, the $Q$ side and the $R$ side, respectively. The 797-interval calculation yields

$$
 5c\le \frac{169}{230}
 +\frac{55146240611}{250000000000}
 +\frac{15908201043}{500000000000}
 =\frac{2270523138419}{2300000000000}<0.988.
$$

For a separate check of the integral, [fine_mesh.py](fine_mesh.py) uses 1,594 cells of width $1/800$ from $23/20$ through $2514/800$. It brackets $\pi$ between $2513/800$ and $2514/800$, uses higher-order Taylor enclosures for the gaps and rounds the reduced exponents down to multiples of $10^{-5}$. It evaluates the degree-28 lower bound on the positive exponential by Horner's rule and rounds the combined integrand up in units of $10^{-11}$. This yields

$$
5c\le\frac{226087278772699}{230000000000000}<0.984.
$$

Both programs use rational comparisons. The finer grid checks the integral with a different implementation. The analytic bounds, including the density normalization and the path argument, remain essential.

## 4. Iteration and the full correlation

For clarity, in the path iteration of #5989, if $i=j$ then $|f'|=1$. Otherwise $f'(\theta)$ is the sum over remaining neighbors $k$ of $j$ of $\beta\operatorname{Cov}(S_i,S_k\cdot v_\theta)$ in the system with $j$ deleted and $n_\theta$ fixed there. Apply the deterministic kernel bound after first integrating over $a$. At each next step the new boundary value and direction are fixed at the integration point. Each vertex is deleted once, so every path of length $n$ costs at most $c^{n+1}$ in the disorder-averaged norm. There are at most $6\cdot5^{n-1}$ paths for $n\ge1$. This gives exponential decay of the response, uniformly by the scalar certificate.

In this window $1/\beta\le4/5$. For the thermal covariance divide by $\beta$ and sum over two coordinate directions. For the product of thermal means, each mean has zero disorder average by rotations. Resampling one field angle changes a mean in expected norm by at most a constant times the exponentially decaying response, by integrating its derivative around the circle and using both fixed coordinate directions. In the independent-field martingale decomposition each difference is bounded by two and its first moment by that resampling bound. The expectation of the scalar product is bounded by a constant times the sum over resampled sites $k$ of $\exp[-c'\max(d(i,k),d(j,k))]$ for graph distance $d$. Use $\max\ge d(i,j)/4+d(i,k)/2$ to sum uniformly. This controls the full correlation. The almost sure finite-volume ground-state uniqueness argument of #5989 for $H>6$ and bounded convergence then give the same ground-state estimate.

Outside this window, [the deterministic tests of #5989, §§1–3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90695/blob/e3c19c4d3940baf85c02f201640367f52b82f325/proof.md) bound the full correlation directly by $4q^{\lfloor(r-1)/3\rfloor}$ for $r=\operatorname{dist}_\infty(0,x)\ge2$. Here $q$ is the applicable contraction coefficient described in the introduction, with $q_2$ used on $1\le\beta\le5/4$. Thus there is no loss from dividing by a small $\beta$.

## Reproduction

Use Python 3.10 or newer with assertions enabled in this directory.

~~~text
python -I -B check.py
python -I -B fine_mesh.py
~~~

[Main certificate](check.py) · [Output](check_output.txt) · [Refined integral](fine_mesh.py) · [Output](fine_mesh_output.txt) · [Research and correction record](log.md)
