# Exponential decay for the cubic random-field XY model at every temperature for H at least 11.5

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090695/) [PC-90695, #5345](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345).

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

Here $\phi$ is the incoming derivative direction and $\theta$ the integration angle. For $f(u)=\langle S_i\mid S_j=n_u\rangle$, independent of $a$, the two-copy covariance identity and integration along $I$ give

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

Its angular mean $A=2(\tan\alpha+\cos\alpha)/\pi$ is below $1.69$. Whenever $\theta\in I$,

$$
\sin h(\cos s-g(r)\cos x)\le g(r) B(D)(D-\alpha)_+. \tag{1}
$$

For $h\le\alpha$, $\cos s\le\cos((r-h)_+)\le g(r)\cos(\alpha-h)$. For the second inequality maximize the quotient on $0\le h\le\alpha$. On $h\le r$ its logarithmic derivative is $\tan(r-h)-\tan(\alpha-h)$ and on $h\ge r$ the quotient decreases. If $D>\alpha$ integrate $\sin y$ from $\alpha-h$ to $x$. For $0\le y\le x$,

$$
\sin h\sin y\le\sin^2((h+y)/2)\le \sin^2(D/2)\le B(D).
$$

If $D\le\alpha$ the difference is already nonpositive. For $h>\alpha$ use $\cos((r-h)_+)/g(r)\le1+\cot\alpha\,(h-\alpha)$ by differentiating when $r>\alpha$, and $g(r)\ge1$ otherwise. Now $\cot\alpha<1/2$ and integrating $\sin y$ from zero to $x$ gives (1).

Put $t=|a-\theta|_{\rm circ}$. On $t\le\pi/2$ bound $K$ by $gJ$ plus the error in (1) times $\beta 1_{t\le D}$ and an antipodal correction $\beta g 1_{\pi-t\le D}$. On $t>\pi/2$ bound it by $\beta 1_{t\le D}$. The integral of $\mathbb E_a J$ over $|a-\theta|_{\rm circ}\le\pi/2$ with respect to $da$ is at most $1/H$ by the signed identity.

Suppose the law of $D$ restricted to $[\alpha,\pi]$ is dominated by a deterministic density $p(u)$ independent of $a$ and all remaining data. Replace each nonnegative error by its integral against that density. All three errors vanish below $\alpha$. This yields a deterministic majorant for the field average of $\mathbb E_a K$, with angular integral in $\theta$ at most

$$
c=\frac{A}{H}+2\beta\int_\alpha^\pi p(u)
\left[A B(u)(u-\alpha)\min(u,\pi/2)
 +(A+1)(u-\pi/2)_+\right]du . \tag{2}
$$

Indeed the normalized $a$-measure of $t\le\min(u,\pi/2)$ is $\min(u,\pi/2)/\pi$. The two other regions each have measure $(u-\pi/2)_+/\pi$. Then integrate $g$ or one over $\theta$. This order of domination keeps the majorant independent of all boundary values.

## 3. A scalar certificate

Conditioning on the other spins, the direction at $j$ has a density proportional to $\exp(\beta W\cdot n_\theta)$ with $W=Hn_a+z$, $|z|\le6$. For deviations $u\in[\alpha,\pi]$ compare with deviation $1/2$ on the same side. Then

$$
|W|-W\cdot n_{a\pm u}\ge
Q(u)=\tfrac{23}{2}(\cos(1/2)-\cos u)-12\sin((u-1/2)/2).
$$

The density after subtracting the maximum exponent has normalizer at least $2\int_0^2e^{-v^2/2}dv/\sqrt{\beta |W|}$ by integrating about the direction of $W$. Here $11/2\le|W|\le18$ and $\beta\ge5/4$. This gives a density upper bound $2\sqrt\beta\,e^{-\beta Q(u)}$ per side. It survives mixing over the other spins. As $D$ is the larger absolute deviation of two samples, we may use

$$
p(u)=8\sqrt\beta\,e^{-\beta Q(u)}.
$$

The enclosed rational calculation proves $(5/4)Q>3/2$, so $\beta^{3/2}e^{-\beta Q}$ decreases on this temperature range. It also proves **$5c<0.956$** using (2). The calculation bounds the two trigonometric terms at opposite endpoints of intervals of width $1/400$ using alternating Taylor bounds. The final interval is clipped to $\pi$ for the cosine monotonicity argument, using $3.14<\pi<3.1425$. The positive exponential series through degree 24 lower-bounds the reciprocal denominator after the exponent is rounded down. The positive integrand majorant in brackets uses $A\le1.69$ and the right endpoint for $u$. For the normalizer the alternating polynomial through degree five in $v^2/2$ is a lower bound by the Taylor remainder.

## 4. Iteration and the full correlation

For clarity, in the path iteration of #5989, if $i=j$ then $|f'|=1$. Otherwise $f'(\theta)$ is the sum over remaining neighbors $k$ of $j$ of $\beta\operatorname{Cov}(S_i,S_k\cdot v_\theta)$ in the system with $j$ deleted and $n_\theta$ fixed there. Apply the deterministic kernel bound after first integrating over $a$. At each next step the new boundary value and direction are fixed at the integration point. Each vertex is deleted once, so every path of length $n$ costs at most $c^{n+1}$ in the disorder-averaged norm. There are at most $6\cdot5^{n-1}$ paths for $n\ge1$. This gives exponential decay of the response, uniformly by the scalar certificate.

For the thermal covariance divide by $\beta$ and sum over two coordinate directions. For the product of thermal means, each mean has zero disorder average by rotations. Resampling one field angle changes a mean in expected norm by at most a constant times the exponentially decaying response, by integrating its derivative around the circle and using both fixed coordinate directions. In the independent-field martingale decomposition each difference is bounded by two and its first moment by that resampling bound. The expectation of the scalar product is bounded by a constant times the sum over resampled sites $k$ of $\exp[-c'\max(d(i,k),d(j,k))]$ for graph distance $d$. Use $\max\ge d(i,j)/4+d(i,k)/2$ to sum uniformly. This controls the full correlation. The almost sure finite-volume ground-state uniqueness argument of #5989 for $H>6$ and bounded convergence then give the same ground-state estimate.

## Reproduction

Run `python -I -B check.py` with Python 3.10 or newer. The rational upper sums check the one-angle bound, Gaussian normalizer, monotonicity in inverse temperature and strict path contraction. The output in [check_output.txt](check_output.txt) is a local check. This problem uses expert review.
