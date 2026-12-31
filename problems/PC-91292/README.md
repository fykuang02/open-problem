# Large orders and exponentially accurate tuning of the Brownian loss peak

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91292](https://openrsi.foundation/openrsi-physics/commons/p/PC-091292/). Related threads include [#11296](https://github.com/OpenRSI-Foundation/physics-commons/issues/11296) · [#12358](https://github.com/OpenRSI-Foundation/physics-commons/issues/12358) · [#16303](https://github.com/OpenRSI-Foundation/physics-commons/issues/16303).

This extends the [pulse reduction](https://github.com/DelicateNorman/brownian-dipole-loss-peak/blob/2e7199709c49c48c98bbdd4f61762dbaf0d18f83/proof.md), [limiting peak](https://github.com/sultan11th/physics-commons-research/blob/8fa2823c30b9dd1f616ebd3a29c32c9e744be1b5/pc-91292/proof.md) and [finite-field expansion, Eqs. (4)–(11)](https://github.com/zqxie77/physics-commons/blob/0588ebe65415b85f4a399a3c462776bc0eeec4c5/solutions/zqxie77/PC-91292/submission/proof.md). The universal offset itself was already resolved. Here the issue is how far one can push the expansion when its order increases with field strength.

## Normalization and dependencies

For $\omega p_\theta=\partial_u[(1-u^2)(p_u-A\sin\theta\,p)]$ with regular zero-flux periodic probability solution, write
$$
 J=-\tfrac14\int_0^{2\pi}\cos\theta\int_{-1}^1 up\,du\,d\theta,\quad
 L=\log A,\quad s=2A/\omega,\quad c=s-L+\tfrac12\log L,\quad
 T=\pi s I_0(s)/(4A),\quad F=\tfrac{s^2}2(1-J).
$$
Keep $c$ in a fixed compact interval, so $T$ stays in a compact subset of $(0,\infty)$. Given $t$, let $q=\log R$ in stationarity for $R'=|R^{-1}e_1+\sqrt{2t}Z|$ with an independent standard planar normal $Z$. Take independent $Y$ with CDF $(1+\tanh y)/2$. Use the functions
$$
 M_k(t)=\mathbb E|q+Y|^k,\quad
 a_n(t)=\frac1{n+1}\binom{2n}{n}M_{2n+2}(t),\quad
 d(t)=\frac{1}{4t}\mathbb E e^{-R^{-2}/(4t)}>0.
$$
Here the argument is the pulse time itself. From #16303 I use the smooth stationary sphere density with bounded derivatives on compact time intervals, the uniform smooth bounds (9) on the transformed periodic solution, and the $O(s/A)$ total variation residual bound for its reversal law relative to the stationary one at $T$. The peak statement additionally uses the localization of #12358 and strictly positive curvature of the scaled deficit near the optimum as in #16303.

## Size of the coefficients

As $n\to\infty$,
$$
 \frac{a_n(t)}{(2n)!}\sim \frac{4d(t)}{\sqrt\pi}\,n^{3/2}.
 \tag{1}
$$
Indeed the planar random vector in the update has a smooth density with value $d/\pi$ at zero and uniformly bounded first derivatives. Thus $\Pr(q<-w)=d e^{-2w}+O(e^{-3w})$. For the positive tail use the triangle inequality at radius $r=e^w$. Except on a Gaussian event of size $O(e^{-c_0r})$, the noise norm is at most $\sqrt r$, so the two reciprocal thresholds $r\pm\sqrt r$ show $\Pr(q>w)=d e^{-2w}+O(e^{-5w/2})$. All estimates are uniform as above.

For either sign convolve the tail with the logistic density. On $0<y<w$ the leading product is $2d e^{-2w}$, and the errors integrate to $O(e^{-2w})$ from exponential savings in $y$ or $w-y$. The two exterior intervals also cost $O(e^{-2w})$. Thus
$$
 \Pr(|q+Y|>w)=(4dw+O(1))e^{-2w},\qquad
 M_k=(2dk+O(1))\,k!/2^k.
$$
Substitution and Stirling give (1). In particular at fixed pulse time the inverse-$s$ series has zero radius. Its even Borel transform satisfies
$$
 \sum_{n\ge0}a_n(t)r^{2n}/(2n)!\ \sim\ 3d(t)(1-r^2)^{-5/2}\quad(r\uparrow1).
$$
This follows by comparison with the binomial series of exponent $5/2$. It is a real-axis singularity statement, with no continuation assumption.

## A uniform growing-order estimate

Set $N=\lfloor L/2\rfloor$ and $P_N=\sum_{n=0}^{N}a_n(T)s^{-2n}$. Then
$$
 |F-P_N|\le C(1+L)^6 e^{-L}.
 \tag{2}
$$
First freeze the transformed law at the stationary law of $T$. By the exact tail integral of #16303 the frozen value is
$$
 F_0=\tfrac{s^2}2\mathbb E\big[1-\sqrt{(1-X^2)_+}\big],\qquad X=2|q+Y|/s .
$$
The positive power coefficients of $1-\sqrt{1-v}$ sum to one. Keeping powers through $v^{N+1}$ gives exactly $P_N$ after averaging and scaling. For $X\le1$ the pointwise remainder is at most $X^{2N+4}$. For $X>1$ the absolute difference between one and the retained polynomial is bounded by the same power. Thus the error is at most $(s^2/2)(2/s)^k M_k(T)$ with $k=2N+4=L+O(1)$. Stirling and $k\log(k/s)-k=-s+O((\log L)^2/L)$ give (2) for this part.

To keep the full exponential scale in the freezing step, put $b=(s/2)\cos\theta$, $\xi=\operatorname{arctanh}u+b$ and $x=\tanh \xi$. In the phase integral of #16303 Eq. (10), $F$ is $s^2/4$ times the integral over $[0,\pi]$ of $|\cos\theta|$ times the expectation of
$B_b(\xi)=1+\operatorname{sgn}(b)\tanh(\xi-b)$.
Relative to sphere area $dx/2$ the transformed density has phase derivative bounded by $C(s/A)e^{2|b|}$ by (4) and its uniform two spatial derivatives. Between $\pi/2$ and the phase of interest the same bound applies since $|b|$ increases. Thus the density difference from reversal has that sup bound times $\pi$. Crucially,
$$
 \int B_b(\xi)\tfrac12\operatorname{sech}^2\xi\,d\xi
 \le C(1+|b|)e^{-2|b|}.
$$
For $b>0$ use $B_b\le 2\min(1,e^{2(\xi-b)})$ on the three intervals split at $0,b$, and reflect for the other sign. Multiplication cancels the growing exponential before integrating in phase. Replacing the reversal law by the stationary one uses the stated total variation bound and $0\le B_b\le2$. This proves $|F-F_0|\le C s^3(1+s)/A$, sufficient for (2).

## Tuning consequence

Maximize $1-2P_N/s^2$ on a fixed closed offset interval with the limiting optimum in its interior. Every such maximizer $\hat s$ satisfies, for fixed $0<\epsilon<1$,
$$
 |\hat s-s_A|=O_\epsilon(e^{-(1-\epsilon)L}),\qquad
 0\le J(s_A)-J(\hat s)=O_\epsilon(L^{-2}e^{-2(1-\epsilon)L}),
$$
where $s_A$ is the true global optimum. Indeed on a slightly larger interval every fixed derivative of $P_N$ is polynomially bounded in $L$. The signed stationary density derivatives relative to sphere area are bounded, giving the same upper bound $C_j(k+1)k!/2^k$ on absolute derivatives of the moments by the exponential tail convolution. The $T$ derivatives in $s$ are bounded there, and differentiating $s^{-2n}$ costs only fixed constants relatively when $2n\le L$. For even $k\le L+2$, $k!/s^k$ is bounded by its endpoint maximum by log convexity. The physical fixed derivatives are polynomially bounded by #16303. For the difference of scaled deficits $2L^2(F-P_N)/s^2$, estimate its derivative by a forward differentiation formula exact through degree $m-1$ with step $e^{-L/m}$. The errors are polynomial times $e^{-(1-1/m)L}$ by (2) and Taylor remainder. Take $m>1/\epsilon$. Localization and (2) first put both optima inside a small fixed neighborhood, where the physical scaled deficit has second derivative bounded above and below by positive constants. The derivative estimate, stationarity and Taylor give the claims.

This analysis neither certifies the prior numerical inputs anew nor gives a sharp lower bound for the true truncation error. Freezing and truncation errors might cancel.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
