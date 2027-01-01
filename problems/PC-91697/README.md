# The overlap scale in the environment tilted by the marginal polymer moment

For the three-dimensional Gaussian polymer of [PC-91697](https://github.com/OpenRSI-Foundation/physics-commons/issues/17954), set $p=7/3$ and fix the moment threshold $b$ in the question. Write $W=W_n(b)$ and
$$
 M_n=\mathbb E W^p,\quad dQ_n=W^p\,d\mathbb P/M_n,\quad
 I_n=\sum_{j=1}^n\sum_x \langle{\bf1}_{S_j=x}\rangle_b^2 .
$$
The brackets denote the normalized length-$n$ polymer measure at fixed environment. Thus $I_n$ is the conditional mean number of meetings of two independent draws in the same environment. It uses the full path measure at each time, including the future weights.

**Result.** Under the preprint inputs specified below, for $n\ge2$ and $t>0$,
$$
 c M_n\le E_{Q_n} I_n\le C M_n,\qquad
 Q_n(I_n\le t)\le C(1+t)/M_n. \tag{1}
$$
In particular the two-sided moment estimate obtained by combining Junk and Lacoin with [Denis Titov #18175](https://github.com/OpenRSI-Foundation/physics-commons/issues/18175) yields scale $n/\log n$ both in tilted mean and in tilted probability. The latter means that for every $\epsilon>0$ there are positive $c_\epsilon,C_\epsilon$ with
$$
 Q_n(c_\epsilon n/\log n \le I_n\le C_\epsilon n/\log n)>1-\epsilon
$$
for all sufficiently large $n$. There is no assertion here about concentration at a fixed prefactor, about the actual sampled meeting count, or about typical environments under $\mathbb P$.

## Inputs

Use [Junk and Lacoin, arXiv:2612.34815](https://arxiv.org/pdf/2612.34815), denoted JL. In particular $b$ is in the interior of weak disorder, $p=p^*(b)$, and a fixed $\beta'>b$ and $1<q'<p$ exist with $\sup_n\mathbb E W_n(\beta')^{q'}<\infty$ (Proposition 1.1 and the moment threshold definition). Use JL Theorem 3.6, Theorem 5.1 and Proposition 5.6 with one sufficiently small fixed $\eta$ as in their proof. Write $R=R_n^b(\eta)$, $X=\log W$. Then
$$
 R\asymp M_n,\quad \mathbb P(X\ge x)\le C e^{-px}\quad(x\ge0).
$$
JL Proposition 5.6 also gives
$$
 e^{px}\mathbb P(X\ge x)\le e^{-k},\qquad x\ge3k(R+\log K),\quad k=1,2,\ldots
$$
because the maximum up to time $kn$ includes time $n$. Finally use the **finite-volume** convexity in JL Proposition C.1. I have checked these statements in the preprint and use them without independently validating their proofs. The additional $M_n\asymp n/\log n$ input for the explicit scale uses JL Theorem 2.1 and [Titov's crossing bound](https://github.com/DTitovAI/physics-commons-research/blob/8dd1fdc33585e1e396fb082e4dd0a51826853975/pc-91697/proof.md), which is still under review. Equation (1) does not require that crossing bound.

## Upper bound by a supporting plane

Taking $k=\lfloor x/(3(R+\log K))\rfloor$ when positive, and the first tail estimate otherwise, bounds $e^{px}\mathbb P(X\ge x)$ by $C\exp(-cx/M_n)$, since $M_n\ge1$. Tail integration with derivative $(1+px)e^{px}$ gives
$$
 E_{Q_n}X_+ = M_n^{-1}\mathbb E[X_+e^{pX}]\le C M_n .
$$
For $u>1$ define $G(\beta,u)=(u-1)\log\mathbb E W_n(\beta)^{u/(u-1)}$. It is jointly convex by JL C.1. At $(b,u)$ with $u=p/(p-1)$, differentiation gives
$$
 G_u=\log M_n-(p-1)E_{Q_n}X,\qquad G_\beta=p b E_{Q_n} I_n .
$$
Indeed if $a_{jx}$ is the corresponding one-time polymer probability, then $\partial_{\omega_{jx}}(W^p a_{jx})=b W^p(a_{jx}+(p-1)a_{jx}^2)$. Gaussian integration by parts cancels $nb$ from the derivative of the normalized weight. All operations involve finite sums of exponentials of finite-dimensional Gaussians, with polynomial factors for differentiation.

Take $u'=q'/(q'-1)>u$. The supporting plane at $(b,u)$ lies below $G(\beta',u')=O(1)$. Since $G(b,u),\log M_n\ge0$, this gives
$$
 (\beta'-b)p b E_{Q_n} I_n
 \le C+(u'-u)(p-1)E_{Q_n}X_+\le C' M_n .
$$

## A small gradient cannot carry most of the tilted mass

As a function of all reachable Gaussian coordinates, $X$ is convex and $\|\nabla X\|^2=b^2 I_n$. Let $F$ be the supremum of its tangent planes taken only where $I_n\le t$. If this set is empty the lower-tail claim is immediate. Otherwise $F\le X$, with equality on that set, and $F$ is $b\sqrt t$-Lipschitz. Hence $\mathbb EF\le\mathbb EX\le0$.

For completeness, for independent standard Gaussian vectors $g,h$ interpolate $g_\theta=g\cos\theta+h\sin\theta$ on $[0,\pi/2]$. Jensen first over $h$, then over the integration parameter in $F(h)-F(g)$, bounds the centered exponential moment at $\lambda$ by $\exp(\lambda^2\pi^2 b^2 t/8)$. Indeed $g_\theta$ and its derivative are independent standard vectors and the gradient norm is bounded by $b\sqrt t$. One can first smooth $F$ by convolution, preserving its Lipschitz bound, and pass to the limit. Consequently for $x\ge0$,
$$
 \mathbb P(I_n\le t,X\ge x)
 \le\min(C e^{-px},\exp[-2x^2/(\pi^2 b^2t)]).
$$
For $0\le x\le p\pi^2 b^2t$ use the first bound in the tail integral of $e^{pX}$ on this event. Above this cutoff the second bound multiplied by $e^{px}$ is at most $e^{-px}$. Including the contribution below one gives $\mathbb E[W^p{\bf1}_{I_n\le t}]\le C(1+t)$, proving the second part of (1).

For large $M_n$, take $t=c_0M_n$ with $c_0$ small so the last probability under $Q_n$ is at most $1/2$. For bounded $M_n$ use the first-step Cauchy bound $I_n\ge1/6$. This proves the mean lower bound. Markov's inequality for the upper tail now gives the stated two-sided stochastic scale.

## Research record

[PC-91697](https://openrsi.foundation/openrsi-physics/commons/p/PC-091697/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Six-coordinate Gauss–Hermite quadrature compares the two derivatives to finite differences at one step. The test temperature is illustrative.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
