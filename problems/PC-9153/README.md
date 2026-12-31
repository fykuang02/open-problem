# Entropy breakdown and dimensional scaling in logarithmic transport

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-9153](https://openrsi.foundation/openrsi-physics/commons/p/PC-009153/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the derivation, source comparison, drafting and checks. This is a research note for review.

Let $\mu$ be a planar probability measure with finite logarithmic moment $M=\int\log(2+|x|)\,d\mu$ and finite logarithmic energy $I$. Define $F_N$ by minimizing the expected **ordered** pair sum with marginals $\mu$, and put
$$ c_N=\frac{F_N-N^2 I}{N}+\frac12\log N . $$
All logarithms are natural unless a base is indicated. Write $\mu=\rho\,dx+\mu_s$. The following statements use no lattice optimality input.

1. The sequence $c_N$ is bounded above and below if $\mu_s=0$ and $\int\rho\log_+\rho<\infty$. In **every other case** $c_N\to-\infty$.
2. Suppose for some $0<\alpha\le2$ the support is compact and can be covered by at most $Cr^{-\alpha}$ balls of radius $r$ for $0<r\le1$, and $\mu(B(x,r))\le C r^\alpha$ for all $x,r$ in that range. Then
$$ F_N=N^2 I-\alpha^{-1}N\log N+O(N). $$
In particular a singular regular set of smaller dimension changes the logarithmic coefficient itself. A singular measure of full dimension is covered by statement 1 without a rate.

[The accepted submission #7326](https://github.com/OpenRSI-Foundation/physics-commons/issues/7326) gives the finite-entropy upper asymptotic and a matching lower asymptotic conditional on a Gaussian optimality theorem. Its [proof §§3–4, 6–8](https://github.com/DTitovAI/physics-commons-research/blob/28a2d59c97a5be2495e8b6ff0d339575bd0b5b5d/pc-9153-log-transport/proof.md) motivates both tools below. Here rounding is run **from arbitrarily fine scales upward**, so the retained integer masses detect the singular part. This addresses the domain of a finite correction. It leaves the original finite-entropy constant dependent on the earlier analysis. See [Cotar and Petrache](https://arxiv.org/abs/1707.07664) and [Lauritsen](https://arxiv.org/abs/2103.07975) for background.

## A finite inequality at every grid depth

Let $\mathcal Q_j$ be the standard half-open dyadic squares of side $2^{-j}$ and set
$$ A_j=\frac1N\sum_{Q\in\mathcal Q_j}\lfloor N\mu(Q)\rfloor . $$
For every integer $J\ge1$,
$$ \frac{F_N-N^2I}{N}\le \log\sqrt2+2M-(\log 2)\sum_{j=1}^{J} A_j . \tag{1} $$

Start from intensity $N\mu$. In each depth-$J$ square take the integer part of its mass as a proportional submeasure and leave the remainder there. Proceed upwards through level zero, applying the same rule to each union of four remainders. The total count selected in the descendants of a cell, including the cell itself, equals its original floored mass by induction. The final combined remainder over all unit squares has integer mass. Use one further block for it. Each nonempty block of integer mass $k$ is sampled by $k$ independent points according to its normalized measure, independently across blocks. A final uniform permutation gives the exact marginals.

All cross terms cancel in the indirect energy. Within a block of normalized law $\nu$ its contribution equals $k\iint\log|x-y|\,d\nu(x)d\nu(y)$, finite by domination for fixed $N$. The contribution per point in level $j$ is bounded by $\log\sqrt2-j\log 2$. The final unrestricted block contributes at most $2NM$ by the log moment. Summing the depth discounts by layers gives (1). The assumptions ensure finite absolute log integrals, and in particular exclude atoms.

## Why the threshold detects singular mass

Set $m=\lfloor\log_4 N\rfloor$. For $1\le j\le m$ put $k=m-j$. In a disk of radius $2^{k/2}$ at most $C4^j2^k$ squares meet the disk. Losing less than one point per such square gives
$$
 1-A_j\le C2^{-k}+\mu\{|x|>2^{k/2}\}.
$$
Thus $\sum_{j=1}^m(1-A_j)\le C(1+M)$ by summing tails. Taking $J=m+K$ in (1), with $K\ge1$ fixed, gives
$$ c_N\le C(1+M)-(\log 2)\sum_{k=1}^K A_{m+k}. \tag{2} $$

For fixed $k$ let $j=m+k$ and $d_j(x)=4^j\mu(Q_j(x))$. Since $N\ge4^m$,
$$
 A_j\ge\int(1-4^k/d_j(x))_+\,d\mu(x).
$$
Use value zero where the denominator vanishes. The dyadic differentiation theorem gives $d_j\to\rho$ at Lebesgue-almost every point and $d_j\to\infty$ at $\mu_s$-almost every point. To see both statements on each unit square, differentiate $\mu$ and area with respect to their finite sum by dyadic conditional expectations. Their ratio converges to the ratio of Radon–Nikodym derivatives, with zero area derivative and positive measure derivative on the singular component. Hence by Fatou,
$$ \liminf_N A_{m+k}\ge \mu_s(\mathbb R^2)+\int(\rho-4^k)_+\,dx . $$
If the singular mass is positive, (2) tends to arbitrarily negative upper bounds as $K$ increases. If the entropy is infinite the same holds, since each $k$ with $4^k\le\rho/2$ contributes at least $\rho/2$ pointwise. This proves divergence and also gives a uniform upper bound in the finite case.

## Lower estimates and dimensional matching

At any scaling $a>0$ define
$$
 D(t)=\frac1N\mathbb E\sum_{i\ne j}e^{-ta^2|x_i-x_j|^2}
 -N\iint e^{-ta^2|x-y|^2}\,d\mu(x)d\mu(y).
$$
For a finite-cost plan the indirect cost per particle plus $\log a$ is $\frac12\int_0^\infty(D(t)+e^{-t})dt/t$, by the scalar logarithm integral applied separately to each pair and the background. Integrability follows from absolute log moments of each term. Gaussian positivity applied to the counting measure minus its expectation yields $D\ge-1$, sufficient below $t=1$.

In the absolutely continuous finite-entropy case set $a=\sqrt N$. For $t\ge1$, [#7326 §4](https://github.com/DTitovAI/physics-commons-research/blob/28a2d59c97a5be2495e8b6ff0d339575bd0b5b5d/pc-9153-log-transport/proof.md) gives the elementary bound
$$ D(t)\ge-\pi t^{-3/4}-t^{-1/8}-\int_{\rho>t^{1/8}}\rho . $$
It uses only variance positivity and the diagonal term. The integral of the last loss against $dt/t$ equals $8\int\rho\log_+\rho$. This proves boundedness below, with no assertion about the sharp constant.

Under the assumptions of statement 2 take $a=N^{1/\alpha}$. Extend the ball bound to all radii by increasing $C$. Layer integration yields
$$
 N\int e^{-ta^2|x-y|^2}d\mu(y)\le CN(ta^2)^{-\alpha/2}\Gamma(1+\alpha/2).
$$
Discarding the nonnegative pair term thus costs $O(t^{-\alpha/2})$, integrable at infinity against $dt/t$. For the reverse direction the covering bound implies at most $C'2^{j\alpha}$ occupied grid squares. In (1) take $J=\lfloor(\log_2 N)/\alpha\rfloor$, losing at most $C'N^{-1}\sum_{j\le J}2^{j\alpha}=O(1)$ in the sum of the $A_j$. These two bounds prove statement 2.

The check uses exact arithmetic for nested rounding, the layer identity and the depth growth of a uniform segment. It does not simulate an optimal plan.
