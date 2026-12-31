# Straightening of every first-arrival ancestry in the dilute planar frog model

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91629](https://openrsi.foundation/openrsi-physics/commons/p/PC-091629/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

[PC-91629's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15875) asks about endpoint speeds. Here is a path consequence, using the [uniform speed expansion of #16073](https://github.com/OpenRSI-Foundation/physics-commons/issues/16073) only for the final density dependence. It holds simultaneously for every choice of parents at ties.

An ancestry to $x$ traces the successive frogs responsible for its first visit, switching to a newly awakened frog at its birth site and time. Interpolate linearly between rounds. Set $R=|x|_2$, $u=x/R$, $t=T_r(x)$, and $Y(s)=X(st)/R$ for this ancestry $X$. Use
$$
M=\max_{|v|_2=1}\mu_r(v),\quad m=\min_{|v|_2=1}\mu_r(v),\quad D=M/m.
$$
For each fixed $r$, almost surely, uniformly in the endpoint and ancestry as $R\to\infty$,
$$
 |Y(s)-su|_2^2\le (D^2-1)s(1-s)+o_r(1),\qquad 0\le s\le1. \tag{1}
$$
In fact every subsequential uniform path limit $y$ with endpoint $v$ satisfies
$$
 \int_0^1|y'(s)-v|_2^2\,ds\le \mu_r(v)^2/m^2-1 .
$$
Using [#16073, main estimate](https://github.com/gitchw/physics-commons-contributions/blob/48b19d322149f1d8e27d2e43218204d155d3dccc/pc91629/proof.md), $D=1+O(\log W/W^3)$, $W=\log\log(1/r)$. The long-distance limsup of the largest normalized deviation in (1) is therefore $O(\sqrt{\log W}/W^{3/2})$ as $r\downarrow0$. The time and density limits are ordered. No claim is made for a simultaneous regime.

## Uniform lower bound from occupied sources

Start in the stationary product environment with a Bernoulli occupancy and an independent walk stack at each site. Finally condition on occupancy at zero, a positive-probability event giving exactly the specified model. Let $T(z,w)$ start from an occupied $z$ alone, using the same environment of walk stacks measured by age. The triangle inequality through an occupied intermediate site follows by concatenating first-hit routes. Earlier activation can only advance the times each site on its stack is visited for the first time. Equivalently take the infimum of sums of stack hitting times over occupied intermediate sites.

Use the [fixed-density shape theorem as stated by Fukushima and Kubota, (1.5)](https://arxiv.org/pdf/2602.07763). By translation and countability, each occupied $z$ satisfies
$T(z,w)/\mu_r(w-z)\to1$ uniformly as $|w-z|_2\to\infty$. For fixed $\epsilon>0$, there is a deterministic finite $A$ such that a positive fraction in probability of sites are occupied and satisfy
$$
 |T(z,w)-\mu_r(w-z)|\le\epsilon |w-z|_2+A\quad\text{for all }w.
$$
Indeed the necessary additive constant is almost surely finite given occupancy, by the shape theorem and eventual visits to each of the remaining finitely many sites.

For fixed $C<\infty$ the ergodic theorem for the product shift makes these good sources an $\epsilon N$-net of the box $[-CN,CN]^2$ eventually almost surely. To see this, partition the rescaled box into finitely many rational subrectangles of positive area and diameter below $\epsilon$, enlarging $C$ to an integer. Each dilated rectangle has the positive limiting density by the rectangular ergodic theorem and inclusion-exclusion from the axes. This argument uses no independence between the good-site indicators.

For any occupied $z$ and arbitrary $w$ in the box take a good $z'$ within $\epsilon N$. Then
$$
 T(z,w)\ge T(z',w)-T(z',z)\ge\mu_r(w-z)-2M\epsilon N
 -\epsilon(|w-z'|_2+|z-z'|_2)-2A.
$$
Passing through a countable sequence $\epsilon\downarrow0$ gives a uniform lower bound $\mu_r(w-z)-o_r(N)$ for every such pair. The source may depend on the environment.

## From sites to paths

For fixed $r$, $t=\mu_r(x)+o_r(R)\le (M+1)R$ eventually. All ancestry sites lie in a box of side $O_r(R)$. Over every stack starting in this box every displacement between ages up to $(M+1)R$ is $o_r(R)$ uniformly. Indeed at integer scales $N=\lceil R\rceil$ a union bound over $O_r(N^4)$ choices of site and ages times the bounded-step exponential tail for displacement above $\epsilon N$ is summable. Apply Borel–Cantelli and rational $\epsilon$.

For any two rounds along an ancestry, if there is no switch between them, the displacement is thus negligible. Otherwise advance the first time to the next switch, losing only $o_r(R)$ in displacement. From this occupied switch site the remaining path is a valid route to the second location, so its duration dominates the previously proved uniform lower bound. Interpolation adds bounded errors. For all $s\le q$ we obtain
$$
 \mu_r(Y(q)-Y(s))\le (q-s)\mu_r(u)+o_r(1).
$$
In particular the Euclidean distance is at most $D(q-s)+o_r(1)$. Apply this from the two endpoints and expand
$|Y(s)-su|^2=(1-s)|Y(s)|^2+s|Y(s)-u|^2-s(1-s)$
to obtain (1). In a uniform limit, the sharper secant bound gives a Lipschitz path with $|y'|\le\mu_r(v)/m$ almost everywhere. Integrate the squared deviation using $\int y'=v$. Such subsequences exist since even the original normalized paths have bounded speed at fixed density. This argument does not suppose strict convexity or uniqueness of geodesics.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The finite checks supplement the argument and do not verify the general theorem or external inputs.
