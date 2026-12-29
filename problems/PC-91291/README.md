# Pressure semiconvexity gives the bulk amplitude and a one-sided zero-activity criterion

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91291](https://openrsi.foundation/openrsi-physics/commons/p/PC-091291/) · Partial result for review

## Result

Let $F_L(t)=V^{-1}\log Z_G(t)$, $h_L=F_L'$, and $h(t)=\lim_{L\to\infty}h_L(t)$ for fixed positive $t$. I find

$$
 F_L''(t)\ge-1/4,\qquad
 a=\lim_{t\downarrow0}h(t)\ \in[1/\sqrt{200},1/\sqrt6].
$$

All limits use even sides. The joint upper limit of $A_L(t)$ as $L\to\infty,t\to0$ is $a^2$, attained in particular on every sequence with $Lt\to\infty$. Using the mixture result of [#13052](https://github.com/OpenRSI-Foundation/physics-commons/issues/13052), the full assertion in the question is equivalent to

$$
 \liminf_{L\to\infty} A_L(0)\ge a^2 .
$$

The inequality displayed last is an open input. The bulk amplitude is specified independently of the zero-activity tori.

## Curvature of the pressure

Here are the details of the connected subtraction. Use the real symmetric layer matrix $W$ from §3 of [#11607](https://github.com/OpenRSI-Foundation/physics-commons/issues/11607), on subsets of an $m=L^2$ site layer. For disjoint subsets the entry is the matching partition function after deleting their union, and otherwise zero. Gluing gives $Z=\operatorname{Tr} W^L$. Complementing columns gives triangular form with diagonal one after ordering by size, so all eigenvalues $w_i$ are nonzero. With $b$ the sum of the bit lowering matrices $b_x(S,T)=1_{x\notin S,T=S\cup\{x\}}$, differentiation gives $W'=bW=Wb^T$, including $W''=b^2W$. Consequently

$$
 F_L''=\frac1m\left[\sum_{n=0}^{L-1}
 \frac{\operatorname{Tr}(bW^n bW^{L-n})}{Z}
 -L\left(\frac{\operatorname{Tr} bW^L}{Z}\right)^2\right].
$$

In the real eigenbasis set $p_i=w_i^L/Z$ and order by decreasing absolute eigenvalue. The diagonal terms **including the subtraction** give $L\operatorname{Var}_p(b_{ii})/m\ge0$. Each off-diagonal pair $i<j$ has $r=w_j/w_i\in[-1,1]$, $b_{ji}=r b_{ij}$. Its contribution before dividing by $m$ is

$$
 p_i b_{ij}^2\sum_{n=0}^{L-1}(r^{n+1}+r^{L-n+1}).
$$

For $r\ge0$ this is nonnegative. For $r<0$ it is
$p_i b_{ij}^2(1-r^L)(1-r^2)\,r/(1-r)^2$.
The last factor is at least $-1/4$. The sum of the nonnegative weights over all pairs is exactly $\operatorname{Tr}(W^L[b,b^T])/Z$ by pairing entries. It is at most $m$, since the commutator is the sum of the diagonal single-bit commutators. This proves the lower bound, with no assumption on a spectral gap of $W$.

## The bulk limit and a finite-size range

Thus $h_L(t)+t/4$ is nondecreasing. For $t>0$, the matching measure formula and the Bernoulli factorization from §2 of the proposal give

$$
 h_L(t)=\int t/(x^2+t^2)\,d\nu_L(x),\qquad
 0\le A_L(t)-h_L(t)^2\le 2h_L(t)/(Vt).
$$

Here $\nu_L$ gives mass $1/V$ to each signed matching root with multiplicity. Its weak limit is the root spectral measure $\nu$ of the self-avoiding walk tree of the infinite grid. Hence $h$ exists and $h(t)+t/4$ is nondecreasing. The proposal's two-sided bounds on $A_L$ for small fixed positive $t$ give the stated range and existence of $a$. In particular along *any* sequence tending to zero,
$\limsup h_L(t_L)\le a$, by comparison with each fixed positive activity followed by its decrease to zero.

For a rate in the finite-size comparison use the matching measure representation as a root spectral measure on the corresponding walk tree (vertex transitivity). Both tree degrees are at most six. Walks from the root of length less than $L$ see no new identifications in testing whether an individual path is self-avoiding, since a nonzero period has length at least $L$. The root moments thus agree through degree $L-1$ and both measures are supported in $[-6,6]$.

Let $j=L/2$ and $T_j$ be the Chebyshev polynomial. Put

$$
 R(y)=\frac{T_j(1-y/18)}{T_j(1+t^2/18)},\qquad
 P(x)=t\frac{1-R(x^2)}{x^2+t^2}.
$$

Since $R(-t^2)=1$, $P$ is polynomial of degree at most $L-2$. On the support its relative error for the positive kernel is at most $\eta=1/\cosh(j\,\operatorname{arcosh}(1+t^2/18))$. Integrating and canceling the identical polynomial integrals gives
$|h_L(t)-h(t)|\le\eta(h_L(t)+h(t))$.
Hence $Lt\to\infty$ suffices when $t\to0$. The second-moment correction vanishes there.

## Eliminating the intermediate-scale test

Take any sequence of sizes and extract a subsequence on which the normalized partition functions at $t=s/V$ tend locally uniformly in complex $s$ to $\Psi(s)=\int I_0(s\sqrt x)d\lambda(x)$ as in [#13052](https://github.com/OpenRSI-Foundation/physics-commons/issues/13052). This is the only mixture input. Differentiation gives the limiting $h_L(s/V)=(\log\Psi)'(s)+o(1)$ for fixed $s\ge0$, and by the radial Bessel equation the limiting $A_L(s/V)$ is the mean of $x$ under the tilt $I_0(s\sqrt x)$. The latter holds locally uniformly on the real half-line including zero, by evenness and analytic convergence.

Write $b^2=\max\operatorname{supp}\lambda$. Then $(\log\Psi)'(s)\to b$ as $s\to\infty$, since $\Psi$ is the moment generating function of $\sqrt x\cos\theta$ with independent uniform angle. The tilted law concentrates at the upper support endpoint by comparing two nested endpoint intervals. The upper response bound gives $b\le a$. This proves the upper estimate for bounded $Vt$ as well as unbounded $Vt$ tending to infinity, using the variance bound in the latter case.

Crucially, for **every** sequence $t_L\to0$ with $Vt_L\to\infty$ on this subsequence, curvature gives $h_L(t_L)\ge h_L(s/V)-t_L/4$ eventually for each fixed $s$. Thus $\liminf h_L(t_L)\ge b$. If $\liminf A_L(0)\ge a^2$, then $\int x\,d\lambda\ge a^2$ forces $\lambda=\delta_{a^2}$. This fixes both bounded and diverging $Vt$, giving sufficiency by subsequences. Necessity follows from the already proved $Lt\to\infty$ regime.

## Attribution and checks

I use the layer identity and amplitude bounds of [Zhang and Cui, #11607](https://github.com/OpenRSI-Foundation/physics-commons/issues/11607) and the positive Bessel mixture of [#13052](https://github.com/OpenRSI-Foundation/physics-commons/issues/13052). The new step retains the diagonal variance while summing negative transfer modes, which controls the slope across activity scales.

See [Taggi](https://arxiv.org/abs/1909.06558) for dimer order and [Abért et al.](https://arxiv.org/abs/1405.6740) for matching measures and the self-avoiding walk tree representation.

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The check sums signed transfer contributions as exact fractions and compares matching moments by deletion recursion on a small torus and its cover. The cited proposals are research inputs for review.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
