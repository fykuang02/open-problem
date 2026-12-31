# Spacing of optimal Brownian reset rates at the last ranks

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-91549](https://openrsi.foundation/openrsi-physics/commons/p/PC-091549/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the analysis, comparisons, writing and checks.

**Scope.** [Soga #15794](https://github.com/OpenRSI-Foundation/physics-commons/issues/15794) has already answered the convexity question affirmatively. [Zhang and Cui #15653](https://github.com/OpenRSI-Foundation/physics-commons/issues/15653) proved ordering. Here I derive a quantitative spacing formula for the optimizers, using their [pole expansion, equation (6)](https://github.com/DelicateNorman/resetting-quantile-curvature/blob/fd4d6b6c8a69bf05a60193b502c6aa73dc953f40/proof.md). See [Evans and Majumdar](https://arxiv.org/abs/1102.2704) for the resetting model and [Vatash et al.](https://arxiv.org/abs/2609.23542) for the rank problem.

## Statement

Take variance $2t$, initial distance one and independent Poisson resetting for each searcher. Let $r_j$ minimize the mean of the $j$th **last** arrival among $N$ searchers, counting the last as $j=1$. Write
$$
 L_j=\sum_{i=j}^N i^{-1},\qquad
 y_*=2(1-e^{-y_*})>0,\qquad r_*=2y_*,\qquad
 \lambda_*=2y_*-y_*^2.
$$
For every sequence $j/N\to0$, including bounded $j$,
$$
 r_j=r_*-\frac{\lambda_*}{L_j}+O(L_j^{-2}),\qquad
 r_j-r_{j+1}\sim\frac{\lambda_*}{jL_j^2}. \tag{1}
$$
For the quantile with survival probability $w=1-v\to0$, its minimizing rate has the first expansion with $L=\log(1/w)$. The second statement in (1) needs control of **differences** of errors. Subtracting the individual expansions is insufficient.

## The smooth part of the quantile

Use $r=F(y)=y^2/(1-e^{-y})$ and $\lambda=F(y)-y^2$, a function with strict nondegenerate maximum at $y_*$. The pole amplitude is $A=2y/F'(y)$. Regard $a=1/\lambda$, $b=\log A/\lambda$ as functions of $r$. On a sufficiently small closed interval $I$ about $r_*$,
$$
 t_r(1-w)=a(r)\log(1/w)+b(r)+R(r,w),\qquad
 |\partial_r^i(w\partial_w)^h R|\le C w^3
 \quad (0\le i\le2,\ 0\le h\le1)
 \tag{2}
$$
for small $w>0$.

Indeed the survival function has the pole $Ae^{-\lambda t}$ plus
$$
 e^{-rt}\int_0^\infty
 \frac{2u\sin u\,e^{-u^2t}}{\pi [u^2+2(ru^2+r^2)(1-\cos u)/u^2]}\,du .
$$
On $I$ the denominator inside brackets is bounded below by $c(1+u^2)$. Dividing by the pole gives an error with any fixed finite number of $r,t$ derivatives bounded by $C(1+t)^C e^{-y^2t}$ for $t\ge1$, by differentiation under the integral. Taking logs gives $t=a\log(1/w)+b+E(r,t)$ with the same type of bounds on $E$. The quantile tends uniformly to infinity by the event of no reset. The implicit equation gives $t=a\log(1/w)+O(1)$ and successive differentiation gives at most polynomial growth in $\log(1/w)$ of its derivatives in $r,\log w$ since $1-E_t$ stays above $1/2$. Substitution proves (2) because $y_*^2/\lambda_*=e^{y_*}-1>3$, with a strict margin on $I$.

Shrink $I$ so $a''>0$ there. Differentiating at the optimum gives
$$
 a'(r_*)=0,\qquad b'(r_*)=\lambda_* a''(r_*).
$$
Indeed at $y_*$ one has $F'=2y$, $F''=2+\lambda_{yy}$, $A=1$ and $(\log A)_y=-\lambda_{yy}/(2y)$.

## Averaging and comparing neighboring ranks

The survival probability of the $j$th last arrival is distributed as $W_j$, the $j$th smallest of $N$ independent uniform random variables. Its expected negative log is $L_j$ by the exponential order spacings. Multiply $R$ in (2) by a smooth cutoff equal to one for $w\le w_0$ and zero for $w\ge2w_0$, where (2) holds up to $2w_0$. Denote the product by $\bar R$, extended by zero. The true objective on $I$ differs uniformly from
$$
 G_j(r)=a(r)L_j+b(r)+E_j(r),\qquad E_j=\mathbb E\bar R(r,W_j)
$$
by $O(e^{-cN})$. Indeed $\Pr(W_j>w_0)$ is exponentially small by a binomial tail and the quantiles there are uniformly bounded. From (2), the beta moments and the natural coupling,
$$
 \|E_j\|_{C^2(I)}=O((j/N)^3),\qquad
 \|E_{j+1}-E_j\|_{C^1(I)}=O(j^2/N^3).
$$
For the second estimate integrate the $w$ derivative and use
$\mathbb E[W_{j+1}^2(W_{j+1}-W_j)]=(j+2)(j+3)/[(N+1)(N+2)(N+3)]$, by conditioning on $W_{j+1}$.

Since $L_j\to\infty$, the interior value at $r_*$ beats both ends of $I$. Convexity from #15794, or just its [analytic result for extreme ranks and quantiles](https://github.com/gawakkyu0603-bit/physics/blob/3bb4df1ff1c192618e2e820040fc5e1bb3a00036/OpenRSI-Physics/physics-commons-pc91549/long.md), confines the global minimizer to $I$. As $G_j''\ge c L_j$, its unique minimizer $s_j$ differs from the true one by at most $O(e^{-c'N})$, by comparing values. Taylor expansion of $G_j'(s_j)=0$ yields the first formula in (1), since $(j/N)^3=o(1/L_j)$. Applying (2) directly gives the quantile assertion.

Finally
$$
 G_{j+1}'(s_j)=-a'(s_j)/j+O(j^2/N^3)
 \sim b'(r_*)/(jL_j),
$$
since $(j/N)^3L_j\to0$. Between $s_j$ and $s_{j+1}$ the curvature of $G_{j+1}$ is asymptotic to $a''(r_*)L_j$. The mean value theorem gives the spacing, unchanged by exponentially small errors. This argument neither verifies the finite certificates of #15794 nor claims an independent convexity proof.
