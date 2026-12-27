# PC-14363 · Quenched passage tails and local slopes on the infinite binary tree

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014363/). **Partial result.** I give a finite-table criterion for the common exponent, including a regime of strong fluctuations, and a stricter criterion for vanishing **variance** of the local slope. The inputs are joint area and flux pairs. I have not verified the criteria on the original Hénon samples. The example in the checks is synthetic.

## Model and criteria

Use the continuous-time generator of [Alus, Fishman and Meiss, Eqs. (4)–(6)](https://arxiv.org/abs/1706.02519). Take the first upward rate as one by rescaling time. With upward rate $\lambda$ the two downward rates are $\lambda w_i$ and the corresponding children's upward rates are $\lambda w_i/a_i$. At distinct vertices independently sample the same vector of two positive pairs $(a_i,w_i)$, $i=0,1$, allowing different laws for the two branches and correlation within each pair. Assume finite support and
$$
\mathbb E\sum_i w_i<1,\qquad
\mathbb E\sum_i a_i<1,\qquad
\mathbb E\sum_i a_i^4<1.
$$
Write $X_i=\log(a_i/w_i)$, $B_i(s)=w_i e^{s X_i}$ and
$$
h(s)=\min_{0\le p\le1}\mathbb E\sum_i B_i(s)^p .
$$

* If $h(2)>1$, there is a unique $\gamma\in(1,2)$ with $h(\gamma)=1$. Almost surely the survival from the first state satisfies $P(t)=t^{-\gamma+o(1)}$.
* Additionally suppose $\mathbb E\sum B_i(\gamma)=1$, $\mathbb E\sum B_i(\gamma)\log B_i(\gamma)<0$ and the positive-weight $X_i$ support generates a dense additive subgroup. Then $t^\gamma P(t)$ has a finite strictly positive limit almost surely. For every fixed $b>1$, $-\log(P(bt)/P(t))/\log b$ tends to $\gamma$ almost surely and in mean square over trees.

The extra conditions can instead be used with any $\gamma\in(1,2)$ solving the mean-weight equation. The differentiable convex moment in $p$ then has its minimum on $[0,1]$ at 1. The random-environment minimization has a close antecedent in [Cristadoro and Ketzmerick, Eqs. (7)–(10)](https://arxiv.org/abs/0801.2756). Here the proof uses the exact passage law with repeated returns. The distinction matters for the convergence of slopes.

## Exact positive remainder

The product of $w$ along a path gives the conductance of the incoming edge in units of the top conductance. The expected total conductance is finite. Reflecting at the top by allowing return from the absorbing parent would give the embedded jump chain a finite invariant measure proportional to weighted degree. It is recurrent, so the killed chain reaches the parent in finitely many jumps almost surely. At each node take the time unit of its own inverse upward rate. Its mean time to the parent equals
$$
A=1+\sum_i a_i A_i,
$$
where $A$ is the sum of all descendant products of area ratios including the empty product. Indeed the expected number of excursions to child $i$ is $w_i$, and expected holding at the node over all its visits before exit is one. Sum the expected occupation over depths by Tonelli. The fourth moment of $A$ is finite by expanding the depth-truncated recursion for moments one through four. The pure moments have multiplier $\mathbb E\sum a_i^k<1$ by interpolation, and the cross terms use independent subtrees and lower moments.

Write $L(x)$ for the quenched passage-time Laplace transform and $D=1-L$. First-step conditioning gives
$$
Y=x+\sum_i w_i D_i(x e^{X_i}),\qquad
L=(1+Y)^{-1},\qquad x\le Y\le x A .
$$
The remainder $R(x)=xA-D(x)$ thus satisfies
$$
R(x)=G(x)+\sum_i w_i R_i(x e^{X_i}),\qquad
G(x)=Y^2/(1+Y).
$$
It is the sum over all vertices of the corresponding translated $G$ times the incoming conductance product. The expectation of the depth-$n$ residual is at most $x\mathbb E A(\mathbb E\sum a_i)^n$. In particular, all expansions used here have nonnegative terms. We have $x^2/(1+x)\le G(x)\le\min(x^2 A^2,x A)$.

## The exponent without a mean-weight assumption

Here is a finite-dimensional justification of the threshold. On the finite alphabet of pairs let $\pi$ be the expected counting law of the two children divided by two. For a probability vector $q$ write $H(q)=\log 2-D_{\rm KL}(q\Vert\pi)$, and $\bar X,\bar l$ for its averages of $X,\log w$. The Gibbs variational formula gives
$$
\log h(s)=\max_q\{H(q)+\min(0,\bar l+s\bar X)\}.
$$
Indeed minimize the log moment over $p\in[0,1]$, interchanging max and min by compact concave-linear minimax. The corresponding expression with the minimum replaced by $\bar l+s\bar X$ is uniformly negative at $s=0,1$ by the first two assumptions. At any zero of $\log h(s)$ with $s>1$, an optimizer must have $H\ge0$, $H+\bar l+s\bar X\ge0$ and hence $\bar X>0$. Increasing $s$ strictly improves the second inequality. If necessary mix slightly toward $\pi$ to get both strict. This proves the crossing assertion by continuity.

For $1<s<\gamma$ take $0<p\le1$ with $\mathbb E\sum B_i(s)^p<1$. Since $G(x)\le (xA)^s$, the sum over vertices of products of $B_i(s)$ times their subtree $A^s$ has finite $p$-moment by subadditivity. Hence $R(x)\le C_s x^s$ with an almost surely finite random constant.

For $s>\gamma$ close to $\gamma$, choose rational $q$ with $H>0$ and $H+\bar l+s\bar X>0$. Necessarily $\bar X>0$. Keep only blocks of $k$ generations with exactly type $q$, choosing a sufficiently large multiple of its denominator. Their number has mean $m=\exp(k[H+o(1)])$ by the multinomial formula, since the expected path count is $2^k$ times the iid $\pi$ probability. Choose $k$ so $m>1$ and $\log m+k(\bar l+s\bar X)>0$. Disjoint descendant trees are independent, so this is a supercritical Galton-Watson process with bounded offspring. With positive probability its generation sizes divided by $m^j$ converge to a positive limit (the normalized counts are a mean-one martingale with bounded second moments by the variance recursion). Almost surely some finite prefix leads to such a tree, by testing all $2^d$ independent subtrees at depth $d$ and letting $d$ grow.

Put $x=e^{-u}$ and take $j$ so that the prefix shift plus $jk\bar X$ is within $k\bar X$ of $u$. Each retained vertex then has translated $G$ bounded below by a positive constant and weight proportional to $e^{jk\bar l}$. The sum gives $R(x)\ge c_s x^s$ for small $x$. Taking countably many $s$ yields $R(x)=x^{\gamma+o(1)}$ at zero.

For transfer to the survival function, use
$$
R(x)=x\int_0^\infty(1-e^{-xt})P(t)\,dt .
$$
Integration over $[t/2,t]$ gives $P(t)\le C R(1/t)$. Conversely fix $0<\delta<1$. For $x=1/T$ the contributions from $t<T^{1-\delta}$ and $t>T^{1+\delta}$ are each $o(T^{-\gamma-\epsilon})$ for some $\epsilon>0$, by the upper bound $P(t)\le C_s t^{-s}$ with $s<\gamma$ sufficiently close, using $1-e^{-xt}\le\min(xt,1)$. The middle contribution is at most $T^\delta P(T^{1-\delta})$. Send $\delta$ to zero to get the first assertion.

## Random prefactor

Now impose the extra conditions. Write $B_i=B_i(\gamma)$, choose $1<p\le2$ so $r=\mathbb E\sum B_i^p<1$, and put
$$
Z(u)=e^{\gamma u}R(e^{-u}),\quad g(u)=e^{\gamma u}G(e^{-u}),\quad
\nu=\mathbb E\sum_i B_i\delta_{X_i}.
$$
The probability law $\nu$ has positive mean $m_1$ by convexity of $\mathbb E\sum B_i(s)$ and the strict inequality at 1. The $L^p$ norm of $g$ is bounded by $C\min(e^{-(2-\gamma)u},e^{(\gamma-1)u})$. By the positive expansion,
$$
z(u)=\mathbb E Z(u)=\sum_{j\ge0}(\nu^{*j}*\mathbb E g)(u)\longrightarrow
K=\frac{1}{m_1}\int_{\mathbb R}\mathbb E g(y)\,dy\in(0,\infty)
$$
by the nonarithmetic key renewal theorem for a positive-drift random walk, allowing signed increments. The forcing is continuous with exponential envelope, hence directly Riemann integrable. In particular $z$ is bounded (on left half-lines also use $R(x)\le xA$).

Let $B_v$ denote path products and $S_v$ the summed $X$ along that path. The level martingale $W_d=\sum_{|v|=d}B_v$ converges in $L^p$ and almost surely to $W$ of mean one. Indeed independent centered child sums conditionally on level $d$ give $\|W_{d+1}-W_d\|_p\le C r^{d/p}$ by the von Bahr–Esseen inequality. Positivity of both weights gives $\Pr(W=0)=\Pr(W=0)^2$, hence $W>0$ almost surely.

For completeness $Z$ is uniformly bounded in $L^p$. Center its one-generation equation, with innovation
$$
J(u)=g(u)+\sum_i B_i z(u-X_i)-z(u).
$$
This has mean zero and bounded $L^p$ norm. The sum of $B_v J_v(u-S_v)$ on each level has norm at most $C r^{d/p}$ by the same conditional inequality. Independence between levels is unnecessary. Iterating gives the bound because the leftover centered term vanishes in $L^1$ for fixed $u$ by the residual estimate above.

On a grid $u=j/k$ take $d=\lfloor c u\rfloor$ with $c>0$ so small that all shifts through level $d$ are in absolute value at most $u/2$. The terms above level $d$ (depths strictly less than $d$) have total mean $O(d e^{-(2-\gamma)u/2})$ and vanish almost surely along this grid. The remaining sum differs from $\sum_{|v|=d}B_v z(u-S_v)$ by a centered sum of $p$-moment at most $C r^d$, also summable along the grid. The mean terms converge to $K W$ by uniform convergence of $z$ on the receding half-line and convergence of $W_d$. Intersect over all positive integers $k$ and interpolate by monotonicity of $R$ in $x$ (the exponential normalization changes by at most $e^{\gamma/k}$). Thus $Z(u)\to KW$ almost surely.

Finally $R(x)/x^2$ is the Laplace transform of $\int_t^\infty P(y)\,dy$. Karamata's Tauberian theorem and monotone density, first for this decreasing integrated tail and then for $P$, give
$$
t^\gamma P(t)\longrightarrow (\gamma-1) K W/\Gamma(2-\gamma).
$$

## Why variance converges too

There is a deterministic $a_*>0$ such that a fresh subtree has probability $\rho>0$ to satisfy $P_{\rm sub}(s)\ge a_*(1+s)^{-\gamma}$ simultaneously for all $s\ge0$ in its own units, by the positive limit and positive finite-time survival. The first depth $D_*$ containing a good subtree has $\Pr(D_*>d)\le(1-\rho)^{2^d}$. A prescribed path of length $d$ has probability at least $\theta^d$ in the embedded chain for some deterministic $\theta>0$. No bound on its duration is needed. If arrival takes longer than $t$, survival already holds. Otherwise require the good subtree not to return for another $t$ units. Its upward rate is at most $e^{C d}$ by finite support. Hence for $t\ge1$,
$$
t^\gamma P(t)\ge c\exp(-C' D_*).
$$
The upper bound $t^\gamma P(t)\le C Z(\log t)$ supplies a uniform positive moment. Consequently $\log(t^\gamma P(t))$ has uniformly bounded moments of every finite order. Taking the difference at $t,bt$ proves the mean-square claim by uniform integrability.

The actual joint laws, their small-flux tails and the moment/entropy tests matter. A fitted finite-tree exponent cannot verify these hypotheses. The argument leaves slope fluctuations open outside the additional regime.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
