# Spatial localization of the survival spectrum in critical Derrida–Retaux trees

Feng-Yuan Kuang (Huazhong University of Science and Technology)

AI assistance by OpenAI GPT-6 via Codex

Partial result for [PC-90217](https://openrsi.foundation/openrsi-physics/commons/p/PC-090217/). The original proposal and single-copy notes are by Xinglang Zhang and Zhiqing Cui. The crossover proof in #2294 is by Bo Chen. Related discussions include [#2071](https://github.com/OpenRSI-Foundation/physics-commons/issues/2071), [#2294](https://github.com/OpenRSI-Foundation/physics-commons/issues/2294).

Use the [#2071 model](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/1660232fb00ecf60ff0440f4e38b41d6294800f8/resample/statement.md) with binary merge $(x+y-1)^+$ with iid nonnegative integer leaves satisfying $\mathbb E[(X_0-1)2^{X_0}]=0$ and $2^k\Pr(X_0=k)\sim c k^{-2-b}$, $c>0$, $0<b\le2$. Write $X_j$ for an energy at height $j$, $q_j=\Pr(X_j>0)$ and $P_j=\prod_{i<j}\mathbb E2^{X_i}$. The [proposal notes](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/1660232fb00ecf60ff0440f4e38b41d6294800f8/resample/README.md) already analyze single-copy and path statistics. This extends the homogeneous result in [#2294, proof](https://github.com/bochencs/pc90217-derrida-retaux-resampling-crossover/blob/ab5a842698f7d7a1a56f9a8c1f87859109c5c98f/PROOF.md), taken here as an input.

## A depth law

Expand the root indicator $F$ in the product-space orthogonal decomposition indexed by leaf subsets. This applies the mean or identity minus the mean independently in each coordinate, taking the latter precisely on the subset. Draw a nonempty subset $S$ with probabilities given by squared component norms divided by $\operatorname{Var} F$. Let $D$ be its longest common address prefix, with $D=n$ for singletons.

Then $D/n$ converges in law on $[0,1]$ with continuous tail
$$
H(\theta)=u(1-\theta,\theta)/u(1,0),\qquad 0\le\theta<1,\qquad H(1)=0.
$$
Here $u$ is the marginal profile in #2294. At $b=2$ this gives $(1-\theta)^{-2}\exp[-2\theta/(1-\theta)]$.

Specifically, we import (7) and §4.5 of that proof. For $w_j(k)=2^k\Pr(X_j=k)$, $k\ge1$, they give
$$
 w_j(k)\le C(j+1)^a/(j+k)^{2+a},\quad a>0,\qquad n^2q_n\to u(1,0)=b(b+2)/2.
$$
Also $P_{\lfloor nt\rfloor}/P_n\to t^b$, and $n^2 w_j(k)\to u(t,x)$ for $j/n\to t>0,\ (k-1)/n\to x\ge0$, with $u$ continuous. These bounds already give $H(\theta)\le C'(1-\theta)^a$.

Take integers $d$ with $d/n\to\theta<1$ and $h=n-d$. Pick one depth-$d$ subtree and let $g(x)$ denote survival probability starting from its top value $x$, averaging the other inputs. Conditional expectation on the subtree retains exactly its internal spectral components, so
$$
 \Pr(D\ge d)=2^d\operatorname{Var}(g(X_h))/[q_n(1-q_n)].
$$
The siblings along the path have independent laws $Y_j\sim X_j$, $h\le j<n$. With $T=\sum Y_j$, the final energy is the maximum of $x+T-d$, zero, and suffix sums of increments $Y_j-1$ independent of $x$. Hence $g(0)\le\sum q_j=O_\theta(1/n)$, $g(x)=1$ for $x>d$, and for $1\le x\le d$,
$$
0\le g(x)-g(0)\le\Pr(T\ge d+1-x)\le C_\theta 2^{x-d}/n.
$$
Indeed for $r>0$ the tilted mass $2^r\Pr(T=r)$ is at most $(P_n/P_h)\sum_{j=h}^{n-1}\sup_{k\ge1}w_j(k)=O_\theta(1/n)$ by marking a positive summand and summing over all others. Summing geometric weights proves the display.

Write $\Delta=g(X_h)-g(0)$. The range $1\le X_h\le d$ contributes at most
$C_\theta n^{-4}2^{-2d}\sum_{x=1}^d 2^x=O_\theta(n^{-4}2^{-d})$ to its second moment. The squared first moment is at most $q_h\mathbb E\Delta^2$. Finally
$$
 n^2 2^d\Pr(X_h>d)=\sum_{r\ge1}2^{-r} n^2w_h(d+r)\to u(1-\theta,\theta)
$$
by domination. This proves the tail formula including $d=o(n)$.

## Arbitrary noise on shallow subtrees

For each depth-$d$ block $B$, independently keep each of its leaves with probability $\exp(-s_B/P_n)$ and otherwise resample. Write $C_n(s)$ for homogeneous normalized survival covariance. For $d=o(n)$ the new normalized covariance satisfies
$$
 C_n^{\rm block}=2^{-d}\sum_B C(s_B)+o(1)
$$
uniformly over $s_B\in[0,\infty]$, where $C$ is the limit in #2294. Indeed, the resampling operator multiplies each component by the product of its keep probabilities. Pick a uniform leaf of $S$. Conditional on $|S|$ its block is uniform by symmetry. Replacing the product by the chosen block's keep probability raised to $|S|$ changes expectation by at most $\Pr(D<d)$, since they coincide otherwise. Its new expectation is the average of $C_n(s_B)$. Monotonicity in $s$ and the continuous limit with $C(\infty)=0$ in #2294 give uniform convergence by a finite grid on the compactified interval. The depth law removes the remaining error.

## Reproduction

Run `python -B -X utf8 check.py` here with the standard library. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). The finite checks do not certify the asymptotic claims.
