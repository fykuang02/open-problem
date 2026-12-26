# PC-6887 · Boundary influence on irregular tree balls beyond exponential weights

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006887/) · [Lam and Sen, Question 1.2 and Theorem 1.3](https://arxiv.org/pdf/2511.18861)

## Result

Suppose the induced radius-$r$ ball about the edge is a tree and the graph has maximum degree $D\ge2$. Let $F$ be atomless, supported on $[0,B]$, allowing $B=\infty$. Assume the absolutely continuous part has density $f$ positive almost everywhere on $(0,B)$ and the singular mass $\rho$ satisfies $(D-1)\rho<1$. No moment bound or uniform lower density is needed. Write $\omega_F(u)$ for the maximum interval mass of length $u$ (a supremum suffices). Uniformly over such graphs and edges,
$$
 \rho_r(G,e)\le C e^{-cr}+\omega_F(e^{-cr}) \tag{1}
$$
for constants depending only on $D,F$. This tends to zero. For a density in $L^p$ with $p>1$ satisfying these support conditions the rate is exponential, by Hölder's inequality.

Lam and Sen prove exponential decay for exponential weights on tree balls and a separate bound for cyclic graphs of degree at most three. See also [Kang and Liu](https://arxiv.org/abs/2603.19003) for independently weighted unimodular random trees and [Jing, Lam and Sen](https://arxiv.org/abs/2609.39219) for perturbative estimates with exponential weights. Here the tree can have arbitrary deterministic branching, including early leaves. This does not settle cyclic balls or all atomless laws.

## 1. Tree messages and bounded interpolation

Remove the central edge, leaving two rooted trees, whose depths start at zero at the endpoints. A message $X_v$ to a parent is the difference of the optimal weight of the rooted subtree and that weight after removal of $v$. By deciding whether to match $v$ downward,
$$
 X_v=\max(0,\max_{i\text{ child of }v}(W_{vi}-X_i)).
$$
Thus the central edge enters when its weight exceeds the sum of the two root messages. All actual boundary problems are tie-free almost surely by conditioning on one differing edge and taking a finite union. Boundary deletions are possible only at depth $r$.

Let $m=\lfloor r/2\rfloor$ and choose $K<\infty$ with $D\sqrt{\Pr(W>K)}<1$. On each descending path cut at the first vertex of depth $>m$ whose entering edge has weight at most $K$. Except on an event of probability $O(e^{-cr})$ every depth-$r$ vertex lies at or below a cut, by the union bound over at most $2D^r$ paths. The cut construction and its success depend only on edges entering levels deeper than $m$.

At a cut vertex an arbitrary nonnegative message can be capped at $K$ without affecting the parent, since higher values only give a nonpositive offer. A deleted vertex there has the same effect as $K$. Interpolate cut messages using $K t$ at even depths and $K(1-t)$ at odd depths for $0\le t\le1$. The two endpoints of the resulting root message enclose all boundary choices by the order-reversing recursion. Its dependence on $t$ is nondecreasing, piecewise linear and $K$-Lipschitz.

Condition on the exterior used in choosing the cut, including all weights deeper than $m$. Fix $t$. In the first $m$ levels consider the path following each positive maximizing offer and stopping at the zero option. Positive ties and a competing offer exactly zero have probability zero there by atomlessness of the independent entering weights. At almost every $t$ the derivative of the root message is zero unless the path reaches depth $m$, by propagation along the active choices. We will prove a uniform exponential bound on reaching this depth, allowing arbitrary fixed nonnegative messages at depth $m$.

## 2. A local comparison of score measures

Consider an unconditioned subtree at a vertex $v$ of depth at most $m-4$. Fix a candidate child $i$. For its positive score $x=W_{vi}-X_i$ compare two subprobability measures, initially ignoring the other children of $v$.

Choose small $a>0$ and large finite $b$ with $[a,b]\subset(0,B)$. Draw a weight by its mixture components and denote the absolutely continuous component by AC. We call the candidate good if its entering weight is from AC with $f(W_{vi})\le M$, its score lies in $[a,b]$ and the score avoids a small exceptional set specified below. The measure of good scores has density at most $M$, by conditioning on $X_i$.

There is a second measure on scores, from events where the path through this child must stop by the end of two steps from $v$.

* If $i$ has no leaf child, it has uniformly positive probability of $X_i=0$. Pick $u>0$ with $4u<B$. Force the edges from $i$ to its immediate children to have weight $<u$. For each child $z$ of $i$ choose one child $z'$ of $z$, require $W_{zz'}>3u$, and all edges from $z'$ to its immediate children to have weight $<u$. These edges lie within the random part, and $X_{z'}\le u$, so all $X_z>2u$. The event has probability at least $p_0(D,F)>0$, including the vacuous case that $i$ itself is a leaf. Thus the stopping score measure dominates $p_0 f(x)\,dx$.
* If $i$ has a leaf child $z$, choose $\delta>0$ with $b+2\delta<B$. Force every other child edge of $i$ below $\delta$ and use $W_{iz}\in[\delta,2\delta]$ from AC. Then $i$ selects $z$, which terminates. The stopping score measure dominates
$$
 p_1\int_\delta^{2\delta} f(y)f(x+y)\,dy\,dx
$$
with $p_1=\Pr(W<\delta)^D>0$.

Here leaf always means an actual leaf strictly before the prescribed last level when invoked in these tests. A vertex at depth at most $m-4$ sees only actual children for the relevant choices. Both lower densities are positive almost everywhere on $[a,b]$. Remove a set of arbitrarily small Lebesgue measure where either is below some sufficiently small $\xi>0$. On the remaining good score set the stopping measure therefore dominates $\lambda=\xi/M$ times the good measure. Reduce $\lambda$ to at most one if necessary. These measures can overlap.

The probability of a positive but nongood candidate, conditional on **any fixed value** $X_i\ge0$, is bounded by some $q_0$ with $(D-1)q_0<1$, by the following choices. Reserve the singular mass $\rho$. The AC probability of $0<W-X_i<a$ is uniformly small as $a\downarrow0$, by absolute continuity of the integral of $f$. A score above $b$ requires $W>b$, so choose $b$ near $B$. Then make $\int_{\{f>M\}} f$ small. Finally the score exceptional set is translated by $X_i$ when testing $W$, so its AC probability is uniformly small by the same absolute continuity. This proves the claim, for a single common choice of constants across the trees.

## 3. Selection preserves the comparison

Fix a path prefix from the root to $v$. All exterior variables, including the incoming edge at $v$, can be fixed independently of the unexposed subtree. The condition that this prefix was followed, and any recorded facts about goodness of its edges, depend on the subtree **only through $X_v$**. Indeed all preceding messages are obtained by the recursion from that value and exterior data. No monotonicity of the prefix condition is required.

For the candidate child $i$ fix also the sibling offers. It wins when its score $x$ is positive and above the siblings, and then $X_v=x$. The stopping and good measures in Sec. 2 can thus be integrated against the same nonnegative function of $x$, encoding victory and all prefix tests. Summing over children proves the following inequality in integrated form for any nonnegative prefix weight. Conditional on the prefix records,
$$
 \Pr(\text{stop by two further steps})\ \ge\
 \lambda\,\Pr(\text{next selected edge is good}).
$$
Stopping includes a zero option at the vertex reached after two steps. With $u_0=\log(1+\lambda)$ and $G$ the indicator that the current choice is good (zero if it stops immediately), this implies
$$
 E[1_{\{\text{still active after two steps}\}}\exp(u_0 G)
        \mid\text{prefix records}]\le1. \tag{2}
$$
The exponential adds at most $\lambda\Pr(G=1)$, even when some good choices terminate.

Apply (2) every second step up to depth $m-4$, separately starting at depths zero and one. Equivalently, condition on the prefix before the last tested pair and iterate backwards. If $N_j$ counts good choices at tested depths of parity $j$ on a path reaching depth $m$, we obtain
$$
 E[1_{\{\text{reach }m\}} e^{u_0 N_j}]\le1,\qquad j=0,1.
$$
The path must remain active after every tested pair in order to reach $m$. Hence reaching $m$ with at least $\alpha m$ tested good choices costs at most $2e^{-u_0\alpha m/2}$ for any fixed $\alpha>0$.

It remains to exclude paths with very few good choices. On a specified descending path of length $m$, the probability that each of any specified $l$ tested offers is positive and nongood is at most $q_0^l$. Integrate the shallowest named edge first conditional on all deeper variables, then continue down the path. The offers are evaluated in the recursion whether or not they win. For large $m$ a path reaching $m$ with fewer than $\alpha m$ tested good choices has at least $(1-2\alpha)m$ positive nongood offers. Union bounding over paths and subsets gives at most
$$
 C(D-1)^m\exp(m H_2(2\alpha))q_0^{(1-2\alpha)m},
$$
where $H_2$ is binary entropy using natural logarithms and $2\alpha<1/2$. This is exponentially small for sufficiently small fixed $\alpha$ by the strict inequality on $q_0$. This proves the path estimate.

## 4. Conversion to the central edge

Integrate the derivative bound over $t$ by Fubini, conditional on a successful exterior cut. The expected width of each root message interval is at most $CK e^{-c m}$. Markov's inequality gives a combined width at most $e^{-c'r}$ except with exponentially small probability, reducing $c'$ if needed. The central weight is independent of both intervals, so its probability of belonging to their summed interval is bounded by $\omega_F(e^{-c'r})$ plus the exceptional probabilities. This proves (1).

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The exact finite check compares the interpolation with every boundary deletion and verifies that its derivative propagates on the selected paths.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
