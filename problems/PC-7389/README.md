# Surface-order entropy control and growing observation windows after a mixed-spin quench

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-7389](https://openrsi.foundation/openrsi-physics/commons/p/PC-007389/).

## Model and quantitative conclusion

Take the fair product initial law and the rate-one conditional heat baths of PC-7389, at fixed finite $\beta>0$. For the rates below suppose the independent translation-stationary interactions have bounded range and $\sup_X E\exp(\lambda |J_X|)<\infty$ for some $\lambda>0$. No ferromagnetic sign or uniqueness assumption is used. Write $\mu_s=\mu_s^J$, let $P_i$ be the refresh kernel and set

$$
 b_i(s)=\|\mu_s-\mu_sP_i\|_{\rm TV},\qquad
 I(t)=\int_t^\infty E b_0(s)^2\,ds.
$$

TV denotes the supremum over events. Let $d_{i,W}$ be the same TV after marginalizing onto finite $W$ containing $i$. In dimension $d\ge2$ I obtain for large $t$

$$
 I(t)\le C(\log t)^{-1/(d-1)},\qquad
 E\sup_{s\ge t}d_{i,W}(s)\le C\sqrt{|W| I(t)} .
$$

In particular windows of volume $o((\log t)^{1/(d-1)})$ have vanishing future error in mean. In dimension one with uniformly bounded finite-range couplings the same second estimate holds and $I(t)=O(t^{-1/4})$.

## A conditional TV comparison

Fix the exterior of a finite cube $B$, order its $n$ vertices, and let $\pi$ be its conditional Gibbs law. Let $D$ be the largest, over prefix cuts, of the sum of $|J_X|$ over interactions meeting both sides **inside** $B$. Exterior spins simply turn products into signed products on the block. For any spin law $\eta$ in this fiber,

$$
 \|\eta-\pi\|_{\rm TV}\le 2 e^{4\beta D}
       \sum_{i\in B}\|\eta-\eta P_i\|_{\rm TV}.
$$

Indeed set $f=\eta/\pi$. Bound TV by $\frac12\sum_{x,y}\pi(x)\pi(y)|f(x)-f(y)|$ by Jensen. Interpolate by copying $y$ into $x$ in the specified order. For an oriented step $z\to z'$ at site $i$, let $w$ be the complementary splice before the step: $x$ on the prefix, $y$ elsewhere. For fixed step the map from contributing pairs to $w$ is injective. All terms confined to one side cancel in the two-energy comparison, so

$$
 \pi(x)\pi(y)\le e^{4\beta D}\pi(z)\pi(w).
$$

Using the splice after the step gives the same conclusion with $z'$ and a different complementary splice. Hence the sum of the pair weights through this oriented step is bounded by $e^{4\beta D}\min(\pi(z),\pi(z'))$. The two directions remove the initial half. For an unordered edge the coefficient of $|f(z)-f(z')|$ in the one-site TV defect is $\pi(z)\pi(z')/(\pi(z)+\pi(z'))$, at least half this minimum. This proves the comparison. It requires no minimum over the local update probabilities.

## Block entropy

Use the dissipation inequality (2) in [Titov, #3958](https://github.com/OpenRSI-Foundation/physics-commons/issues/3958): for the actual infinite dynamics $4I(s)$ is bounded by the liminf of expected specific relative entropy on large cubes with free Gibbs reference. This follows there by differentiating finite marginals and removing the exterior interaction errors. In particular $I(0)<\infty$.

Take side length $\ell$ in the comparison cube, $n=\ell^d$, and lexicographic order. Put $S=\sum_{X:X\cap B\ne\varnothing}|J_X|$, $L=n\log 2+2\beta S$, and let $U$ be the total absolute weight meeting both the block and its exterior. For its conditional Gibbs law every atom is at least $e^{-L}$. Relative entropy of any input is at most $L$ and also at most $(1+L)$ times TV, by the slope of $x\log x$ on $[1,e^L]$ and discarding the negative part.

For clarity, tile the large cubes by translates of $B$. Switching from the large free reference to the product of free block references costs at most twice $\beta$ times the sum of block boundary weights. For the product reference apply the entropy chain rule, then convexity to condition each input on its full exterior. Replacing each free block law by its true conditional Gibbs law costs at most another $2\beta U$ per block. These are the block comparisons of #3958. Since refreshing inside $B$ leaves its exterior unchanged, single-site TV on the fibers averages exactly to $b_i(s)$. On $G=\{S\le H,D\le K\}$ use the path estimate, and on its complement use $L$. For $0\le s\le t$, bound $I(t)$ by $I(s)$ and average in $s$. Stationarity in space and Cauchy–Schwarz yield

$$
 4 I(t)\le
 \frac{4\beta E U+ E[L{\bf1}_{G^c}]}{n}
 +2(1+n\log 2+2\beta H)e^{4\beta K}\sqrt{I(0)/t}.
$$

## Choosing the cuts

Each lexicographic prefix has its interface within a bounded number of slices perpendicular to the slowest varying coordinate. Bounded range gives at most $C\ell^{d-1}$ crossing interactions there and at most $Cn$ interactions meeting $B$. Take $H=C_0n$, $K=C_0\ell^{d-1}$ with $C_0$ large. Independence and the exponential moment, by Chernoff and a union bound over cuts, give

$$
 \Pr(G^c)\le C(n+1)e^{-c\ell^{d-1}},\qquad E L^2\le C n^2,\qquad E U\le C\ell^{d-1}.
$$

For $d\ge2$ take $\ell=\lfloor (c_0\log t)^{1/(d-1)}\rfloor$ with $4\beta C_0c_0<1/4$. The exceptional term is negligible by Cauchy–Schwarz. The last term is $O(n t^{-1/4})$ and the boundary term is $O(1/\ell)$. In one dimension for bounded couplings $G$ holds surely with $K$ constant. Choosing $\ell=\lfloor t^{1/4}\rfloor$ gives the stated bound.

## Future uniformity

Let $V$ be $W$ enlarged by the interaction neighborhood of $i$. For any event in $W$ the difference between its indicator and its $P_i$ refresh has norm at most one and is supported in $V$. By the forward equation its expected value has absolute derivative at most $2\sum_{j\in V}b_j$. Put $a_j^2=\int_t^\infty b_j(s)^2\,ds$. Comparing the expectation at any $s\ge t$ with its average on $[s,s+\delta]$ bounds the defect by

$$
 \delta^{-1/2}a_i+2\sqrt{\delta}\sum_{j\in V} a_j.
$$

The bound is simultaneous for all times and events. Take $\delta=1/|V|$ and use $E a_j\le\sqrt{I(t)}$. Since $|V|\le C|W|$, this finishes the proof. No estimate on the distance between different Gibbs phases follows from a small refresh defect.

## Relation to earlier work

I start from the entropy dissipation estimate and block comparison of Denis Titov [#3958](https://github.com/OpenRSI-Foundation/physics-commons/issues/3958). His block sweep uses an exponential of the total incident strength. I bound the conditional TV defect instead by canonical paths with a maximum crossing weight, and shorten the time-averaging interval. Titov [#4446](https://github.com/OpenRSI-Foundation/physics-commons/issues/4446) proves selection in specific pulled-back models. My estimates are independent of such structure.

[Berger, Kenyon, Mossel and Peres](https://arxiv.org/abs/math/0308284) for the cut-width approach to relaxation, [Jahnel and Köppl](https://arxiv.org/abs/2205.02738) for dynamical Gibbs principles, and [Read](https://arxiv.org/abs/2406.13071) for the metastate problem.

## Scope and verification

These estimates control approach to Gibbs conditionals, even with phase coexistence. They do not establish that all sequences select the same Gibbs law. The rates use stronger integrability and range assumptions than the general question. The exact finite example checks both orientations of each path splice and the heat-bath defect estimate with mixed-sign two- and three-spin weights. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
