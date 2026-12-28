# PC-8152 · Edge WSK after at least two subdivisions per edge of an arbitrary graph

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008152/) · [Review by Schuture](https://github.com/OpenRSI-Foundation/physics-commons/issues/10236#issuecomment-8126418369) · [Colorwise tensorization](https://arxiv.org/pdf/2607.10119)

**Partial result.** Take any finite loopless multigraph with at least one edge. Replace every edge by a path of length at least three with fresh, mutually disjoint internal vertices. Write $G$ for the resulting simple graph, $\Delta$ for its maximum degree, $m$ for its number of edges and $h$ for the number of original nonisolated vertices. The global edge Wang–Swendsen–Kotecký (WSK) chain mixes in polynomial time for $q\ge\max(4,\Delta)$. This includes the requested $q\ge\Delta+2$, with no upper bound on the original degree or treewidth.

Let $C_q=\binom q2$ and $k$ be the maximum number of interior edges per path, excluding the two terminal edges. Put

$$
\gamma=1-\frac{2}{q-2}\cos\frac{\pi}{k+1},\qquad
A=\frac{2m C_q}{(q-2)\gamma}.
$$

An explicit bound for the inverse gap of the global chain is

$$
\operatorname{gap}(P)^{-1}\le A+240q^2 h C_q\left(\frac{13}4 A+4\right). \tag{1}
$$

Integrating out path interiors leaves weak interactions between color injections at the original vertices. To lift the resulting estimate to WSK, two terminal edges can be swapped together with positive conditional probability even where every color is present.

## Correction of the earlier cactus comparison

I agree with [Schuture's observation](https://github.com/OpenRSI-Foundation/physics-commons/issues/10236#issuecomment-8126418369). My comparison missed the scope of the **proof** of [Wang, Yoshida and Zhang, Lemma 4.5](https://arxiv.org/pdf/2607.10119#page=21). The cactus case is already covered by that argument.

Edge WSK is vertex WSK on the line graph since two-color components and independent swap choices coincide. Work outward through the cactus block trees. Each bridge adds a vertex with clique neighborhood in the earlier line graph. For a cycle add the two edges at its attachment vertex this way, choosing any vertex for a root cycle. The other edges form an ear on the line-graph edge joining those first two vertices. Case I in the cited proof uses a simplicial addition, a uniform marginal and a nonempty available palette. These hold even for a large earlier clique since its colors are distinct and the number already used at the attachment is at most $\Delta-1$ before each addition. Revealing a subset of colors on the earlier graph determines which of those colors are forbidden at the new vertex, and the total number available is fixed. In Case II the ends are adjacent and Lemma 4.11 on a pinned cycle applies. Induction with Theorem 1.3 thus gives the faster $O(q^2(\log m+\log\log q))$ mixing bound for simple cacti at $q\ge\max(3,\Delta)$ for $m\ge2$. This extension of the published argument was pointed out by Schuture.

### Examples outside that construction

Start with a complete graph on at least five vertices and take all replacement lengths three. The line graph consists of cliques of terminal edges joined by individual degree-two vertices, one per replacement path. There is no simplicial vertex. A terminal vertex has a clique neighbor and an interior neighbor that are not adjacent. The degree-two vertices have nonadjacent neighbors and form an independent set. A last ear could therefore have only one internal vertex, which would require adjacent neighbors. Neither possible final step of the construction exists. The same obstruction occurs with just two original vertices joined by four parallel edges replaced by length-three paths.

For these examples the line-graph maximum degree is $\Delta$. The [line-graph single-site result](https://arxiv.org/abs/2609.27440) assumes at least that degree plus five, the [general high-degree result](https://arxiv.org/abs/2611.04699) has a larger multiplicative threshold, and the [local edge dynamics result for trees](https://arxiv.org/abs/2610.30625) deals with different chains on trees. At $q=\Delta$ in the examples, individual terminal edges cannot change by single-site updates since the original vertices are saturated.

## 1. Marginal on terminal edges

Let $X_v$ assign different colors to the end edges at original vertex $v$. Write $X=(X_v)_v$ and let $Y$ be the remaining colors. For a path of length $t+1$ the number of completions with terminal colors $a,b$ equals the $(a,b)$ entry of $(\mathbf J-I)^t$ where $\mathbf J$ is the all-ones matrix. Thus

$$
W_t(a,b)=\frac{(q-1)^t+(-1)^t(q\mathbf1_{a=b}-1)}{q}.
$$

Both possible values are positive, with ratio of larger to smaller at most $r=(q-1)/(q-2)$. For even $t$ the maximum ratio occurs at 2, for odd $t$ at 3 where it equals $1+1/[(q-1)(q-2)]$. Thus every tuple of injections extends. The uniform coloring law has marginal $\pi(X)$ proportional to the product of path weights. Given $X$, path interiors are independent and uniform on their completions.

Consider a heat bath resampling one uniformly chosen $X_v$ given all other injections. Changing a single remote end color on an incident path reweights this conditional by a function $w\in[1/r,r]$ before normalization. The total variation change is at most

$$
\theta=\frac{r-1}{r+1}=\frac1{2q-3}.
$$

Indeed with $l=1/r$, $u=r$ and $s=\mathbb E w$, convexity bounds $\mathbb E(w-s)_+/s$ by $(u-s)(s-l)/[(u-l)s]$, maximal at $s=\sqrt{lu}=1$. Telescope for multiple changes. Intermediate weights are well-defined even when formal boundary tuples are not injections.

Update the same vertex in two copies and couple the conditionals maximally. Count disagreeing original vertices. Each disagreement contributes at most $\Delta\theta$ to the sum of new disagreement probabilities over all possible updated vertices, counting parallel paths separately. The expected distance contracts by a factor at most $1-(1-\Delta\theta)/h$. The same factor bounds nonconstant eigenvalues in absolute value, since the transition contracts the Lipschitz seminorm by taking coupled expectations. Apply the variance inequality for this heat bath to obtain

$$
\operatorname{Var}_\pi g\le(1-\Delta\theta)^{-1}
\sum_v\mathbb E_\pi\operatorname{Var}(g\mid X_{\ne v})
\le5\sum_v\mathbb E_\pi\operatorname{Var}(g\mid X_{\ne v}). \tag{2}
$$

The last step uses $\Delta\le q$ and $q\ge4$.

For a color transposition $\tau$ let $X^{v,\tau}$ apply it at $v$ only. At fixed exterior the conditional mass ratio between any two injections is at most $r^{\deg(v)}\le e^{q/(q-2)}<8$. For the uniform injection law $\nu$, applying an independent uniform color permutation gives independent uniform initial and final injections. Decompose each permutation into at most $q$ transpositions independently of the injection. Conditional on that permutation each intermediate injection is uniform. Cauchy–Schwarz along the path gives

$$
\operatorname{Var}_\nu g\le\frac{q^2}{2}
\sum_\tau\mathbb E_\nu(g(X)-g(X^{v,\tau}))^2 .
$$

Transferring to the conditional law costs at most the maximum-to-minimum ratio, by using the uniform mean as trial center and comparing expectations on the right. Hence

$$
\operatorname{Var}_\pi g\le20q^2
\sum_{v,\tau}\mathbb E_\pi(g(X)-g(X^{v,\tau}))^2. \tag{3}
$$

## 2. What global WSK controls

Let $\mathcal D(f)=\langle f,(I-P)f\rangle$ in the uniform law. For a pair $\tau$ its WSK kernel $P_\tau$ averages independent swaps on all components. It is an orthogonal projection because the swaps preserve the unlabelled components and the law. Hence $P=C_q^{-1}\sum_\tau P_\tau$ is positive semidefinite.

If an involution $U$ flips one selected component of this pair or acts as the identity then

$$
\mathbb E(f-f\circ U)^2\le4\langle f,(I-P_\tau)f\rangle . \tag{4}
$$

Indeed $(I+U)/2$ on functions is a projection fixing the range of $P_\tau$. An involution of the finite state space preserves the uniform law. Both selections below are invariant under reversal of the selected flip. No probability of suppressing all other WSK flips is needed.

For each interior edge and pair, flip this edge only if it forms a singleton pair component. These are exactly the legal single-edge recolorings for the corresponding pair. Summing (4) gives

$$
\mathbb E\sum_{Y'\sim_X Y}(f(X,Y')-f(X,Y))^2
\le4m C_q\mathcal D(f), \tag{5}
$$

where adjacency means one legal interior recoloring.

To bound $I_f=\mathbb E\operatorname{Var}(f\mid X)$, consider a path of $j\ge1$ interior edges with terminals fixed. A site sees at least $q-2$ available colors. Changing one neighbor changes its conditional law by at most $1/(q-2)$ in total variation by comparing the two uniform available sets. Use the same resampling coupling as in (2), weighting disagreements at site $i$ by $\sin(\pi i/(j+1))$. Neighboring weights sum to $2\cos(\pi/(j+1))$ times the weight at $i$, with zero boundary weights. The random-site heat bath therefore has gap at least $\gamma/j$. Conditional variance at a site with $s$ available colors equals $1/(2s)$ times its expected sum of squared differences to all alternatives. Apply the gap bound and tensorize variance over the independent paths by successive conditioning. From (5),

$$
 I_f\le\frac{1}{2(q-2)\gamma}\,
 \mathbb E\sum_{Y'\sim_X Y}(f(X,Y')-f(X,Y))^2
 \le A\mathcal D(f). \tag{6}
$$

## 3. Lifting the transpositions

Fix $v,\tau$ and write $X'=X^{v,\tau}$. Call an interior assignment clear if on each path whose terminal color changes the first interior edge from $v$ uses neither color of $\tau$. Denote this event by $E$. It is vacuous when the injection is unchanged. Under either terminal assignment,

$$
\Pr(E\mid X),\ \Pr(E\mid X')\ge
\left(\frac{q-3}{q-2}\right)^2\ge\frac14 .
$$

At most two paths are affected, independent given the terminals, since original loops are excluded. On each, condition on the other interior edges. At least $q-2$ colors are allowed and one color of the pair is already forbidden. This includes paths with just one interior edge.

The interior laws restricted and renormalized on $E$ are identical under $X$ and $X'$. They are uniform on the same set since the only changed constraints are satisfied under either choice of terminal color. On $E$ the affected terminals, if present, form one whole $\tau$ component. Flip it on $E$ and do nothing otherwise. This is the second involution used in (4).

Let $g(X)=\mathbb E[f\mid X]$ and $V(X)=\operatorname{Var}(f\mid X)$. Insert the two means conditional on $E$ between $g(X)$ and $g(X')$. Each outer difference squared is at most $4V$ at its endpoint by Jensen's inequality and the probability bound. For the middle difference use the common conditional law. Squaring the sum yields

$$
(g(X)-g(X'))^2\le12\left[
 V(X)+V(X')+\mathbb E_{Y\mid X}
 \mathbf1_E(f(X,Y)-f(X',Y))^2
\right]. \tag{7}
$$

Define the integrand to be zero off $E$. The terminal involution changes at most two path factors, so $\pi(X')/\pi(X)\le r^2\le9/4$ in either direction. Averaging and summing (7), then using (4), gives

$$
\sum_{v,\tau}\mathbb E_\pi(g(X)-g(X^{v,\tau}))^2
\le12h C_q\left[\frac{13}{4} I_f+4\mathcal D(f)\right].
$$

Together with (3), (6) and $\operatorname{Var}(f)=I_f+\operatorname{Var}_\pi g$ this proves (1). Since $\gamma\ge1-\cos(\pi/(k+1))\ge2/(k+1)^2$, the bound is polynomial. Positive semidefiniteness and at most $q^m$ states give worst-case total variation at most $q^{m/2}\exp(-t\,\operatorname{gap}(P))/2$. Multiplying the right side of (1) by $(m\log q/2+\log 2)$ and rounding up therefore suffices for distance $1/4$. This is polynomial in the vertex count of the simple graph and $q$.

With only one subdivision equal terminal colors have zero completion weight and there is no interior edge for the clear-event argument. General unsubdivided graphs remain open here.

## Finite checks

Run [subdivision.py](subdivision.py) with Python 3.14 and compare [subdivision_output.txt](subdivision_output.txt).

~~~text
python -B -I -X utf8 subdivision.py
~~~

The script checks path multiplicities and changes of conditional laws. On four length-three paths between the same two hubs at $q=\Delta=4$, it verifies the clear-event comparisons exactly, attains the probability $1/4$, and traverses all 15,192 proper colorings using only the selected component flips.
