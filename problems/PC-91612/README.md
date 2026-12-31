# Uniform all-order locations of individual strip zeros at bounded detuning

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91612](https://openrsi.foundation/openrsi-physics/commons/p/PC-091612/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, literature comparison, writing and checks. This research note is for expert review.

For every sufficiently large $|z|$, there is a local length scale $|\theta(z)|^{-m}$ with $\theta(q)=-1/q+O(q^{-2})$ analytic at infinity. Write $q=z+x/m$, and take any integers $n=n_m\to\infty$.

* If $n|\theta(z)|^m\to0$, every bounded $x$-disk eventually contains no zeros.
* Whenever $n\theta(z)^m\to b\ne0$ finite, the zeros in the $x$-plane converge locally with multiplicities to those of
$$
 \exp\{b A(z)\exp(a x)\}+z-1,\qquad a=\theta'(z)/\theta(z)\ne0,
$$
where $A$ is analytic and nonvanishing with $A(\infty)=-1$. All limiting zeros are simple.
* If $s_m=n|\theta(z)|^m\to\infty$ and $(\theta(z)/|\theta(z)|)^m\to h$, the counting measures in $x$, divided by $s_m$, converge vaguely to
$$
 (2\pi)^{-1}\Delta_x\max(0,\Re[h A(z)e^{ax}]).
$$
Here $\Delta_x$ is the planar Laplacian. This measure lives on parallel lines with density $|a A(z)e^{ax}|/(2\pi)$ against arclength.

In particular taking $n=\lceil|\theta(z)|^{-m}\rceil$ gives a zero within $O_z(1/m)$ for **every** sufficiently large width. Indeed each subsequence admits a further one with $|b|=1$, and the displayed limit function then has a zero by solving two exponential equations. A subsequence with diverging scaled distance is impossible. This proves the quantified density statement.

## Context

See Li's [#15764](https://github.com/OpenRSI-Foundation/physics-commons/issues/15764) and Salas and Sokal's [fixed-width curves and Conjecture 7.2](https://arxiv.org/pdf/1002.3761). The official card also points to [two abstracts by Zixuan He](https://api.openaire.eu/search/publications?title=chromatic-root%20density%20square%20strips&format=json). They report uniform width asymptotics and density, including arbitrarily large dimensions. Only abstract-level information was available for that comparison. I claim no priority for those results. Below I give an independent derivation including the width estimate to justify the local zero laws without assuming either manuscript.

## Conditional colorings

Fix the colors at the two new vertices, either equal or different, and divide each conditional count by $q^{mn}$ to get $Z_{=}$ and $Z_d$. Put $t=1/q$. Then
$$
 P_{m,n}=q^{mn+1}(Z_{=}+(q-1)Z_d).
$$
Use inclusion-exclusion on the grid edges only, retaining the two lists of forbidden colors. A connected set $S$ of $s$ grid vertices has coefficient $c(S)$, the sum of $(-1)^{|F|}$ over connected spanning edge sets of its induced graph, with $c=1$ on singletons. Each component contributes $c(S)t^{s-1}(1-rt)$, where $r$ counts distinct forbidden colors seen on $S$. Expand this into the gas of disjoint sets with the following separate types, absorbing the free singleton into the empty background.

1. An ordinary set, $s\ge2$, of weight $c(S)t^{s-1}$.
2. For each side it meets, a side type of weight $-c(S)t^s$.
3. In the equal sector only, one correction type for a set meeting both sides, of weight $c(S)t^s$.

This proves the finite polynomial identities first for integer $q$ and hence in general.

We record convergence details to keep all constants uniform. For an ordered list of $k$ polymers the log expansion multiplies the product of weights by $1/k!$ and the alternating sum over connected spanning subgraphs of the overlap graph (sets sharing a vertex, repetitions allowed). This follows by expanding the hard-core pair factors and decomposing into connected components. The absolute alternating sum is at most the number of spanning trees. Indeed order the edges and partition connected edge sets by their greedy minimum tree. Each class consists of that tree with arbitrary additional edges larger than every tree edge on their fundamental path, so contributes at most one in absolute value.

Call the exponent of $t$ the cost. Each polymer costs at least half its size. At a sufficiently small fixed $r_0>0$ the absolute activities $w$ at modulus $r_0$ satisfy
$$
 \sup_v\sum_{S\ni v,\ \mathrm{types}} |w(S)|e^{s}\le1.
$$
Indeed $|c(S)|\le4^s$ and connected sets containing a fixed vertex number at most $4^{2(s-1)}$ by a tree traversal. A rooted tree of polymer overlaps, summed with the root fixed and the other $k-1$ labels divided by $(k-1)!$, has total weight at most $|w(S_{\rm root})|e^{s_{\rm root}}$. To see this, truncate the depth. The unordered list of child subtrees exponentiates their sum by label allocation, and the induction bound for that sum is at most $s_{\rm root}$ by the preceding inequality. This also controls all log terms with one distinguished polymer. Thus the logs converge, define zero-free conditional counts near $t=0$, and the absolute coefficient sum at total cost $d$ anchored at a specified vertex is at most $r_0^{-d}$, even when the anchored polymer is distinguished.

Take the log difference $F_{m,n}=\log Z_{=}-\log Z_d$ with both logs based at zero. Only lists containing a correction remain. On the strip of infinite vertical extent sum one representative per vertical translation, with the same coefficients, to define $D_m(t)$. The cost-$d$ coefficient bound is $r_0^{-d}$, since we may distinguish a correction and anchor it by its lowest left-side site. The vertical height span $H$ (maximum row minus minimum row) is at most $2d$ by connectivity. The number of translates in the rectangle is $(n-H)_+$. Every correction costs at least $m$, so uniformly in $n$
$$
 F_{m,n}=nD_m(t)+O\left(\sum_{d\ge m}2d(|t|/r_0)^d\right).
$$

## A renewal identity across the width

Terms with at least two corrections contribute $O((|t|/r_0)^{2m})$ to $D_m$ for $|t|\le r_0/2$. For the terms with exactly one correction, distinguish it as root, leaving the other factorial $(k-1)!$ in the denominator. In every column the root has at least one site. Call a column clean if it contains exactly one root site and no other polymer meets the column. Cut between **every** pair of consecutive clean columns.

There is exactly one possible root edge at each cut. Its endpoints must be aligned by connectivity, the edge is forced, and the root coefficient factors into the two connected coefficients times $-1$. Ordinary and side polymers cannot cross this cut. In the overlap graph the two subgraphs share only the root label, so their connected coefficients multiply as well. Interleaving the nonroot labels gives precisely the product of the two factorial denominators. Conversely the two pieces glue by a unique relative vertical translation aligning the clean sites. These operations preserve cleanliness at all columns, including the case of a singleton piece between two cuts.

Here are explicit rules for the four piece series. In a piece of width $l\ge1$ the root still meets both ends and carries $c(S)t^s$. Ordinary polymers are unchanged, side types are allowed only at ends that were physical boundaries of the whole strip, and every artificial end must be clean. No internal cut is allowed. Sum up to vertical translation as above. Multiply each term by $(-1)^{l-1}t^{-l}y^l$. Denote by $B,L,R,I$ the series for two physical ends, just the left physical end, just the right physical end, and no physical ends, respectively. Width one uses both end rules on the same column. If $D_m^{(1)}$ denotes the single-correction sum, the preceding factorization gives the formal identity
$$
 \sum_{m\ge1}(-1)^{m-1}t^{-m}D_m^{(1)}(t)y^m
   =B+\frac{LR}{1-I}.
$$
The signs absorb the forced bridge edges. Width one on the left uses the same inclusion-exclusion convention.

For cost $l+j$, at most $2j$ columns fail cleanliness. In fact each extra root vertex costs one and each nonroot vertex costs at least one half. Absence of internal cuts requires $l\le4j+1$. Each piece enjoys the anchored coefficient bound above, with the root counted as the distinguished correction. Thus all four series converge jointly for $|y|\le 2$ and sufficiently small $|t|$ (sum $2^l r_0^{-l-j}|t|^j$ over $l\le4j+1$). All are $y$ at $t=0$. By the implicit function theorem and Rouché's theorem, $1-I$ has a unique simple zero $Y(t)$ inside $|y|=3/2$, near one. Subtracting the pole and using Cauchy's estimate gives
$$
 D_m^{(1)}=(-1)^{m-1}t^m\left(\frac{L R}{Y I_y}\bigg|_{y=Y} Y^{-m}+O((2/3)^m)\right).
$$
Consequently, after shrinking the disk, the analytic functions $\theta(q)=-t/Y(t)$ and $A(q)=-LR/(YI_y)|_{y=Y}$ satisfy
$$
 D_m=A(q)\theta(q)^m(1+O(\kappa^m)),\qquad 0<\kappa<1 .
$$
Indeed the multiple-correction remainder divided by $|\theta|^m$ is bounded by a constant times $(|tY|/r_0^2)^m$. The nonvanishing and derivative conditions follow from the expansions at infinity.

## Passing to finite zeros

Locally the exact equation is $\exp(F_{m,n})+q-1=0$. For bounded $x$, uniformly on compact sets,
$$
 F_{m,n}(z+x/m)=n\theta(z)^m(A(z)e^{ax}+o(1))+o(1),
$$
where the argument denotes $q$. The first two conclusions follow by uniform convergence and the argument principle. The derivative of the limit at any zero in the second case is nonzero since $b A(z)a\ne0$ and $z\ne1$.

In the last regime take a local analytic branch of $\log(1-q)$ and put $g_m=(F_{m,n}-\log(1-q))/s_m$ where $s_m=n|\theta(z)|^m$ (distinct from the strip log per row). Then $g_m\to g=hA(z)e^{ax}$ locally uniformly with derivatives. Zeros correspond exactly to $g_m=2\pi i k/s_m$ for integers $k$. Around every point choose a small convex disk on which all large-$m$ derivatives differ from the central limiting derivative by less than half its modulus. The maps there are injective by integration on segments. For tests supported strictly inside, the inverse maps converge on compact subsets of the limiting image by the argument principle. Images of the support stay in such a compact subset, so the normalized sums converge by Riemann sums to Lebesgue measure on the imaginary axis divided by $2\pi$, pulled back by $g$. A finite partition of unity gives the stated line measure, equivalently the displayed Laplacian by the jump in normal derivative.

No optimized common radius or description near the bounded accumulation set is claimed.

## Reproducibility

Run `python -I -B check.py` with Python 3.11 or later and assertions enabled. The finite checks test selected steps. The general conclusions rely on the proof above.

## Scope relative to other work

Section 6 of [#16009](https://github.com/OpenRSI-Foundation/physics-commons/issues/16009) already has both local laws in logarithmic coordinates, including the divergent-intensity limit. My new result resolves individual labeled zeros beyond the leading scale by a uniformly convergent inverse series with exponentially small position error.

## Revision. Resolving individual roots beyond the local limit

[Submission #16009, Section 6](https://github.com/gitchw/physics-commons-contributions/blob/e967d393b42c19f345ca124f919e2c0b8a8ce9c0/pc91612/proof.md) also obtains the local zero law in a logarithmic coordinate, including its supercritical line measure. The leading laws above are included for context. Here is a refinement for individual roots, uniform even in growing branch labels. The result uses our analytic amplitudes, so it requires no identification of coordinate conventions between the two proofs.

Fix an exterior $z$ in the sufficiently large region used above and any fixed $R<\infty$. Write $h(q)=\log(\theta(q)/\theta(z))$, with $h(z)=0$ and $a=h'(z)$. Choose one local branch $\ell(q)=\log(1-q)$, and set $B_j(q)=\ell(q)+2\pi i j$ for $j\in\mathbb Z$. On a sufficiently small fixed disk $|\Re B_j|>1$ for every $j$. For each pair of labels $(j,l)$ let

$$
 d=\log\!\left(\frac{B_j(z)}{n A(z)\theta(z)^m}\right)+2\pi i l,\qquad
 H_j(q)=\log\!\left(\frac{B_j(q)A(z)}{B_j(z)A(q)}\right),\qquad H_j(z)=0 .
$$

The first log uses any single deterministic choice at the center. For all $m$ sufficiently large, uniformly in $n\ge1$ and labels with $|d|\le R$, there is a simple zero with

$$
 q=z+\frac{d}{ma}+
 \frac1{m^2}\left(\frac{d\,H_j'(z)}{a^2}
 -\frac{d^2 h''(z)}{2a^3}\right)+O_R(m^{-3}).
$$

In fact its displacement differs by $O_R(\rho^m/m)$, for a fixed $\rho<1$, from the convergent power series evaluated at $s=1/m$ solving
$$
 h(z+y)=s[d+H_j(z+y)],\qquad y(0)=0 .
$$
The coefficients use the **actual** detuning $d$ at each width. No rate of convergence or phase convergence for that parameter is assumed. Every root with $m|q-z|$ bounded is obtained with a bounded detuning. At very large $n$ neighboring labels may be closer than the truncation error. Uniqueness here is per logarithmic equation.

To prove this, write the exact finite splitting from the preceding proof as
$F_{m,n}=nA\theta^m(1+E_m)+J_{m,n}$. On a fixed disk about $z$ the relative pole remainder $E_m$ and the additive end correction $J_{m,n}$ are both $O(\rho^m)$ by the cost bound and the simple pole expansion, increasing $\rho$ slightly to absorb $m$. The bounds also hold for their derivatives on a smaller disk. The equation $F_{m,n}=B_j$ therefore becomes exactly
$$
 h(q)=m^{-1}\left[d+H_j(q)+
 \log(1-J_{m,n}(q)/B_j(q))-\log(1+E_m(q))\right]
$$
for one $l$, with the two error logs taken near zero. Conversely exponentiating reverses the calculation. All $H_j$ vanish at the center and have uniformly bounded derivatives there and on a common smaller disk, by $B'_j/B_j=\ell'/B_j$. Composing the right side with the local inverse of $h$ gives a contraction on a small closed disk about $z$ with Lipschitz bound $O_R(1/m)$ and image within $O_R(1/m)$ of $z$. Its unique solution is simple since $h'$ stays separated from zero. Distinct labels cannot give the same solution by the exact equations. Conversely the displayed equation at any microscopic root gives bounded $d$ by $h(z)=0$. Deleting the two error logs moves the fixed point by at most $O_R(\rho^m/m)$. The same contraction for this reduced equation works for complex $|s|<s_R$ with a common radius independent of $j,d$. Holomorphic iteration gives the asserted convergent series with a uniform Taylor remainder. Matching its first two coefficients proves the formula.
