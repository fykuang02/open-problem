# PC-13633 · Recovering two potentials from low Janossy sectors, and an entropy obstruction

Work in a bounded Borel set $\Lambda$ with Lebesgue measure. Use the unit Poisson probability $\Pi$ and maximize $-D(P\Vert\Pi)$. Write $h=\rho\otimes\rho\,G_2$ for the ordered second factorial density. A hard core of diameter $D_0>0$ bounds the number of points by a finite $M$. All function identities below are almost everywhere. Use versions of $G_2$ equal to zero on the core and on pairs involving zero parent intensity.

**Positive result.** Suppose the larger data $(\bar\rho,\bar h)$ have a witness $\bar P$ with $D(\bar P\Vert\Pi)<\infty$. For any measurable $0\le t(x)<1$ on $\{\bar\rho>0\}$, take $\rho=t\bar\rho$ and $h=(t\otimes t)\bar h$. There is a unique finite-entropy maximizer for the target data. It is a one- plus two-body Gibbs law with genuine measurable potentials. Its potentials are uniquely recovered on the active sets. If $t\le1-\delta$ for some $\delta>0$, they are integrable against the respective prescribed moments and unique among Gibbs solutions with this integrability.

**Obstruction.** Even a bounded parent intensity and finite $\int\bar h\log^+\bar h$ do not suffice for a finite-entropy realization of the *thinned* data. Section 4 constructs a hard-core example with $t=3/4$ and at most three particles where every feasible law has $D(P\Vert\Pi)=\infty$. Both prescribed moment densities themselves have finite entropy integrals. Thus finite entropy of an entire witness is a substantive condition. The example leaves open the possibility of Gibbs potentials with divergent entropy.

## 1. Existence and support at sizes zero through two

Thin the parent independently using $t$, extended by zero off its active set. Call the resulting witness $W$. The same kernel sends $\Pi$ to Poisson of intensity $t$ whose density relative to $\Pi$ is at most $\exp(|\Lambda|)$. By data processing and this upper bound,

$$
 D(W\Vert\Pi)\le D(\bar P\Vert\Pi)+|\Lambda|.
$$

In each sector use Janossy densities $w_m$ relative to $dx_1\cdots dx_m/m!$ with symmetric integration over ordered tuples. The vacuum weight $w_0$ is positive. For $i=1,2$, $w_i$ is positive exactly on the positive set of the corresponding target factorial density. Indeed, for any ordered selection of $i$ retained points, the conditional probability of deleting all other parent points is strictly positive by finiteness and strict thinning. This proves equivalence of the two measures on selected tuples. Under uniform slack,

$$
 w_1\ge\delta^{M-1}\rho,\qquad w_2\ge\delta^{M-2} h
$$

for the sectors present. Here and below absent sectors can simply be omitted.

Minimize $D(P\Vert\Pi)$ over the target constraints. For clarity, all laws with finite objective have densities in $L^1(\Pi)$ supported on the hard-core configurations with at most $M$ points. Bounded relative entropy gives uniform integrability by superlinear growth. Weak $L^1$ compactness gives a minimizer, since moment tests by bounded functions on sites and pairs are bounded observables on this support, and entropy is convex and weakly lower semicontinuous. Strict convexity gives uniqueness. Denote this law by $Q$, with Janossy densities $q_m$.

One has $D(W\Vert Q)\le D(W\Vert\Pi)-D(Q\Vert\Pi)$. Indeed the entropy difference between the weighted average of $Q,W$ entropies and the entropy of $Q_s=(1-s)Q+sW$ equals

$$
(1-s)D(Q\Vert Q_s)+sD(W\Vert Q_s),
$$

where here entropy means the objective $D(\cdot\Vert\Pi)$. Use minimality at $Q$, divide by $s$ and take $s\downarrow0$ with lower semicontinuity. In particular $W\ll Q$, so the vacuum, singleton and pair sectors of $Q$ have the same positivity sets just obtained for $W$. No realization can use a point or pair outside the prescribed positive sets, by testing its factorial moments there.

## 2. Local moment-preserving variations

Call an $m$-tuple allowed if every point has $\rho>0$ and every pair has $h>0$. For $3\le m\le M$ consider on an allowed tuple $X$ the following signed combination of unit configuration masses.

$$
 H_X=\delta_X-\sum_{\{i,j\}}\delta_{\{x_i,x_j\}}
 +(m-2)\sum_i\delta_{\{x_i\}}-\binom{m-1}{2}\delta_\varnothing .
$$

It annihilates total mass and every one- and two-body observable. Each pair cancels separately and each site has coefficient $1-(m-1)+(m-2)=0$.

Integrate $H_X$ against any bounded symmetric test density $f(X)\,dX/m!$ on the allowed domain restricted to $1/K\le q_1(x_i),q_2(x_i,x_j)\le K$ for all involved entries. The resulting perturbation has Janossy change $f$ in sector $m$ and bounded changes in sectors $0,1,2$, by the finite volume and fixed $m$. The lower changes are supported where the original densities are bounded away from zero, with the vacuum handled by $q_0>0$.

If $q_m=0$ on a positive-volume allowed set, one such restricted set still has positive volume by increasing $K$. Use its indicator as $f$ and add a small positive multiple $s$ of the perturbation. The entropy objective in sector $m$ changes by a strictly positive constant times $s\log s$ plus $O(s)$. The lower changes cost $O(s)$, contradicting minimality. Thus $q_m>0$ on allowed tuples.

Restrict further to $1/K\le q_m\le K$. Both signs are now feasible for sufficiently small changes. Differentiation is justified on bounded positive density ranges. The constant derivative terms cancel by mass preservation. Testing against every such $f$ and then exhausting the allowed set gives

$$
 \log q_m(X)=\sum_{\{i,j\}}\log q_2(x_i,x_j)
 -(m-2)\sum_i\log q_1(x_i)
 +\binom{m-1}{2}\log q_0 .
$$

Consequently $q_m=q_0\exp(-\sum_i\phi_1(x_i)-\sum_{i<j}\phi_2(x_i,x_j))$ with

$$
 \phi_1(x)=-\log\frac{q_1(x)}{q_0},\qquad
 \phi_2(x,y)=-\log\frac{q_2(x,y)q_0}{q_1(x)q_1(y)} .
$$

Take $+\infty$ off the respective active sets. This convention excludes the core. The first three sectors force these formulas for any representation of the maximizing law. Interactions involving an already excluded site are immaterial. The proof never assumes the existence of a function-valued multiplier for the continuum constraints.

## 3. Integrability, uniqueness class and a condition on the input

Because $D(W\Vert Q)$ and $D(W\Vert\Pi)$ are finite, $\log(dQ/d\Pi)$ is absolutely integrable under $W$ by subtraction of log likelihood ratios. With uniform slack the lower bounds on $w_1,w_2$ now give integrability of $\log q_1$ against $\rho$ and $\log q_2$ against $h$. Also $\int h(x,y)\,dy\le(M-1)\rho(x)$. The claimed integrability of both potentials follows. Any Gibbs realization $P$ with this integrability has the same finite expectation of $\log(dP/d\Pi)$ under itself and $Q$, since the moments match and $Q$ uses only allowed configurations. Therefore $D(Q\Vert P)=D(Q\Vert\Pi)-D(P\Vert\Pi)\le0$, forcing equality of laws. Without uniform slack the existence proof and recovery for the maximizing law still hold. Uniqueness against arbitrary nonintegrable competitors is not asserted.

A useful sufficient condition for the parent hypothesis allows countably many cells. Suppose a measurable partition $C_i$ of diameter less than $D_0$ has $G_2$ constant on every distinct cell pair up to null sets. Put $m_i=\int_{C_i}\bar\rho$. Assume

$$
 \int\bar\rho\log^+\bar\rho<\infty,\qquad
 \sum_i m_i\log^+(1/m_i)<\infty
$$

with zero terms omitted. Keep the occupied cell set of any parent witness and resample independently within each occupied cell with density $\bar\rho/m_i$. There is at most one point per cell. Cell pair occupation probabilities equal $m_i m_j G_2(C_i,C_j)$, so both full moments are preserved, including the hard core. The Janossy density for occupied cells $I$ equals their joint pattern probability times $\prod_{i\in I}\bar\rho(x_i)/m_i$. The positive part of its log has finite expectation by the displayed bounds. This proves the finite-entropy hypothesis from data and mere realizability in this class.

## 4. A three-band obstruction

Take $D_0=1$ and three intervals of length $1/2$ separated by gaps greater than one. In each band put disjoint intervals of lengths $\ell_j=1/(2j^2)$ for integers $j\ge2$, in the same order. Unused volume will carry no points. Block $j$ consists of its three intervals. Define

$$
 m=2^j,\qquad B=2m,\qquad N=B^j.
$$

Take a largest common squared-norm layer of $\{0,\dots,m-1\}^j$ and encode each vector as a base-$B$ integer. The resulting $A\subset[0,N)$ has $|A|\ge m^j/(jm^2+1)$ by counting possible norms. There are no nonconstant solutions $a+b=2c$ in $A$. No carry occurs and the midpoint of distinct vectors on the same sphere lies strictly inside it.

Subdivide each interval in the block into $3N$ equal cells numbered from zero. Form the tripartite graph whose edges are the pairs from the following triples, one vertex in each band.

$$
 (i,i+a,i+2a),\qquad 0\le i<N,\quad a\in A.
$$

This is the progression-free triangle construction. Each edge determines its defining triple uniquely. Moreover any triangle has consecutive increments $a,b\in A$ and total increment $2c$ with $c\in A$, hence is one of those triples. There are exactly $N|A|$ triangles.

Give block $j$ probability $w_j=1/j^3$, with the remaining probability assigned to the vacuum. In the chosen block select a uniform listed triple and sample one independent uniform position in each of its cells. This is a hard-core parent. Its intensity is bounded by $3w_j/\ell_j$ within each band of the block, since each cell belongs to at most $|A|$ triples. On every active ordered cell pair,

$$
 \bar h=\frac{9w_j N}{\ell_j^2 |A|}.
$$

Its positive log is $O(j+\log j)$ by the layer bound and $\int_{\text{block } j\,\times\,\text{block }j}\bar h=6w_j$. Thus the parent and thinned first and pair densities have finite entropy integrals. Set $G_2=\bar h/(\bar\rho\otimes\bar\rho)$ on the active product and zero elsewhere.

Thin with $t=3/4$. In **any** realization of the resulting moments, the count $K_j$ in block $j$ satisfies $0\le K_j\le3$ and

$$
 E K_j=3tw_j,\qquad E\binom{K_j}{2}=3t^2 w_j.
$$

For these four possible counts, $3\mathbf1_{\{K=3\}}\ge 2\binom K2-K$. Hence a triple in that block has probability at least $t(2t-1)w_j=3w_j/8$. The pair zero sets require a graph triangle, and hard core leaves no room elsewhere for another point. Let $E_j$ be the event of exactly one such allowed triple and no other point. The events are disjoint and

$$
 \Pi(E_j)=e^{-|\Lambda|}N|A|(\ell_j/(3N))^3\le \ell_j^3/(27N).
$$

Coarse-grain into $E_2,\ldots,E_J$ and their complement. For large $j$ each relative entropy term is at least a positive constant times $w_j\log N$, using $P(E_j)\ge3w_j/8$. The complement contributes at least $-1/e$. As $\log N=j(j+1)\log2$, the lower bound diverges with $J$. This proves the obstruction.

There are even distinct realizations with these moments. In the independently thinned witness, one listed triple of cells has positive density for every retained subset. Integrate the Section 2 exchange over uniform positions in these three cells. A sufficiently small change of either sign keeps all the involved densities nonnegative. Thus if $-\infty$ objectives are admitted, entropy alone makes no selection here.

## Checks and source context

Run `python -I -B check.py` here with Python 3.10+ and compare [the recorded output](check_output.txt). The checks enumerate mass and observable cancellations for sizes 3 through 12, the four count inequalities, and all graph triangles in blocks 2 and 3. The convergence and divergence arguments above are analytic.

[PC-13633](https://openrsi.foundation/openrsi-physics/commons/p/PC-013633/) asks about [Kuna, Lebowitz and Speer, Theorem 6.1 and Section 7, question 3](https://arxiv.org/pdf/math-ph/0612075). [Navrotskaya, Section 2](https://arxiv.org/pdf/1406.7345) discusses hard cores and an integrability hypothesis in relation to the older grand-canonical inverse problem. No claim about the precise scope of the 1984 theorem is needed here. For the underlying Ruzsa–Szemerédi graph idea see [Wigderson, Asymmetric graph removal](https://ywigderson.math.ethz.ch/math/static/AsymmetricRemoval-Oxford.pdf). The use of the graph here is to separate entropy of prescribed moment densities from entropy of all realizing configurations.
