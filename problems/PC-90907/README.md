# PC-90907 · A surface free-energy test for the susceptibility threshold

**Partial answer.** For the spin-boson kernels under the assumptions in the question I obtain $\alpha_\chi=\lambda_0^2/2$. Thus, for these kernels, the two open equalities in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090907/) are equivalent. For nonincreasing kernels on the positive half-line with $g(t)\ge c_0(1+|t|)^{-a}$ for some $1<a<2$, Section 6 also proves $\alpha_\chi=\alpha_{\rm LRO}$. The inverse-square endpoint is not covered by that step. I also give a finite-window criterion for $\alpha_\chi$ for general nonnegative even continuous integrable kernels. The telegraph rate is one unless explicitly varied. Section 5 proves the threshold statement for spin-boson kernels via bulk sharpness. Sections 2–3 also give explicit rates for kernels satisfying the extra two-sided comparison $c(1+|t|)^{-1-s}\le g(t)\le C(1+|t|)^{-1-s}$ with $0<s\le1$.

The spin-boson inputs are [Betz, Hinrichs, Kraft and Polzer, Lemma 3.1 and Proposition 3.6](https://arxiv.org/abs/2501.19362). Compare [Hinrichs and Polzer, Proposition 5.10](https://arxiv.org/abs/2511.02867), which bounds the overlap cost **above** by a weighted correlation integral. Below, varying the coupling gives a lower bound in the opposite direction at a slightly larger coupling. The cut estimate uses [Duminil-Copin and Tassion, proof of Lemma 2.7](https://arxiv.org/abs/1502.03050) and the telegraph discretization as in [Hasler, Hinrichs and Siebert](https://arxiv.org/abs/2104.03013).

## 1. Finite-window characterization

For a free interval $I$ write $C_I(u,v)=\langle X_uX_v\rangle_I$ at coupling $\alpha$, $C_R(x)=C_{[-R,R]}(0,x)$ and $C_\infty(x)=\lim_{R\to\infty}C_R(x)$. Domain and coupling monotonicity follow from Griffiths inequalities. The susceptibility in the question equals $\int_{\mathbb R}C_\infty(x)\,dx$, finite or infinite. The upper bound follows by enlarging the interval. The lower bound follows by averaging over centers at distance at least $R$ from either end and integrating displacements $|x|\le R$ there, then increasing $R$.

Set $G(u)=\int_u^\infty g(v)\,dv$ for $u\ge0$. The test is
$$
 B_\alpha(R)=2C_R(R)+2\alpha\int_{-R}^R C_R(x)
                  \big(G(R-x)+G(R+x)\big)\,dx .
$$
Then
$$
 \chi(\alpha)<\infty\quad\Longleftrightarrow\quad
 \text{there is an }R>0\text{ with }B_\alpha(R)<1.                     \tag{1}
$$
Such a test gives $\chi(\alpha)\le2R/(1-B_\alpha(R))$.

To see sufficiency, start in a larger finite free interval containing the test interval $S=[-R,R]$ and the origin. For $z$ outside $S$ the finite-graph backbone inequality at zero field, before the infinite-volume step in the cited lemma, passes to
$$
 C_I(0,z)\le \sum_{x=\pm R} C_R(x) C_I(x,z)
 +2\alpha\int_S dx\int_{I\setminus S}dy\, C_R(x)g(x-y)C_I(y,z).
$$
Indeed the exact sampled telegraph chain on mesh $h$ has nearest coupling $\operatorname{arctanh}(e^{-2h})$. The double integral adds $2\alpha h^2g(x-y)$ per distinct unordered pair. The two crossing nearest bonds have hyperbolic tangents tending to one, giving the first term. All other crossing bonds give the Riemann integral. On a fixed interval the weights are bounded, the paths have finitely many jumps almost surely, and the two-point functions converge also at moving mesh sites approaching fixed times since a deterministic time is almost surely a continuity point. Dominated convergence on piecewise-constant cells suffices. The mesh may include both endpoints of $S$ with the outer endpoints rounded. No pointwise sampling of an infinite tail is required.

Integrate in $z$, bounding the inside part by $2R$. To avoid dividing an infinite susceptibility, use the supremum of the integrated correlations over centers and intervals of length at most $M$. It is at most $M$. Near an endpoint one uses the intersection of the test interval with the actual interval in the same cut inequality. There are fewer crossing nearest bonds, and each internal correlation is at most $C_R$ by domain monotonicity. Thus, denoting the supremum by $S_M$, we have $S_M\le2R+B_\alpha(R)S_M$. Let $M$ increase.

Conversely finiteness gives a sequence $R\to\infty$ with $C_\infty(R)\to0$. The integral in $B$ tends to zero by dominated convergence using $2G(0) C_\infty(x)$. This proves (1). The strict inequality persists on a neighborhood in coupling by finite-volume continuity.

## 2. Cost of a divergent susceptibility in finite intervals

Suppose $\chi(\alpha)=\infty$. Fix $L$ and put $X_L(r)=\int_0^r C_L(x)\,dx$ for $r\le L$. For every $1\le r\le L$ we have
$$
 X_L(r)\ge\frac{r}{2+8\alpha H(r)},\qquad
 H(r)=\int_0^r G(u)\,du=\int_0^\infty \min(r,u)g(u)\,du.             \tag{2}
$$
Indeed integrate $1\le B_\alpha(R)$ over $0<R<r$. Use $C_R(x)\le C_L(x)$ and evenness. For $0\le x\le R$, both kernel tails are at most $G(R-x)$. Interchanging the two integrations gives (2). Importantly this is a statement inside one *finite* free interval at every smaller scale.

For the displayed power tails $H(r)\lesssim r^{1-s}$ for $s<1$, or $\lesssim\log(2+r)$ for $s=1$. Therefore
$$
 \int_0^L xg(x)C_L(x)\,dx\ \ge\
 \begin{cases}
 c_\alpha\log L-O(1), &0<s<1,\\
 c_\alpha\log\log L-O(1), &s=1 .
 \end{cases}                                                       \tag{3}
$$
For $x\ge1$ use $xg(x)\gtrsim x^{-s}$ and integrate by parts against $dX_L$. The lower endpoint costs at most a constant. The remaining integral dominates $s\int_1^L x^{-s-1}X_L(x)\,dx$. This avoids any monotonicity assumption on the spatial dependence of $C_L$.

## 3. Gluing two intervals and varying the coupling

Write $Z_a(T)$ for the telegraph partition function with interaction coefficient $a$ on an interval of length $T$. Put
$$
 F_T(a)=\log Z_a(2T)-2\log Z_a(T).
$$
Removing all cross interactions at the midpoint gives precisely the product of the two partition functions: the halves are conditionally independent given the midpoint spin and both conditional normalizers are spin independent. Differentiating in $a$ on finite intervals, the terms from each internal half minus its standalone counterpart are nonnegative by domain monotonicity. Cross terms have both orientations. Consequently for $a\ge\alpha$,
$$
 F_T'(a)\ge 2\int_0^{T/2} xg(x)\,C_{T/2}(x)\,dx.                       \tag{4}
$$
Indeed at separation $x$ the earlier time ranges over $[-x,0]$. A centered interval of radius $T/2$ about this earlier time fits in $[-T,T]$ and contains both times. Reduce coupling to $\alpha$ inside it. This proves (4), with no interchange of infinite-volume differentiation and a limit.

Since $F_T(0)=0$ and the derivative is nonnegative, (3)–(4) imply for any fixed $b>\alpha$ that $Z_b(2T)/Z_b(T)^2$ grows at least as a positive power of $T$ in the sub-Ohmic case and of $\log T$ in the Ohmic case. For the spin-boson representation, a positive vacuum overlap at $\lambda=\sqrt{2b}$ would instead give a finite limit $1/\rho(\lambda)$ by the spectral theorem after multiplying $Z_b(T)$ by $e^{TE_\lambda}$. Thus divergent susceptibility at $\alpha$ rules out the ground state at any strictly larger coupling parameter. The opposite bound $\alpha_\chi\le\lambda_0^2/2$ is the one in the question. Taking intermediate couplings proves equality. No conclusion at the critical point is needed for this power-law argument.

The same reasoning works outside pure power laws whenever a positive decreasing differentiable minorant $w(x)\le xg(x)$ on $[1,\infty)$ satisfies
$$
 \int_1^\infty\frac{x[-w'(x)]}{1+H(x)}\,dx=\infty .
$$
I have not shown this from the lower tail assumption alone.

## 4. A small-coupling normalization check

In the finite mesh expansion, regard nearest bonds and the added interaction as parallel edges. The high-temperature expansion bounds a two-point function by the sum of simple path weights: remove a path from an odd subgraph and bound its remaining even-subgraph sum by the full even partition sum. A simple nearest-neighbor run between given vertices has weight $e^{-2h|i-j|}$. Drop self-avoidance across runs. A path with $k$ added bonds has $k+1$ runs, including possible empty runs. Their row sums are bounded by $\coth h$, and the added-bond row sum on a fixed interval of length $T$ is at most $2\alpha h^2\sum_{0<|j|\le T/h}g(jh)$. Thus after multiplying by mesh length and taking the fixed-volume limit,
$$
 \chi(\alpha)\le\frac{1}{1-2\alpha\|g\|_1}\quad\text{if }2\alpha\|g\|_1<1.
$$
The factor $h\coth h$ tends to one. This check does not extend the one-sided order result.

## 5. Removing the power-law restriction for spin-boson kernels

Here is a different argument for the needed divergence in (4) at couplings strictly above $\alpha_\chi$. It works for any nonincreasing $g$ on the positive half-line satisfying the assumptions of the question, including all the spin-boson kernels there. It also identifies the *centered bulk* ordering threshold. It does not transport the order parameter to a free endpoint.

### 5.1 A path in coupling space with bounded mesh cost

Fix $0<\alpha<b$ with $\chi(\alpha)=\infty$. On a mesh of spacing $d$ in $[-L,L]$, use a physical field $h>0$ (lattice field $hd$) and follow the path
$$
 0\le u\le U,\quad r=e^{-u},\quad a=\alpha e^u,\quad
 J_{ij}=\mathbf 1_{\{|i-j|=1\}}\operatorname{arctanh}(e^{-2rd})
          +2ad^2 g(d|i-j|),\quad i\ne j .
$$
Here $r$ is the telegraph rate. Take $U=\frac13\log(b/\alpha)$. Write $w_{ij}=\tanh J_{ij}$. Uniformly for small $d$,
$$
 \partial_u J_{ij}\ge c w_{ij},\qquad c=1/3 ,
$$
because the derivative of the first summand at a nearest bond is $rd/\sinh(2rd)$, while the derivative of the second summand equals itself. This avoids multiplying the entire divergent nearest coupling by an inverse temperature.

For the mesh box $\Lambda$, put $m_i=\langle\sigma_i\rangle_{\Lambda,h}$, $D_i=\operatorname{Cov}_{\Lambda,h}(\sigma_0,\sigma_i)$, $k=m_0/\max_{i\in\Lambda}m_i$ and
$$
 \phi(S)=\sum_{i\in S,j\in\mathbb Z\setminus S}w_{ij}\langle\sigma_0\sigma_i\rangle_{S,0},
 \qquad E=\sum_{i\in\Lambda,j\notin\Lambda} w_{ij}D_i.
$$
All infinite edge sums converge by monotonicity and integrability of $g$. The following finite-volume inequality is the weighted version of [Duminil-Copin and Tassion, Lemma 2.6](https://arxiv.org/pdf/1502.03050):
$$
 \partial_u m_0^2\ \ge\ 2ck\left[(1-m_0^2)\inf_{0\in S\subseteq\Lambda}\phi(S)-E\right].       \tag{5}
$$
In detail, apply their Claims 1–2 and (2.10) to the two orientations before summing over edges. In two independent sourceless currents with ghost field, let $A$ be the set disconnected from the ghost in their union. For each unordered internal edge the derivative of $m_0$ with respect to its coupling is bounded below by the sum over both orientations $(i,j)$ of
$$
 \sum_{S:\,0,i\in S,\ j\notin S}
   \mathbb P(A=S)\langle\sigma_0\sigma_i\rangle_{S,0}/m_j.
$$
These are disjoint orientations in the switching decomposition. Apply the slope bound before summing and multiply by $2m_0$. Complete the internal cut sum to $\mathbb Z$ with weights $w$, then subtract the missing exterior. The same switching identity as in their (2.11) gives
$\mathbb P(0\in A)=1-m_0^2$ and
$\sum_{S:\,0,i\in S}\mathbb P(A=S)\langle\sigma_0\sigma_i\rangle_{S,0}=D_i$.
This proves (5). In particular the exterior pays $w$, even on a nearest bond.

### 5.2 The infimum and the boundary error

At every fixed $L$, $\liminf_{d\downarrow0}\inf_{0\in S\subseteq\Lambda}\phi(S)\ge1$, uniformly in $u$. It suffices to check $u=0$ by Griffiths monotonicity. Otherwise some possibly disconnected sets $S_d$ have $\phi(S_d)\le 1-\epsilon$ along a sequence. On *any* finite mesh interval apply the finite cut inequality of Section 1 using a translate of $S_d$ intersected with that interval, centered at each possible start site. The translated cut coefficient cannot increase under this intersection when only target edges in the interval count. The maximal two-point row sum times $d$ is at most
$d|S_d|/\epsilon\le(2L+d)/\epsilon$.
Pass first to a fixed physical interval along the sequence, then let the interval grow. This contradicts the divergent susceptibility. No continuum limit of the shapes $S_d$ is taken.

At fixed $h>0$, take $d\downarrow0$ before $L\to\infty$. These limits give $k\to1$ since $k$ is between the ratio of center magnetizations in boxes of radii $L$ and $2L$ and one. The continuum center magnetization has a positive limit $M(u,h)$ by domain monotonicity and positivity in a fixed interval. We now show $E\to0$ in the same iterated sense. GHS concavity with respect to the positive field, first over the whole box and then only in a boundary strip $B$ of fixed width $R$, gives
$$
 d\sum_{i\in\Lambda}D_i\le 1/h,\qquad
 d\sum_{i\in B}D_i\le [m_0(\Lambda)-m_0(\Lambda\setminus B)]/h.
$$
Indeed turning off the field in the strip leaves at least the center magnetization of the smaller box by Griffiths monotonicity. The strip bound vanishes in the two limits. For the added interaction use $w_{ij}\le\mathbf 1_{\{|i-j|=1\}}+2ad^2g(d|i-j|)$. The $g$ term from the strip vanishes by the bounded mesh sum $d\sum_{j\ne0}g(d|j|)\le\|g\|_1$. Away from the strip the same term is bounded by $4a G(R-2d)/h$ for $d<R/2$, which can be made arbitrarily small by increasing $R$.

Only two endpoint covariances remain. Griffiths monotonicity gives
$\langle\sigma_i\sigma_j\rangle\ge e^{-2rd|i-j|}$, so
$|D_i-D_j|\le2(1-e^{-2rd|i-j|})\le4rd|i-j|$.
Average each endpoint over a strip of any fixed small positive width, use the vanishing strip integral and finally shrink that width. Thus the endpoint errors vanish too.

Integrate (5) from $0$ to $U$. One can truncate the infimum above at one, use the ratio of the center magnetizations for the positive term and replace $k$ by one in the subtracted error. The estimate $E\le2+2a\|g\|_1/h$ allows both limits under the error integral by the reverse Fatou bound. With monotonicity in $u$, this gives
$$
 M(U,h)^2\ \ge\ 2cU[1-M(U,h)^2].
$$
Under $t'=rt$ the final process has unit rate, field $h/r$ and kernel $a r^{-2}g(|t'|/r)\le b g(|t'|)$. Thus for unit rate at $b$ the positive-field infinite-volume magnetization, even as the field decreases to zero, is at least $\sqrt{2cU/(1+2cU)}$.

### 5.3 Returning to zero-field free correlations

Write $C_{b,h}$ for the translation-invariant bulk two-point function, formed by increasing free intervals at physical field $h\ge0$ and unit rate. Let $p(b,h)$ be the limiting log partition function per unit length. To justify its existence, first at $b=0$ the two-state tilted generator gives $p(0,h)=\sqrt{1+h^2}-1$. At every $b$ the finite-volume derivative in $b$ per length converges to
$$
 I(b,h)=\int_\mathbb R g(x) C_{b,h}(x)\,dx .
$$
For each fixed displacement this follows by squeezing the bulk average between centered finite and infinite correlations as in Section 1. Integrability of $g$ supplies domination. Integrate from $0$ to $b$ to obtain the pressure. At each differentiability point in $b$ its derivative is $I(b,h)$ by convexity. More generally the limiting finite-volume derivative is a subgradient.

Since $|p(b,h)-p(b,0)|\le h$, at every differentiability point of $p(\cdot,0)$, the subgradient bounds by secants imply $I(b,h)\to I(b,0)$ as $h\downarrow0$. For such $b>\alpha$ the positive-field correlations dominate both the zero-field free correlations and the square of the magnetization. By positivity of $g$ and the integral identity, we get
$$
 C_{b,0}(x)\ge 2cU/(1+2cU)
$$
almost everywhere, hence everywhere by the same spatial continuity estimate used for the strip. For every other $b>\alpha$ take differentiability points increasing to $b$ and use coupling monotonicity. This proves centered bulk order for every $b>\alpha_\chi$.

Finally, given $b'>b>\alpha_\chi$, apply (4) with $b$ as its lower coupling and integrate to $b'$. The integral on its right diverges by monotone convergence, the centered bound and $\int_0^\infty xg(x)\,dx=\infty$. Thus $F_T(b')\to\infty$. For the spin-boson kernels this proves $\lambda_0^2/2\le\alpha_\chi$ by the same overlap argument as in Section 3. With the known reverse inequality this gives equality throughout the stated spin-boson class. The two-sided power comparison in Section 2 is only used for the more explicit finite-size rates.

## 6. One-sided order for tails strictly heavier than inverse square by a power

Assume in addition to Section 5 that
$$
 g(t)\ge c_0(1+|t|)^{-a},\qquad 1<a<2 .
$$
Then $\alpha_{\rm LRO}=\alpha_\chi$. This includes the usual sub-Ohmic family with the stated tail. Here is a proof inside finite boxes, uniform in the mesh. It adapts the fixed buffer and sprinkling arguments of [Berger, Johansson and Öberg, Lemma 2 and Appendix A](https://arxiv.org/pdf/2512.17451v2) for the discrete Dyson model. We replace the infinite-cluster input by the centered two-point bound of Section 5. A two-ended sequence of shells then gives an endpoint estimate without exchanging percolation and mesh limits.

### 6.1 Graph comparison

Choose $\alpha_\chi<b_0<b_1<b$. Use spacing $d=1/m$ with $m$ a positive integer. Count mass by $d$ per site. Use free zero-field Ising random clusters with cluster weight 2 and edge odds $e^{2J}-1$ at coupling $J$ from Section 5 with rate one. Indeed, expanding each edge factor as $e^{-J}[1+(e^{2J}-1)\mathbf1_{\sigma_i=\sigma_j}]$ leaves an independent symmetric sign on each component. The two-point function equals the probability of connection.

Increasing a coupling from $J$ to $J+\Delta J$ dominates keeping the old graph and independently adding an edge with probability $1-e^{-\Delta J}$, simultaneously on all pairs. To check this, update one edge at a time in the old, independent and larger graphs, preserving the union inclusion. With the tested edge deleted the conditional closed probability in a cluster graph is $e^{-2J}$ for already connected ends and $2/(1+e^{2J})$ otherwise. If the ends are connected in the larger graph its closed probability is at most the old closed probability times $e^{-2\Delta J}$. Otherwise both are disconnected and the ratio of closed probabilities is at most $e^{-\Delta J}$. Hence sample the first two updates independently and couple the third so closure there implies closure in both. Starting with empty graphs and taking stationary marginals proves the comparison. The same update rule gives domain monotonicity, including domination of independent free subintervals by their union with all edges restored.

For a parameter increase $\Delta b$, the added edges have $\Delta J=2\Delta b\,d^2g(x-y)$. Between disjoint old-graph sets of masses $u,v$ at pairwise distances at most $R$, the probability of missing all added edges is at most
$$
 \exp[-2c_0\Delta b\,uv/(1+R)^a].                                    \tag{6}
$$

### 6.2 Large connected sets with a fixed buffer

Choose $a/2<\gamma'<\gamma<1$. By Section 5 the centered infinite-volume correlation at $b_0$ is bounded below by some $\theta>0$. For a large integer $M$ take a central half-open interval of length $M$ and allow connections within the interval enlarged by an integer $L$ on both sides. For each fixed $M$, by first taking $L$ sufficiently large, then $d$ sufficiently small, the expected sum of squared masses of the intersections of components with the central interval is at least $\theta M^2/2$. This follows by summing the two-point functions and taking the fixed-volume mesh limit followed by the volume limit. The sum is at most $M$ times the largest such mass. Thus with probability at least $p=\theta/4$ the largest mass is at least $\theta M/4\ge M^\gamma$.

Let $M_0=M$, $c_n=\lceil A(n+1)^r\rceil$, $M_n=c_nM_{n-1}$ for $n\ge1$. Take $r(1-\gamma)>1$, then $A$ large so $\sum_{n\ge1} c_n^{\gamma-1}<p/4$. Increase the interaction coefficient by $\delta_n=(b_1-b_0)2^{-n}$ at step $n$. Call an interval of length $M_n$ good when it contains mass at least $M_n^\gamma$ connected using its buffer of the **same** width $L$. Write $P_n$ for its probability in that enlarged free box after step $n$.

Each child's enlarged interval is contained in the parent's enlarged interval. Before sprinkling, the expected fraction of good children is at least $P_{n-1}$ by monotonicity. Therefore with probability at least $P_{n-1}-c_n^{\gamma-1}$ that fraction is at least $c_n^{\gamma-1}$, since it is at most one. Independence is unnecessary. In each good child choose a connected mass witness, counting only the sites in its core. The cores are disjoint. By (6) the probability of failing to link all chosen witnesses pairwise is at most
$$
 c_n^2 \exp[-C\delta_n M_{n-1}^{2\gamma-a}/c_n^a].
$$
The resulting connected mass suffices. The sum of these last bounds can be made less than $p/4$ by choosing $M$ sufficiently large **before** choosing $L$. Indeed $2\gamma-a>0$ and the product of the $c_i$ grows faster than exponentially, giving a summable majorant already at $M=1$. This proves $P_n\ge p/2$ for every $n$. In particular a standalone free block of length $B_n=M_n+2L$ at $b_1$ has a component of mass at least $M_n^\gamma$ with probability at least $p/2$, uniformly at all sufficiently fine meshes.

### 6.3 Two ends of a long interval

Fix a large integer $R_0$ and put $R_j=2^j R_0$. In a shell of length $R_j$ fit $(j+1)^2$ independent blocks, each of the largest length $B_n\le R_j/(j+1)^2$. For all $j\ge0$ we can ensure
$$
 M_n^\gamma\ge R_j^{\gamma'} .
$$
Indeed the allowance tends to infinity uniformly in $j$ as $R_0$ grows. Maximality and $n=O(\log R_j)$ give $M_n\ge C R_j/[(j+1)^2(1+\log R_j)^r]$ once the allowance exceeds $4L$. Logarithmic losses are absorbed by $\gamma-\gamma'$. The probability of finding a suitable component is at least $1-(1-p/2)^{(j+1)^2}$. The product of these bounds over all $j$ is strictly positive.

On the mesh between $0$ and a large integer $t$, reserve the sites in $[0,1)$ and $(t-1,t]$ at the ends, and fit successive shells $j=0,\ldots,J$ inward from both ends. Use the largest $J$ with $2+2\sum_{j=0}^J R_j\le t$ and leave any middle gap unused. Start with disjoint free blocks at $b_1$, forgetting interblock edges, and use just the telegraph nearest bonds on the two unit intervals. Each end interval has $m$ sites, so its probability of being completely connected is $e^{-2(1-d)}\ge e^{-2}$. Both sides have successful shells with probability bounded below uniformly in $J$. Choose one witness per shell using only these initial graphs.

Use the independent sprinkling from $b_1$ to $b$ to connect consecutive witnesses, the two innermost witnesses to each other, and each unit interval to its first witness. All are distinct sets of edge pairs. Conditional on the initial choices their successes are independent. Each end connection has a fixed positive lower bound by (6). The failure probability between levels $j$ and $j+1$ is at most $\exp[-C'R_j^{2\gamma'-a}]$ because the span is at most $3R_j$. The center connection satisfies the same bound at $J$ with a possibly smaller constant, since maximality of $J$ bounds the span by $8R_J+2$. These failure bounds are summable and strictly below one. The product of the success bounds is therefore uniformly positive.

We have proved a lower bound on the free correlation of the two **endpoints** on $[0,t]$, independent of the large integer $t$ and the fine mesh. For bounded $t$ use $e^{-2t}$. Take the mesh limit separately at each integer $t$. For arbitrary real $s\ge0$ use $t=\lceil s\rceil$ and Griffiths in $[0,t]$ to bound the correlation from 0 to $s$ below by the endpoint correlation times $e^{-2|s-t|}$. Enlarging the right end can only increase correlations. This proves the one-sided claim at every $b>\alpha_\chi$. The reverse threshold inequality follows from integrability below $\alpha_\chi$.

## What remains

At $a=2$ there is no room to choose $\gamma'<\gamma<1$ with $2\gamma'>a$. The one-sided threshold remains open here for the Ohmic tail, and the argument does not resolve the full question for general nonmonotone kernels. The bulk result in Section 5 needs neither the power lower bound of Section 6 nor the passage to endpoint order.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) enumerates finite-grid configurations, verifies both cut and gluing inequalities, checks the self-energy correction for a shared site, compares the integrated tail to analytic values and tests (5) at four path parameters by enumerating all 256 cuts containing the origin on nine sites. For this finite check both the exterior cut and the error use the same truncated list of exterior vertices. A five-site enumeration also compares spin and cluster correlations and evaluates the law of the independent-edge union by subset inversion. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
