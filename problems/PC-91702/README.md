# PC-91702 · Face, edge and corner terms and a boundary central limit law

This is a partial answer to [Xiaotian Li's cubic Gaussian question #17960](https://github.com/OpenRSI-Foundation/physics-commons/issues/17960). Write $D_L=F_1-F_0$ with exactly the crossing bonds and fixed exterior specified there. Let $c_n$ count $n$-step nearest-neighbor self-avoiding walks from zero in $\mathbb Z^3$, $\mu=\limsup c_n^{1/n}$ and $p=\mathbb E\tanh(\beta|G|)$ for a standard normal $G$.

**Results.** If $\mu p<1$, there are constants $f,e,k,v$ and $\gamma>0$, depending on $\beta$, such that
$$
\mathbb E D_L=6L^2 f+24L e+24 k+O(e^{-\gamma L}),\qquad
\frac{\operatorname{Var}D_L}{6L^2}\longrightarrow v,\qquad
\frac{D_L-6L^2 f-24L e}{\sqrt6 L}\Rightarrow \mathcal N(0,v).
$$
In particular the requested limit is $f$. The sufficient range includes $5p<1$ since $c_n\le6\cdot5^{n-1}$. At **every** positive inverse temperature and all $L$ we have
$$
\operatorname{Var} D_L/(6L^2)\ge
\frac{\beta^2}{2}\mathbb P(|G|\le1)^{12}\operatorname{sech}^4(6\beta)>0.
$$
The hypothesis on $p$ is still needed here for convergence and the Gaussian limit.

## Local boundary responses

Write $g_b$ for a crossing coupling at inner endpoint $x_b$. Scale all crossing couplings by $s$ and keep internal couplings unchanged. By differentiation,
$$
D_L=\sum_{b\in B_L}Y_b,\qquad
Y_b=-g_b\int_0^1\langle\sigma_{x_b}\rangle_s\,ds .
$$
In any of the geometries below the radius-$r$ approximation $Y_b^{(r)}$ keeps spins within lattice distance $r$ of $x_b$, preserves the crossing fields of the **original** domain there, and deletes the internal bonds going out of this neighborhood. All these variables have absolute value at most $|g_b|$.

We need an estimate uniform over the geometry. Conditional on spins outside the neighborhood, only the outer layer can have new fields. The change of the root mean compared to the truncation is bounded by
$$
2\sum_{\pi}\prod_{\ell\in\pi}\tanh|\beta J_\ell|,
$$
summing over simple paths from the root up to first reaching the layer. Here is an elementary proof for arbitrary signs. Use the effective field $u$ equal to half the log of the plus/minus marginal odds. At a vertex, take the ratio of partition functions on its deletion with neighbor fields shifted by the incident couplings in opposite directions. Telescope one neighbor at a time. The resulting $u$ equals the local field plus a sum of terms
$\operatorname{arctanh}(\tanh(\beta J_\ell)\tanh u_\ell)$,
where $u_\ell$ is the effective neighbor field on the deleted graph with the other neighbor shifts at their intermediate values and the focal shift omitted. The shifts are identical in the two comparisons. For a difference $\delta$ of inputs, the maximum absolute output difference at fixed $|\delta|$ occurs for inputs $\pm|\delta|/2$ by the even, decreasing-in-magnitude derivative in absolute value. Thus the metric $\tanh(|\delta|/2)$ contracts by $\tanh|\beta J_\ell|$. Subadditivity of $\tanh$ for positive arguments permits summation. Stop the recursion with cost one at the layer and use $|\tanh u-\tanh v|\le2\tanh(|u-v|/2)$ at the root. Deletions enforce self-avoidance. Integration over outside spins cannot increase the bound.

For every fixed $q\ge1$ we consequently have
$$
\mathbb E|Y_b-Y_b^{(r)}|^q
\le 2^q \mathbb E|G|^q\sum_{n\ge r}c_n p^n
\le C_q e^{-\delta r}.
\tag{1}
$$
Indeed the mean difference divided by two is at most one, the crossing Gaussian is independent of internal bonds, and individual paths use distinct edges. Constants below may decrease the positive exponential rate. This comparison also shows the truncated responses are Cauchy in each finite $L^q$ in infinite geometries. We use their limits without assuming a half-space Gibbs selection. Responses in two domains with matching radius-$r$ neighborhoods, including physical boundary fields, can be coupled to differ by $O(e^{-\delta' r})$ in $L^2$ using the same local couplings.

## Mean and the corner coefficient

Focus on one designated face, with inward normal coordinate nonnegative and two tangential coordinates. Take $f$ to be the expected crossing response on the half-space with this face alone. In the right-angle wedge with one extra perpendicular face at tangential distance $i\ge0$ set its mean on the designated face to $f+A_i$. In the octant with two perpendicular faces at distances $i,j\ge0$ write the analogous mean as $f+A_i+A_j+B_{ij}$. Each physical crossing edge, including at edges and corners, has a separate Gaussian. Signed permutations and translations give the same constants on all six faces.

Comparing a wedge with the half-space gives $|A_i|\le C e^{-c i}$. Comparing the octant with the wedge that retains the closer wall, then subtracting the farther wall term, gives $|B_{ij}|\le C e^{-c\max(i,j)}$. At distance zero use the moment bound. At positive distance take the matching radius one less than the omitted distance. Define
$$
e=\sum_{i\ge0}A_i,\qquad k=\sum_{i,j\ge0}B_{ij}.
$$
At face coordinates $(a,b)$ ranging from $0$ to $L-1$, put $i=\min(a,L-1-a)$ and $j=\min(b,L-1-b)$. Replacing the cube by the octant retaining just these two closest tangential walls changes the mean response by $O(e^{-c'L})$, since the remaining walls are at least $(L-1)/2$ away. On summing, each $A$ sequence in one tangential direction contributes $2Le$ up to exponentially small error. The $B$ array contributes $4k$ to this precision. Indeed the multiplicity per distance is two except for the single midpoint in odd lengths, and the lost tails and midpoint discrepancies are exponentially small after any fixed polynomial factors. This proves the mean formula, counting corners once per incident face.

## Surface variance

Two truncated responses are independent when their centers have distance greater than $2r+2$. Taking $r$ a third of the separation up to integer rounding, (1) and Cauchy–Schwarz bound the covariance by $C e^{-c\,{\rm dist}}$, uniformly in the cube and in the half-space. Let $Y_z^H$ denote the half-space response indexed by $z\in\mathbb Z^2$ along the boundary. Then
$$
v=\sum_{z\in\mathbb Z^2}\operatorname{Cov}(Y_0^H,Y_z^H)
$$
is absolutely convergent. To see convergence of the scaled variance, restrict the double sum to pairs at distance at most $M$. The discarded part per boundary edge tends uniformly to zero as $M\to\infty$, since the count at distance $d$ is at most $C(1+d)^2$. For fixed $M$, omit from each face a strip of width $\lceil\sqrt L\rceil+M$ around its rim. This costs $o(1)$ per boundary edge. At all remaining centers, the pairs in question are on the same face and their local laws can be coupled to the corresponding half-space pair with $L^2$ error exponentially small in $\sqrt L$. Take $L\to\infty$ first, then $M\to\infty$.

For strict positivity use the independent orthonormal coordinates $(g_b^2-1)/\sqrt2$. Twice integrating by parts,
$$
\mathbb E[(g_b^2-1)D_L]
=\mathbb E[\partial_{g_b}^2F_1]=-\beta\,\mathbb E[1-\langle\sigma_{x_b}\rangle_1^2].
$$
The variance inside is at least the thermal expectation of the conditional variance given all other spins. Whenever all six incident Gaussian magnitudes are at most one, the latter is at least $\operatorname{sech}^2(6\beta)$. This includes sites with more than one crossing field. Bessel's inequality gives the all-temperature bound. The same argument in the interpolation parameter, with one integration by parts, yields $\mathbb E D_L/(6L^2)\le -(\beta/2)\mathbb P(|G|\le1)^6\operatorname{sech}^2(6\beta)$.

## Gaussian limit

Choose $r=\lceil A\log L\rceil$ with $A$ sufficiently large that the sum of the $L^2$ norms of all truncation errors is $o(L)$ by (1). The centered truncated sum divided by $\sqrt 6 L$ has limiting variance $v$. Connect crossing edges whose centers have distance at most $2r+2$. This is a dependency graph of maximum degree $O((1+r)^3)$. For each fixed order $j\ge3$, the joint cumulant vanishes on a disconnected tuple by independence and the logarithm of the moment generating function. Its absolute value is bounded by a constant depending on $j$ by the finite moment-cumulant identity, Hölder's inequality and domination by Gaussian absolute values before centering. Including repetitions, connected ordered tuples number at most $C_j L^2(1+r)^{3(j-1)}$ by growing a spanning tree with the option to repeat a vertex. Thus the scaled cumulant tends to zero, being $O_j(L^{2-j}(1+\log L)^{3(j-1)})$. All moments converge to the Gaussian moments, which determine that law. The truncation error vanishes in mean square at the stated scale. The constant term in the mean is negligible at this scale.

## Prior work and check

The interpolation and high-temperature path comparison are background. See [Wang, Zhu and Chueng, §9](https://arxiv.org/pdf/2607.18326v1#page=17), [Chueng, Wang and Zhu, Theorem 7.8 and §8](https://arxiv.org/pdf/2608.24261#page=21) and [Wang, Zhu and Chueng, §§5–6](https://arxiv.org/pdf/2609.20266). The disagreement result already uses the nonbacktracking criterion $5p<1$. Here the improvements are the summable edge and corner corrections with exponential remainder, the strictly positive surface fluctuation limit and the temperature-unrestricted lower variance bound. No conclusion about convergence for arbitrary low temperatures follows.

Run `python -B check.py` for a small-cube direct spin enumeration checking the interpolation and second derivative formula and an exact count of wall multiplicities. These finite tests do not infer the limiting distribution.

## Research record

[PC-91702](https://openrsi.foundation/openrsi-physics/commons/p/PC-091702/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script checks the interpolation and Hessian on the 2 × 2 × 2 cube by exact enumeration of spins, numerical quadrature and a finite difference, and the rim counts for lengths 1–25.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
