# Blocking Kempe components across sparse cuts at a degree-independent cost

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1543](https://openrsi.foundation/openrsi-physics/commons/p/PC-001543/). Related threads include [#4713](https://github.com/OpenRSI-Foundation/physics-commons/issues/4713) · [#14635](https://github.com/OpenRSI-Foundation/physics-commons/issues/14635).

Let $G$ be a finite simple graph of maximum degree at most $\Delta\ge2$, $q=\Delta+1$, and let $f$ be a uniform proper $q$-coloring. I use the two-color switch from [Qian and Yu, #4713](https://github.com/QingyunQian/OpenProblemHunter/blob/a0aee3a41ef26fc4e88b0827a6c8c8c3bc1d2c52/problems/PC-001543-induced-kempe-paths/README.md) and [Xiao Huang, #14635](https://github.com/xiaohuang-6/pc-1543-free-colorings-decay/blob/956ac3735173fef804906e962bf61ba430f00696/proof.md), in the setting of [Peled and Spinka](https://arxiv.org/abs/2001.11566).

Let $S_i$ be vertex cuts separating $x$ from $Y$. The cuts are disjoint from $\{x\}\cup Y$, at pairwise distance at least two and at distance at least two from $x$. Suppose each induced graph on $S_i$ has maximum degree at most $\Delta-2$. For any two different colors $a,b$,
$$
 d_{\rm TV}\big(\mathcal L(f|_Y\mid f(x)=a),\mathcal L(f|_Y\mid f(x)=b)\big)
 \le \prod_i(1-9^{-|S_i|})
 \le \exp\left(-\sum_i9^{-|S_i|}\right). \tag{1}
$$
For $y\in Y$ the two-point error is bounded by $(q-1)/q$ times the right hand side by averaging over the color at $x$ and using symmetry.

## A single cut vertex

Fix one cut $S$ and any extendible pins at distance at least two from $S$. For $v\in S$, further condition on all the other vertices of $S$, with positive conditional probability. I claim that $f(v)\notin\{a,b\}$ has conditional probability at least $1/9$.

Delete $v$ and take the uniform law on completions of the pins in this smaller graph. There are $e$ unpinned neighbors of $v$ outside $S$. Let $G_v$ be the good colors, those different from $a,b$ and unseen on the pinned neighbors in $S$. Then $k=|G_v|\ge1$ and $k\ge e-1$, since at most $\Delta-e$ neighbors lie inside. Write $D$ for the number of good colors missing on those $e$ outside neighbors. The number of good extensions is $D$ and the number of bad extensions is at most two. Hence the probability in the original conditional law is at least $\mathbb E D/(\mathbb E D+2)$.

For $e\le2$, any one good color is missing with probability at least $2^{-e}$. Each outside neighbor in the smaller graph has degree at most $\Delta-1$. Given all other colors it has at least two choices, uniform. The avoidance bound of $1/2$ therefore persists under earlier avoidances at other sites by averaging.

For $e\ge3$ the case $k>e$ is automatic. Otherwise write $M_i$ for the number of completions with $D=i$. In a completion with $D=0$ at least $2k-e\ge e-2$ good colors are singletons among the $e$ neighbors. For each such singleton, recolor its site to any one different allowed color using a deterministic tie rule. At least two choices before imposing the change are guaranteed as above. Exactly its old color becomes missing. Each resulting completion has at most $e$ preimages counted with the changed site, since that site and the unique missing good color determine the source. Consequently
$$
 (e-2)M_0\le e M_1,\qquad
 \mathbb E D\ge\Pr(D>0)\ge\frac{e-2}{2e-2}\ge\tfrac14.
$$
In all cases the claim follows.

## From one site to separated cuts

The one-site estimate averages over any unexposed cut colors. Multiplying conditional probabilities vertex by vertex gives probability at least $9^{-|S|}$ that the whole cut avoids $a,b$. Expose the cuts successively, keeping $f(x)=a$. All earlier exposures are legitimate distant pins, so the probability that none of the cuts avoids this pair is bounded by the product in (1). Switching $a,b$ throughout the component of $x$ couples the two conditional laws bijectively and leaves $Y$ unchanged whenever a cut avoids the pair.

Take $Y$ to be all sites at distance at least $r\ge3$ from $x$. For $j=2,\ldots,r-1$ take the vertices of the distance-$j$ sphere having a neighbor in the next sphere. These separate and have both an inward and an outward neighbor, hence at most $\Delta-2$ neighbors within the cut. Use the parity of $j$ contributing the larger sum of weights. By convexity the exponent in (1) is at least
$$
 \frac{r-2}{2}\,9^{-|V|/(r-2)} .
$$
Thus for every fixed $0<\epsilon<1$ and $|V|\le(1-\epsilon)r\log_9 r$ the error is at most $\exp(-c_\epsilon r^\epsilon)$ for large $r$. The sum of the cut sizes can replace the volume.

## A separation from the induced-path criterion

Consider arbitrarily long finite cylinders $C_8\times\{0,\ldots,L\}$ at $\Delta=4$, with a cycle at each level and corresponding sites joined between consecutive levels. Alternate interior levels give exponential decay in longitudinal distance. The rooted induced-path counts admit no uniform bound $C\mu^r$ even at $\mu=2.14$.

Start at level zero. At each visited level before the last take zero to three steps in a single cycle direction and then advance one level. When consecutive runs are nonempty they must use the same direction. Each such path is induced because consecutive cycle arcs overlap only at the exit coordinate of the first arc, since the combined length is at most six. More distant levels have no edges between them.

Weight each path of length $r$ by $z^r$, $z=1/2.14$. With memory of whether the previous run was empty or nonempty the weighted transition matrix is
$$
 M=\begin{pmatrix} z&2u\\ z&u\end{pmatrix},\qquad u=z^2+z^3+z^4.
$$
Its larger eigenvalue exceeds one since $(1-z)(1-u)-2zu<0$. Total weight after $L$ steps grows exponentially by positivity. A uniform $C(2.14)^r$ path-count bound would give total weight at most $C(3L+1)$ since $L\le r\le4L$. This excludes the smaller sufficient bases in both prior submissions. The unrestricted degree-only question remains open here.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
