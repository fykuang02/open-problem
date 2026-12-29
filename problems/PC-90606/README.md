# A local pressure deficit for hard-core block hypergraphs with arbitrary positive site weights

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90606](https://openrsi.foundation/openrsi-physics/commons/p/PC-090606/) · Research extension · Not independently refereed

[The original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/4473) concerns all regular uniform hypergraphs with one fugacity. [#5831](https://github.com/OpenRSI-Foundation/physics-commons/issues/5831) claims the full sharp inequality and equality cases. See also [#5236](https://github.com/OpenRSI-Foundation/physics-commons/issues/5236) for quantitative degree-two stability and [#5610](https://github.com/OpenRSI-Foundation/physics-commons/issues/5610) for small activity. Here we allow site-dependent weights at every degree and obtain an explicit local penalty on a subclass. The unpenalized entropy comparison is in the tradition of [Galvin and Tetali](https://arxiv.org/abs/1206.3160). The proof below does not require the general hypergraph result.

## Construction and bound

Take a simple $d$-regular bipartite graph with sides $L,R$ of size $m$ and $d\ge1$. Use one site of activity $a_i>0$ at each left vertex and a private block of $r-1$ sites of arbitrary activities $c_{y\ell}>0$ at each right vertex. Each graph edge makes a hyperedge consisting of the left site and the full right block. Put
$$
 R_y=\prod_\ell(1+c_{y\ell})-\prod_\ell c_{y\ell},\quad
 b_y=\frac{\prod_\ell c_{y\ell}}{R_y},\quad
 p_i=\frac{a_i}{1+a_i},\quad
 U_y=\prod_{i\sim y}(1+a_i)+(1+b_y)^d-1.
$$
Writing $N$ for graph neighborhoods, define
$$
 q_j=p_j\prod_{u\in N(j)}(1+b_u)^{-1},\qquad
 \beta_k=\frac{b_k}{1+b_k}\prod_{\ell\in N(k)}(1+a_\ell)^{-1}.
$$
For each $y$ set $D_y$ to the maximum of $2q_j(p_i\beta_k)^2$ over $i,j\in N(y)$ and $k\in N(i)\setminus N(j)$, taking zero for an empty family. Then
$$
 \boxed{\log Z\le\sum_{y\in R}\log R_y+
 \frac1d\sum_{y\in R}\left(\log U_y-D_y\right).}
$$

For a uniform fugacity $\lambda>0$ this gives
$$
 \frac{\log Z}{rm}\le \frac{\log Z_{H_{r,d}}}{rd}
 -\frac{2q(p\beta)^2}{rd}\,\frac{m_*}{m},
$$
where $m_*$ counts right vertices outside complete bipartite components and $q,p,\beta$ are the common values above. Indeed $R_y^d U_y=Z_{H_{r,d}}$, and if a right vertex admits no witness triple then all its left neighbors have identical neighborhoods by regularity. They form a whole $K_{d,d}$ component. Thus in a sequence of these systems with fixed $r,d,\lambda$, convergence to the extremal pressure forces the fraction of sites off the extremal components to vanish at least linearly in the deficit.

## Proof

A right block is either full or not. Factoring out $\prod R_y$ gives the ordinary bipartite independent-set model of activities $a_i,b_y$ with partition function $Z'$. Write $X$ for its left occupation vector and $P_y$ for the law of $X_{N(y)}$. Integrating the right side gives
$$
 \log Z'=H(X)+\sum_i \mathbb E X_i\log a_i+
 \sum_y P_y(0)\log(1+b_y).
$$
In any fixed ordering of the left variables, each neighborhood entropy is the sum of its successive conditional entropies. Further conditioning on all earlier left variables can only decrease these terms. Thus $\sum_y H(P_y)\ge dH(X)$. Define $\nu_y(x)$ proportional to
$$
 (1+b_y)^{d\,\mathbf 1_{\{x=0\}}}\prod_{i\in N(y)}a_i^{x_i}.
$$
Its normalizer is $U_y$. The preceding identities yield
$$
 \sum_y\log U_y-d\log Z'\ge\sum_y D_{\rm KL}(P_y\Vert\nu_y)
$$
in nats.

For a witness $(i,j,k)$, under $\nu_y$ the conditional probability of $X_i=1$ given $X_j=1$ equals $p_i$. In the true graph law, a site conditional on any subset of other sites has occupation probability at most its single-site Bernoulli parameter. This follows by averaging the full conditional, which is either that parameter or zero. Expose neighbors one by one, requiring each vacant. This proves $P_y(X_j=1)\ge q_j$. Since $k$ is not adjacent to $j$, the same argument **including** $i$ among all neighbors of $k$ gives $\Pr(k\text{ occupied}\mid X_j=1)\ge\beta_k$. Therefore
$$
 \Pr(X_i=1\mid X_j=1)\le p_i(1-\beta_k).
$$
Indeed, condition on all sites except $i$ and use the veto from $k$. Project relative entropy to the pair $(X_j,X_i)$, retain its conditional contribution when $X_j=1$, and apply the binary Pinsker inequality. The result is at least $2q_j(p_i\beta_k)^2$. Take the maximum for each $y$ and sum.

The argument does not give the same penalty for arbitrary hypergraphs without a block decomposition. It also need not give equality for a complete component with varying right activities.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The test enumerates the original site configurations and compares with the projected partition function by exact rational arithmetic. Logarithmic margins are diagnostics. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
