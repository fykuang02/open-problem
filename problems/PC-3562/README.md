# An explicit 0.57901 subcritical bound for honeycomb loops of weight two

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-3562](https://openrsi.foundation/openrsi-physics/commons/p/PC-003562/).

For the finite honeycomb domains of [Glazman and Manolescu](https://homeweb.unifr.ch/manolesc/Pub/publications/Loops_Exponential_decay.pdf) (all edges on and inside a simple polygon), with vacant exterior, I obtain
$$
 0<x\le \frac{57901}{100000}
 \quad\Longrightarrow\quad
 \Pr(v\text{ lies on a loop of length at least }r)\le C(x)e^{-c(x)r}.
$$
The constants are uniform over the domain and the vertex. This gives a quantitative extension of their enhancement argument, keeping the [predicted upper endpoint](https://arxiv.org/abs/2306.01527) out of reach. Write GM for the linked 2018 paper. At $n=2$, GM (4.2) uses the one-face odds bound $64x^{-6}$. Below the factor 64 becomes $2.151$ using a wired Ising comparison and a finite integer calculation. I also sharpen the random-deletion comparison (4.3). The original (4.2) and (4.3) together already fail to give the subcritical comparison at $x=0.5775$.

## The one-face estimate

Color the loops independently red or blue with probability $1/2$. Thus the joint weight is just $x^{\text{total length}}$. Define
$$
 Z(H)=\sum_{F\subseteq E(H),\ \partial F=\varnothing}x^{|F|}
$$
where $\partial$ is the odd-degree set. Given blue edges $B$, the red edges have this even law on $D\setminus B$. Even sets disjoint in edges cannot meet at vertices on the trivalent lattice. Blue edges are the interfaces of face signs, with the unbounded face positive (sign is parity of nesting). Conversely every assignment on the bounded faces is possible and identifies the blue set. Its marginal weight is $x^{|B|}Z(D\setminus B)$.

To compare assignments differing on one face only, delete all six edges $A$ of that face and the blue edges outside $A$, leaving a graph $H$. The ratio of either sign weight to the other is bounded by
$$
 x^{-6}\frac{Z(H+A)}{Z(H)}. \tag{1}
$$
Indeed the blue sets differ only on $A$, and $Z$ is increasing in included edges. Keep isolated vertices when convenient.

The quotient in (1) is the Ising expectation
$$
 \mathbb E_H\prod_{uv\in A}(1+x\sigma_u\sigma_v)
$$
on **vertices**, with edge interactions $\operatorname{artanh}x$ and no fields. This follows by expanding the product under the spin weight $\prod_{uv\in H}(1+x\sigma_u\sigma_v)$. Each monomial expectation is nonnegative and increases on adding ferromagnetic interactions, by the Griffiths inequalities. Equivalently, under the free FK coupling a spin product averages to the probability that every cluster contains evenly many of the specified odd-multiplicity vertices. This event increases on merging clusters and the FK measure grows with each coupling by the single-edge conditional probabilities.

Bound the quotient above by filling all missing edges except $A$ and wiring together all vertices outside the patch formed by the face and the first six surrounding rings of faces. This can be done in a finite graph containing the original graph and the patch with one extra ring. Set couplings between exterior vertices to infinity to identify them, including auxiliary edges if necessary. For even spin observables we may set the resulting common spin to plus. The resulting bound $M_6(x)$ is increasing in $x$ by the same argument, including the nonnegative powers in the expansion.

## Exact finite calculation

The supplied script constructs the patch at dual hexagonal distance at most six. In coordinates with the two basis vectors at angle $60^\circ$, a face of center $(3i,3j)$ has vertices given by adding the sums of consecutive unit lattice directions from the cyclic list
$$
 (1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1).
$$
Use centers $\max(|i|,|j|,|i+j|)\le6$. The patch has 294 sites. All edges between its vertices are included. For example every boundary site missing an incident edge has degree two, belongs to just one included face, and its missing edge goes outwards to a vertex on two omitted faces and a third face farther out. This can also be checked by testing all possible unit edge displacements in the stated coordinates. Each missing incidence gives an edge to the wired spin.

At $x=P/Q=57901/100000$, assign integer factors $Q+P\sigma_u\sigma_v$ to included edges and $Q+P\sigma_u$ per missing incidence. Let $A_1,A_0$ be the sums over site signs with and without the six central edges. The exterior factors are identical in the two calculations. Then
$$
 M_6(P/Q)=A_1/(Q^6 A_0)<2151/1000=:M.
$$
The check processes sites lexicographically. Each state records signs on earlier vertices with a neighbor still to come. Branch to both signs of the new vertex, multiplying by its exterior factors and all factors to earlier sites. Forget finished vertices and add weights on equal surviving states. Induction counts every partial sign assignment with all factors whose last endpoint was processed. The largest stored frontier has fourteen sites. All comparisons use integers, including the factor $Q^6$.

## From face signs to the uniform tail

By (1) the indicator of either sign on each bounded face has conditional probability at most $\beta=M/(M+x^6)$, even after exposing an arbitrary subset of the other signs. For either fixed sign separately one can therefore dominate its sites by independent Bernoulli variables of parameter $\beta$, by sequential coupling.

Write $D_+,D_-$ for the subgraphs of edges whose two incident faces share the indicated sign. As in GM §4 these have no common incident vertex. The red law splits into independent even laws on them. Each subgraph separately is dominated by independent edge retention of parameter $\alpha=\beta^{1/6}$. Indeed generate the dominating face indicators as products of six independent incidence bits of parameter $\alpha$ per face. For each edge retain just one of its incident bits chosen deterministically from a bounded face. Different edges use different bits, and inclusion requires that bit. This also covers the boundary.

The even law on each sign subgraph is dominated by free FK with $q=2$ and $p=2x/(1+x)$ there (GM Prop. 2.1). By FK monotonicity we may first retain the edges of the whole graph independently with probability $\alpha$, then sample FK on the retained graph. I claim that this mixture is dominated by free FK on the full graph with parameter $y=\alpha x$ in the same convention.

To check this last step, use FK weights $p^{|F|}(1-p)^{|E|-|F|}2^{k(F)}$ with all vertices counted. For a retained graph $G$ missing $e$ the partition sum after adding $e$ is at least $(1-p/2)$ times the old one, since opening merges at most two components. Thus for a fixed configuration $F\subseteq G$ closed at $e$,
$$
 \frac{\Phi_{G,x}(F)}{\Phi_{G+e,x}(F)}
 \ge\frac{1-p/2}{1-p}=\frac{1}{1-x}.
$$
Pair graphs with and without $e$ for a fixed observed off-edge configuration. The conditional open-to-closed odds in the mixture are at most the ordinary odds at $x$ divided by
$$
 1+\frac{1-\alpha}{\alpha(1-x)} .
$$
This is exactly the odds at $y$ because the ordinary odds equal $x/(1-x)$ times one or two according to endpoint connectivity in $F$. They increase with $F$, giving stochastic domination, for example by coupled finite single-edge updates.

Finally $y<1/\sqrt3$ amounts to $27x^6<1+x^6/M$. It holds on the whole interval by checking the upper endpoint with rational arithmetic. GM Theorem 2.3 gives exponential cluster-volume tails for this subcritical FK law. A loop of length $r$ has $r$ vertices. Sum the bounds over the two sign subgraphs, then multiply by two for the chance that the loop at the prescribed vertex was colored red. This proves the asserted estimate. I leave $0.57901<x<1/\sqrt2$ open here.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
