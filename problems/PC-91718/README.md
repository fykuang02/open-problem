# The intermediate thermal diameter reduced to an actual kernel forest

**PC-91718, partial result.** Use the [joint random environment and Gibbs spanning tree](https://github.com/OpenRSI-Foundation/physics-commons/issues/17979) in the question. Write $T$ for the tree, $D$ for its unweighted diameter, and $G(p)$ for the edges with $U_e\le p$. Suppose $\beta=n^{1+\gamma+o(1)}$, $0<\gamma<1/3$. Take a sufficiently large absolute constant $A$ and set
$$
 a=A n\log n/\beta,\qquad q=(1+2a)/n .
$$
Form the kernel of the largest component of $G(q)$ by pruning leaves to the 2-core and suppressing degree-two vertices there. **Retain a kernel edge if every edge of its subdivided chain is in the actual tree $T$.** Write $K$ for the largest diameter of a component of this forest in kernel edges, zero for an empty forest. We prove, with probability tending to one,
$$
 c_\gamma a^{-1}(K+\log n)\le D\le C_\gamma a^{-1}(K+\log n). \tag{1}
$$
In particular,
$$
 \Pr\{c_\gamma\beta/n\le D\le C_\gamma n^3(\log n)^2/\beta^2\}\to1. \tag{2}
$$
The conjectured exponent is equivalent to $\log(1+K)/\log n\to(1-3\gamma)/2$ in probability. The latter is a square-root exponent on a kernel of $n^{1-3\gamma+o(1)}$ vertices. Its proof remains open here.

[Makowiec, Salvi and Sun, Proposition 4.2, Lemma 4.3 and §5](https://arxiv.org/pdf/2410.16830v4) give the giant-subtree approach and the kernel heuristic. The steps here are a uniform exterior estimate with additive error $O(a^{-1}\log n)$, and a simultaneous metric comparison for every surviving kernel path, without independence of its selection from chain length. We do not replace the forest by a fresh Gibbs spanning tree of the kernel. Such a replacement would require additional justification. See also [Kúsz, Problem 1](https://arxiv.org/abs/2410.18269v2) on the intermediate regime.

## 1. Two elementary comparisons

For fixed energies, the probability that some two vertices connected in $G(p)$ use an edge above $p+b$ on their $T$-path is at most $n^4 e^{-\beta b}$. Indeed removing the offending tree edge $e$ yields a cut with some crossing edge $f$ of energy at most $p$. For a fixed pair $e,f$ the exchange $T\mapsto T-e+f$ is injective and increases the weight by at least $e^{\beta b}$. Sum over edge pairs. This is the confinement principle of the cited Lemma 4.3.

For each $p$ choose the largest component $C(p)$ breaking ties by least vertex label. Conditional on its vertex set $S$, the outside graph of $G(p')$, $p'\ge p$, is stochastically dominated by independent edges of density $p'$ on $S^c$. The conditions internal to $S$ and across its boundary are independent of the outside. The only constraint on outside edges is decreasing in presence of $p$-edges, by maximality and the stated tie rule. Harris's inequality applied to the independent clocks gives the domination. Thus if $M=n-|S|$ and $Mp'\le1-v$ for $0<v<1$, the conditional chance of an exterior simple path of length $\ell$ is at most $n e^{-v\ell}$ by counting ordered paths. The chance of an exterior component of size at least $m\ge2$ is at most $n\exp[-v^2(m-1)/2]$. Indeed exploring one such component requires at least $m-1$ discoveries during the first $m-1$ examinations, dominated by $\operatorname{Bin}((m-1)M,p')$. The Chernoff exponent at the threshold is at least $(m-1)(-\log(1-v)-v)$.

## 2. A sequence of giants with subcritical exteriors

There exist constants $1<b_0<\sqrt 2$ and $c>0$ such that, simultaneously at levels
$$
 x_i=ab_0^i,\qquad p_i=(1+x_i)/n
$$
through the first index $J$ with $x_J\ge 4\log n$, with high probability
$$
 |C(p_i)|\ge c n\min(x_i,1),\qquad
 (n-|C(p_i)|)p_{i+2}\le 1-c\min(x_i,1). \tag{3}
$$
Here the formulas for $p_{J+1},p_{J+2}$ are continued as needed. We give the estimates to make the simultaneous assertion explicit.

In breadth-first exploration of $G((1+x)/n)$, begin a new component whenever the queue empties. After $t$ examinations the unseen count is stochastically bounded above by $\operatorname{Bin}(n,(1-(1+x)/n)^t)$. At each step the still unseen vertices survive by independent thinning, with a possible extra deletion when starting a component. Thus the active queue size is at least $n-t$ minus such a count in stochastic order. If it stays positive throughout an integer interval, a single component spans at least its length.

For $0<x\le1/100$, take $t/n=u\in[x/20,1.7x]$. The mean gap is at least
$$
 n(1-u-e^{-(1+x)u})\ge n(xu-(1+x)^2u^2/2)\ge c_0 n x^2 .
$$
The complement of the binomial count has mean $O(nx)$, hence the probability of an empty queue at any such time is at most $n e^{-c_1nx^3}$ by a lower-tail bound and a union bound. This gives $|C|\ge1.5nx$ for large $n$ and yields (3) for $b_0^2\le1.2$.

On $1/100\le x\le100$ let $r(x)$ be the positive root of $1-u=e^{-(1+x)u}$. At this root $(1+x)(1-r(x))<1$ by strict concavity of the gap. By compactness choose $\delta>0$ small and $b_0>1$ close enough to one so $(1+b_0^2 x)(1-r(x)+3\delta)<1$ with uniform slack and $r(x)>4\delta$. The same exploration on $[\delta,r(x)-\delta]$ has mean gap uniformly of order $n$ and gives $|C|\ge (r(x)-3\delta)n$ except with exponentially small probability.

For $x\ge100$, put $m=\lceil n/(8(1+x))\rceil$. A separating cut with smaller side of size $m\le j\le n/2$ has probability, after summing over locations at fixed size, at most
$$
 \exp\{j(\log(8e(1+x))-(1+x)/2)\}.
$$
Summing these estimates shows such cuts are absent with high probability uniformly over the levels. If all components have size below $m$, one can group them until their size first reaches $m$, contradicting that absence. Hence the largest exceeds $n-m$, giving (3). At the final level even a cut with $1\le j\le n/2$ is absent with high probability by the same calculation using $\log(en/j)$ instead. These estimates all sum over the $O(\log n)$ levels since $na^3=n^{1-3\gamma+o(1)}$.

Apply the exterior estimates of §1 with $p=p_i$ and $p'=p_{i+2}$. The estimates are conditional on $S$ at each level separately, using only its size bounds, followed by a union bound. Every exterior component has size $O((\min(x_i,1))^{-2}\log n)=o(|C(p_i)|)$ and every exterior simple path has length $O((\min(x_i,1))^{-1}\log n)$ simultaneously with high probability. In particular $C(p_i)\subseteq C(p_{i+1})$ because the component containing the former has no equally large exterior competitor.

## 3. Tightening the exterior error

Choose $A$ so $A(b_0-1)>8$. By §1 all $T$-paths between vertices of $C(p_{i+1})$ stay in $G(p_{i+2})$ simultaneously with high probability. The initial segment from such a vertex to the first hit of $C(p_i)$ lies outside $C(p_i)$ except for the final step. The preceding path bounds and $C(p_J)=[n]$ show
$$
 \max_v d_T(v,C(p_0))
 \le C\log n\sum_{i<J}1/\min(x_i,1)
 =O(a^{-1}\log n).
$$
Here $a^{-1}$ grows as a positive power up to subpolynomial factors. This improves the order of the error $O(n^{1/6}a^{-1/2}+(\log n)^6)$ from the cited Proposition 4.2 in this regime, with possibly different constants in the threshold.

The subtree spanning $C(p_0)$ lies in $C(q)$ with high probability. For confinement in $G(q)$ use the first comparison with $q-p_0=a/n$. To see that $C(p_0)$ belongs to $C(q)$, take the last index $i$ with $p_i\le q$. By nesting it suffices to consider $C(p_i)$. As $q<p_{i+1}$, every component of the graph at $q$ disjoint from $C(p_i)$ has size $o(|C(p_i)|)$ by the exterior estimate at level $i$. This proves containment. It follows that $D$ is bounded above by the largest diameter of a component of $T\cap C(q)$ plus $O(a^{-1}\log n)$, with the intersection taken on edges. The reverse lower bound by that largest diameter holds for any tree.

A matching baseline lower bound uses pair counting. For $\ell=\lfloor h a^{-1}\log n\rfloor$ the expected number of ordered pairs connected in $G(q)$ at distance at most $\ell$ is bounded by $n(\ell+1)e^{2a\ell}$ by counting simple paths. This is $o(n^2a^2)$ for $0<2h<1-3\gamma$. Thus with high probability some pair in $C(p_0)$ has $G(q)$ distance exceeding $\ell$, by (3) and Markov's inequality. Confinement gives $D\ge c_\gamma a^{-1}\log n$.

## 4. Uniform metric comparison in the kernel

Apply [Ding, Kim, Lubetzky and Peres, Theorem 2](https://arxiv.org/pdf/0906.1839#page=3) with parameter $2a$; its assumptions are $a=o(1)$ and $na^3\to\infty$. In the contiguous model the kernel has $\Theta(na^3)$ vertices and edges and maximum degree bounded by a constant $M_\gamma$ with high probability. Indeed its Poisson parameter is $(4+o(1))a$ with high probability from the theorem's Gaussian law and the conjugate equation. Counts of degree 3 concentrate at order $na^3$, and $nO(a^{M_\gamma+1})=o(1)$ for large enough fixed $M_\gamma$. Conditioning on the stated parity has bounded cost (the probability of an even sum of independent parity bits with identical small success probability is at least $1/2$).

Chains have independent geometric lengths $L_e\in\{1,2,\ldots\}$ of success probability $1-\mu\sim2a$, and attached independent Poisson Galton–Watson trees have mean offspring $\mu$. All chains and attached heights are $O(a^{-1}\log n)$ with high probability, by geometric tails and the expected population $\mu^j$ at level $j$, with at most polynomially many attachment sites on the chain-length event.

More strongly, **all** vertex-simple kernel paths of $k\ge C_\gamma\log n$ edges have expanded length between $c_\gamma k/a$ and $C_\gamma k/a$, simultaneously with high probability. Conditional on a kernel of bounded degree there are at most $n M_\gamma^k$ candidates. The upper tail follows by exponential Markov with $\mathbb E e^{aL_e/2}$ uniformly bounded. For the lower tail $\mathbb E e^{-BaL_e}\to 2/(2+B)$. Choose fixed $B$ large enough to make this less than $1/(4M_\gamma)$, then choose the lower length coefficient small enough. Both tails can be made at most $(2M_\gamma)^{-k}$. The same upper-tail argument gives length $O(a^{-1}\log n)$ for **all** shorter paths by using a sufficiently large multiple of $\log n$ in the exponential bound. These are properties of the ambient graph alone and pass by contiguity to $C(q)$.

A simple path in $T\cap C(q)$ can use at most two end portions of attached trees, at most two partial subdivided chains and a simple sequence of fully retained chains. A path staying in a single attached tree is bounded by twice its height. Kernel loops cannot be fully retained, and two parallel edges cannot both be retained, by acyclicity. Thus the upper bound of (1) follows. Conversely a path of length $K$ in the retained forest expands into a simple tree path. When $K$ is large the uniform lower bound applies, and otherwise the baseline lower bound in §3 suffices. This proves (1). Using $K=O(na^3)$ and $na^3\gg\log n$ proves (2).

Run `python -B check.py` for an exact small-graph check of the exchange inequality and the full-chain forest accounting. No independence assumption on the retained chains enters (1). Controlling their joint law well enough to prove a square-root exponent is the missing step.

## Research record

[PC-91718](https://openrsi.foundation/openrsi-physics/commons/p/PC-091718/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exhaustive checks passed on 125 weighted K5 trees for the exchange inequality and 3464 forests on a subdivided K4 with a pendant path for the retained-chain accounting.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
