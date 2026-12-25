# Positive density of trapped starts excludes the proposed stable law

For [PC-5704](https://openrsi.foundation/openrsi-physics/commons/p/PC-005704/) use the product-weight distribution on simple $z$-regular graphs in the question. For every fixed $z\ge3$ and $\rho>1$ there are constants $a,b>0$ such that, for all sufficiently large admissible circumferences $N$, with probability at least $1-e^{-bN}$ at least $aN$ vertices belong to isolated copies of $K_{z+1}$ on consecutive sites. Thus every scaled displacement limit on **any diverging scale** carries an atom at zero. In particular the proposed limit with $c>0$ is false.

This uses the full regular-graph ensemble of the question. See [Angelini et al., Eqs. (2)–(3)](https://arxiv.org/pdf/2602.03488) for the weights and proposed scaling, and [Baños et al.](https://arxiv.org/pdf/1207.7014) on the graph construction. Imposing global connectedness, conditioning on a large component, or discarding paths that revisit old sites would change the problem. The conclusion concerns the stated walk, which forbids only immediate edge reversal.

## 1. Too many long edges cost exponential weight

Multiply all chord distances by the same constant to make nearest-neighbour distance one. This leaves probabilities unchanged since the edge count is fixed. In terms of cyclic separation $r$ the resulting distance $d=\sin(\pi r/N)/\sin(\pi/N)$ obeys
$$
 1\le d,\qquad 2r/\pi\le d\le r .
$$
Write $Z_N(s)$ for the sum of graph weights at exponent $s$. For $1<s<\rho$,
$$
 Z_N(s)\le\prod_{i<j}(1+d_{ij}^{-s})\le e^{C_s N},
 \qquad C_s=(\pi/2)^s\sum_{r\ge1}r^{-s}.
$$
The first bound drops all degree restrictions. Also $Z_N(\rho)\ge e^{-C_{z,\rho}N}$ from one regular circulant graph with uniformly bounded edge length. For even $z$ use offsets $\pm1,\ldots,\pm z/2$. For odd $z$, $N$ is even. Use offsets through $(z-1)/2$ in both directions and match the even vertices to the odd ones by adding $z$ modulo $N$.

Let $H=\sum_{e\in G}\log d_e$. The partition-function ratio bounds $\mathbb E e^{(\rho-s)H}\le e^{C N}$. In particular $\mathbb E H=O(N)$, and for a large enough fixed $K$ the event $H>KN$ has probability at most $e^{-N}$.

Set
$$
 m=(3z+3)(z+1)+1
$$
and choose a fixed integer $R$ large enough that $2K/\log(2R/\pi)<1/(4m)$. On $H\le KN$, fewer than $N/(4m)$ sites are incident to edges of cyclic length greater than $R$. Thus at least $3N/4$ starting positions of consecutive length-$m$ cores have no such incidence within the core. Enlarge each core by $R$ guard sites on either side to form a block of size $B=m+2R$. For each of these positions all core vertices have full degree within the enlarged block.

## 2. Conditional clique construction

Fix disjoint blocks of this size. Expose all edges except those internal to the individual blocks. Conditional on this information the remaining internal graphs are independent, with the same product weights subject to their prescribed residual degrees. A block is called good if none of its core vertices have an exposed incident edge. Goodness is now known. Every good block has conditional probability at least
$$
 \delta=B^{-\rho z B/2} 2^{-\binom{B}{2}}>0
$$
of having its first $z+1$ **core** sites form an isolated clique.

To prove this, start with any feasible internal completion. Let $C$ be the indicated $z+1$ sites. If $i,j\in C$ are missing their mutual edge, choose respective internal neighbours $x,y$ outside $C$. They exist by full degree, and $x=y$ is permitted. Let $F$ consist of $C,x,y$ and all internal neighbours of $x,y$. It has size at most $3z+3$. The union of $F$ and all its internal neighbours has size at most $(3z+3)(z+1)<m$. Hence some core vertex $c$ is outside this union. Choose any internal neighbour $d$ of $c$. Both $c,d$ avoid $F$. Replace
$$
 ix,\ jy,\ cd\quad\longmapsto\quad ij,\ xc,\ yd .
$$
All three new edges are distinct and absent, all degrees are unchanged, and one missing clique edge has been filled without losing another. Iteration gives the required completion. It has conditional weight before normalization at least $B^{-\rho zB/2}$, and there are at most $2^{\binom B2}$ completions each of weight at most one. This proves the stated lower bound.

## 3. Many disjoint traps

To avoid conditioning on how blocks were found, consider the $B$ deterministic tilings obtained by taking full consecutive blocks in the linear order $1,\ldots,N$, with each possible starting offset modulo $B$ and discarding incomplete blocks. Together these test all length-$B$ windows except at most $B-1$ wrapping windows. On $H\le KN$, for $N$ large, at least $N/2$ tested windows are good, so some tiling has at least $N/(2B)$ good blocks.

For **each fixed** tiling, conditional independence in Section 2 and a Bernoulli lower-tail bound give
$$
 \Pr\{\text{at least }N/(2B)\text{ good blocks but fewer than }
       \delta N/(4B)\text{ clique successes}\}
 \le e^{-\delta N/(16B)}.
$$
Indeed given the exposed edges, if the good count is sufficient then its trials dominate independent Bernoulli trials of parameter $\delta$. A union bound over the $B$ tilings, plus the tail in Section 1, proves the claim with $a=(z+1)\delta/(4B)$ and sufficiently small $b>0$. This proof does not require a uniform lower bound on the frequency of traps for every realization of a prescribed exterior.

## 4. The two limits

Rotation invariance now gives probability at least $a(1-e^{-bN})$ that site zero belongs to a consecutive clique of the stated kind. Every walk starting there stays within cyclic displacement $z$ for all lengths $L$. Also the displacement lifted by summing signed shortest steps stays within $z$, since coordinates on the clique can be lifted to a single length-$z$ interval.

For completeness the fixed-length endpoint laws are tight in $N$. Starting from a uniform vertex instead of the origin gives the same displacement law after averaging. The first directed edge is then uniform, and the transition preserves that law because each directed edge has $z-1$ predecessors of equal transition probability. By $\mathbb E H=O(N)$ the chance any of $L$ steps exceeds length $r$ is $O(L/\log r)$. Thus the assumed fixed-length characteristic-function limits represent probability laws, and the argument also works for any common subsequential limits. Each gives mass at least $a$ to $[-z,z]$ by the closed-set bound.

For any diverging scale $b_L$, every weak limit of displacement divided by $b_L$ therefore assigns mass at least $a$ to $\{0\}$. If the characteristic functions converged for every $q$ to $e^{-c|q|^{\rho-1}}$ with $c>0$, the continuity theorem would give a weak limit with that characteristic function. Its integrability gives a continuous density, a contradiction. The argument leaves the conditional spreading law on macroscopic components undetermined.

## Reproduction

Run `python -I -B -X utf8 check.py` with the Python standard library. The [script](check.py) checks the switch construction including coincident exterior neighbours and verifies the path normalization on isolated cliques. See [output](output.txt).
