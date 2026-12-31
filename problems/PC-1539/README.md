# Conditional fair signs for diameter-truncated nesting

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1539](https://openrsi.foundation/openrsi-physics/commons/p/PC-001539/). Related threads include [#12273](https://github.com/OpenRSI-Foundation/physics-commons/issues/12273) · [#12712](https://github.com/OpenRSI-Foundation/physics-commons/issues/12712).

The number of large contours surrounding a site has an almost fair parity even after disclosing almost all the domain walls away from a buffer. This concerns the *ordinary* domain-wall loops. The auxiliary bonds used below need never be observed.

## Statement

Take the plus exterior of the question, $x=e^\beta>1$, in lattice units. Let $B_s(v)$ be a triangular graph ball, $\partial B_s(v)$ its sphere. Choose any $k\ge24$ integral, and $m$ sites $v_i$ with $B_{2k+2}(v_i)$ in the volume and pairwise graph distances at least $4k+2$. Fix arbitrary Euclidean diameter cutoffs $0<r_i\le k/2$ and define
$$
W_i=(-1)^{\#\{\text{loops surrounding }v_i\text{ with diameter }>r_i\}} .
$$
Diameters are of the embedded polygonal curves. The disclosed data $Z$ consist of the occupation bits on **all** dual edges except those crossing a bond with both endpoints in the same collar $B_{2k}(v_i)\setminus B_{k-1}(v_i)$. Thus $Z$ includes edge data inside the cores as well as in the far exterior. For every conditioning of positive probability,
$$
\left| E[W_i\mid Z,(W_j)_{j\ne i}] \right| \le e_k .
$$

* A self-contained choice for $1<x<\sqrt2$ is
$$e_k=\min\{1,9k[2(1-x^{-2})]^k\}.$$
* Using the exponential auxiliary-bond estimate in [Tianyu Chen, #12712, Steps 1, 2, 5 and (5.2)](https://github.com/TianyuCodings/physics-commons-solutions/blob/f016dff0f84745bb0fa7ca1386cc4fb7afbb8a6f/PC-001539/README.md), take
$$
b=\lfloor k/8\rfloor,\quad q=\lfloor 3k/2\rfloor,\quad
t_*=(3+2\sqrt3)^{-1/2},\quad
\theta=(1-2/\sqrt{3x^2+1})/t_* .
$$
If $\theta<1$ (up to $x\simeq1.81363$), then one can use
$$
e_k=\min\{1,6q\,36\sqrt3\, t_* (b+1)(4b+1)\theta^b/(1-\theta)\}.
$$
This wider range is conditional on that submission's estimate, whose Kac–Ward analysis is not rederived here.

Consequently for **every** sign pattern $w$,
$$
(1-e_k)^m \le 2^m P(W=w\mid Z) \le (1+e_k)^m .
$$
Indeed average over unspecified signs and apply the chain rule, with a vacuous lower bound if $e_k=1$. In particular these are uniform relative estimates even on rare patterns when $m e_k\to0$. In mesh $a$ in a bounded domain this allows a growing cloud with $k$ a sufficiently large multiple of $\log(1/a)$ since $m=O(a^{-2})$. For a fixed physical cutoff $r$, take $k=\lceil 2r/a\rceil$ for separated points with the requisite room. Any distributional loop limit at which the corresponding finite vector of truncated winding parities is continuous almost surely must have exactly independent fair signs there. For nonsimple limiting curves use the mod-two winding number, when defined. No such continuity or tightness is assumed in the lattice theorem.

## Proof

**Local representation.** With plus exterior, parity for *all* surrounding loops equals the spin at the site, by counting wall crossings along a primal path to infinity. Hence $W_i$ is the product of $\sigma_{v_i}$ and the sign from surrounding loops of diameter at most $r_i$. Each such loop lies entirely in the Euclidean disk of radius $r_i$ centered at $v_i$, since it encloses the site and the diameter of its convex hull is unchanged. In lattice units a primal endpoint of any bond crossed by such a loop is within $r_i+1$ of the center. Graph distance is at most $2/\sqrt3$ times Euclidean distance. Thus all the small enclosing loops are detected by the wall edges strictly inside $B_{k-1}(v_i)$, by listing cycles there. They cannot acquire continuations because dual vertices have occupied degree zero or two. In particular
$$W_i = \sigma_{v_i} S_i(Z),\qquad S_i(Z)\in\{-1,1\}.$$
This identity avoids any assumption that different collars are touched by distinct macroscopic loops.

**A switching criterion.** Extend the spin law by auxiliary bonds $\eta$ such that, conditional on the auxiliary data, the spins are uniform subject to the pins and disagreement across every open bond. Suppose no open path joins $B_k(v_i)$ to $\partial B_{2k}(v_i)$. Take the union of $B_k(v_i)$ and all open components that meet it. This set is in $B_{2k-1}(v_i)$, and its edge boundary crosses no open bond. Flip all spins in it. The operation is an involution preserving the joint measure on the good event. Every changed wall bit is hidden by the $i$-th collar. Hence $Z$ and all $W_j$ for $j\ne i$ are unchanged, and $W_i$ changes sign. The conditional bias is therefore bounded by the probability of the open path given exactly that disclosure. No factor involving the inverse probability of the disclosure is needed.

**Elementary realization.** Partition all bonds into upward triangles, including any extra edges with two fixed endpoints in triangles touching the volume. These extra interactions are constant. On a triangle the wall weight has expansion
$$
x^{N_{\ne}}=1+\frac{x^2-1}{2}\sum_{uv\ \mathrm{in\ triangle}}\mathbf1_{\sigma_u\ne\sigma_v},
$$
since $N_{\ne}$ is zero or two. The expansion chooses zero or one open edge per triangle. Given spins, different triangles are independent and any particular edge has opening probability at most $p=(1-x^{-2})/2$. An open crossing has a simple subpath of length $k$ starting on $\partial B_k(v_i)$, using distinct upward triangles. There are $6k$ starting sites, at most six choices for the first edge, and at most four at each subsequent step since both edges of the previous triangle incident to the current site are forbidden. The bound $6k\cdot6\cdot 4^{k-1}p^k$ holds for every spin configuration, hence for every specified disclosure.

**Using the stronger input locally.** Now use the alternative triangle expansion in #12712. Each triangle drops one edge uniformly in the expansion, and on each remaining edge uses $1+z\mathbf1_{\sigma_u\ne\sigma_v}$ with $z=\sqrt{3x^2+1}-2$. Indeed on a mixed triangle the average is $(1+z)(3+z)/3=x^2$. The conditional spin property holds given the deletions and open edges. The input from #12712 is the following marginal estimate in a graph ball $B_{2b}(y)$ with arbitrary fixed exterior spins. The probability of an open path from $B_{b+1}(y)$ to the outside of $B_{2b}(y)$ is at most
$$
\varepsilon_b=36\sqrt3\,t_*(b+1)(4b+1)\theta^b/(1-\theta).
$$
Only triangles touching that ball are needed, by stopping the path at its first exit.

A bad crossing for the switch visits some $y\in\partial B_q(v_i)$ and continues out of $B_{2b}(y)$. All edges incident to this smaller ball have both endpoints in the hidden collar, since $q-2b-1\ge k$ and $q+2b+1\le 2k$. Fix **spins only** off the smaller ball. All disclosed data and other signs are then determined by the local representation. The remaining spin law is the Gibbs law with those exterior pins. The auxiliary variables on triangles touching the ball, drawn conditionally independently per triangle given spins, have just the local coupling law. Thus the input applies with those pins. Average and sum over the $6q$ possible sites. This proves the conditional estimate.

## Comparison and limits

[Xiao Huang, #12273](https://github.com/xiaohuang-6/pc-1539-triangular-af-ising-cle6/blob/553d8367f99847ba076b395abffc528b84a4552c/proof.md) studies thermodynamics, coupling obstructions and CLE benchmarks. The [circuit switch in #12712](https://github.com/TianyuCodings/physics-commons-solutions/blob/f016dff0f84745bb0fa7ca1386cc4fb7afbb8a6f/PC-001539/README.md) builds on [Crawford, Glazman, Harel and Peled](https://arxiv.org/abs/2001.11977) and yields a one-point lower bound on the existence of a surrounding large loop. I use that principle to obtain a two-sided parity law after arbitrary disclosure outside hidden collars, including the relative probability of each simultaneous pattern. The result controls neither the number of windings beyond parity nor their shapes. It does not establish annular RSW or identify a scaling limit.

The check enumerates the local weights and tests the parity representation under disjoint flips on deterministic spin samples by extracting the actual dual polygons and using integer winding and diameter comparisons.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
