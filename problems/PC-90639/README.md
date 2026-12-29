# A low-activity exclusion window for nematic order of square-lattice rods

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90639](https://openrsi.foundation/openrsi-physics/commons/p/PC-090639/) · Research extension · Pending independent review

For length-$k$ rods on $\mathbb Z^2$ at common fugacity $z$, the high-activity constructions of [#5339](https://github.com/OpenRSI-Foundation/physics-commons/issues/5339), [#5526](https://github.com/OpenRSI-Foundation/physics-commons/issues/5526), [#5651](https://github.com/OpenRSI-Foundation/physics-commons/issues/5651) and [#5866](https://github.com/OpenRSI-Foundation/physics-commons/issues/5866) concern existence of a nematic phase. For background see [Disertori and Giuliani](https://arxiv.org/abs/1112.5564), [He](https://arxiv.org/abs/2607.10510) and the [source correction #7551](https://github.com/OpenRSI-Foundation/physics-commons/issues/7551). We do not assume the contour bounds or the transcribed density estimates.

**Exclusion result.** For $k=7$ the Gibbs measure is unique at every $0<z\le0.060799$. For each fixed $c<e(192/91)^{1/4}=3.27611\ldots$ the same holds through $z=c/k^2$ for all sufficiently large $k$ if $c>0$. Therefore these intervals cannot host the requested nematic phase. The degree-only tree estimate would give the asymptotic constant $e$. This addresses where to search for order. It leaves the existence question at length seven open.

## Rod-centered transfer

Take the conflict graph of all rod placements, with overlap as adjacency. The state of a rod is occupied or vacant at hard-core activity $z$. Conditioning on the exterior is compatible with this graph description: one can expose any finite set of placements by taking a lattice region containing their union and conditioning further on all other placements meeting that region. Thus uniqueness on the graph suffices. The unique Gibbs law is rotation invariant.

For the ordered neighbor recursion, as in [the walk-tree proof for #10504](https://github.com/JD-AI-Research-Labs/physics-commons-pc13625/blob/9ffaeae3cd6f944f388ee94e13dc1764f89cd090/squares.md), independently permute the neighbors at each site of this graph. A call at vertex $v$ returns the odds
$$
R(v)=z\prod_{j=1}^{m}(1+R_j)^{-1},
$$
where child $j$ is evaluated after deleting $v$ and all its neighbors later in that order, starting with the subgraph of the current call. This follows by exposing the necessary neighbor vacancies from last to first. For a given self-avoiding path of recursive calls, at each start vertex every later neighbor on the path must precede its immediate successor in the order. Retain only the comparisons with vertices two and three steps ahead. If $j$ of these two are neighbors, the probability of passing those comparisons is $1/(1+j)$. Sampled orders at the distinct start vertices are independent.

Use doubled center displacements and axes parallel and perpendicular to the current rod, with positive directions always aligned with the coordinate axes. There are $D=k^2+2k-2$ step labels:
* a crossing step $(a,b,1)$ with both components in $S_k=\{1-k,3-k,\ldots,k-1\}$, switching axes,
* a parallel step $(2a,0,0)$ with $1\le |a|<k$.

Concatenate by adding the next first two coordinates in swapped order if the current parity is odd, and adding parities modulo two. For the resulting triple $(x,y,q)$ the endpoint relation to the start is
$$
r(x,y,q)=
\begin{cases}
-1 &(x,y,q)=(0,0,0),\\
1 & q=1,\ \max(|x|,|y|)\le k-1,\\
1 & q=0,\ y=0,\ 0<|x|\le 2k-2,\\
0 &\text{otherwise}.
\end{cases}
$$
The parity constraints of the center lattice make these exactly the return, crossing and parallel overlap tests.

Form a nonnegative transfer matrix on pairs of labels. Its only possible nonzero entry from $(a,b)$ to $(b,c)$ is
$$
w(a,b,c)=
\begin{cases}
0 & r(ab)=-1\ \text{or}\ r(abc)=-1,\\
1/(1+r(ab)+r(abc)) & \text{otherwise}.
\end{cases}
$$
Here juxtaposition means concatenation. Sum the products over all words of length $n\ge2$. This is $\mathbf1^\top T^{n-2}\mathbf1$ and bounds the expected number of calls at depth $n$ from above. Indeed we have enlarged the set of self-avoiding paths and have ignored the missing final two-step comparison. No independence is being imposed on words with a repeated vertex.

## Consequence of a growth bound

Let $\rho(T)\le h$, $h>1$. Then
$$
 z<L(h)=h^h/(h-1)^{h+1}
$$
implies exponential strong spatial mixing in graph distance. Here are the details to specify the use of the tree theorem. Choose $h<b<\Delta$ with $L(\Delta)=z$. The level expectations are $O_b(b^n)$ by finite matrix powers. Markov's inequality and summability give one realization with counts $O_b((1+n)^2b^n)$ at all levels. Translate and rotate the orders as needed to each root. The same count bounds cover induced subgraphs, since deleting vertices before the recursion only eliminates paths when the original priorities are restricted at every call.

Use [Sinclair et al., Lemmas 3.3, 4.1 and 4.3](https://arxiv.org/abs/1410.2595), with message $\operatorname{arsinh}\sqrt R$. For their exponent $p>1$, a parent message difference to power $p$ is bounded by $1/\Delta$ times the sum of child differences to that power. Two feasible boundaries differing at graph distance at least $n+2$ give the same recursion through depth $n$ after removing pinned sites and neighbors of occupied pins, unless the root is fixed identically. Iterating the estimate gives an upper bound $O((1+n)^2(b/\Delta)^n)$ on the root difference to power $p$, since terminal odds lie in $[0,z]$. This gives uniqueness by factoring finite vacancy events through common pins and applying inclusion-exclusion.

In the calculation for $k=7$, take $x=(6T)^{21}\mathbf1$. Integer multiplication checks $Tx\le(23101193/500000)x$. The zero coordinates of $x$ correspond to states from which no walk of length 21 survives. Hence their induced matrix is nilpotent and they cannot lead to positive coordinates. Restricting to positive coordinates and using the weighted sup norm proves the spectral bound. With $h=23101193/500000$, put $y=1/(h-1)$. The identity $L(h)=y\exp[h\log(1+y)]$ gives $L(h)>0.060799$ by truncating the alternating logarithm after eight terms and the exponential through degree 18, both lower bounds here.

## Long rods

For four independent uniform step labels $a,b,c,d$, the square of the Frobenius norm of $T^2$ is
$$
 D^4\,\mathbb E[w(a,b,c)^2w(b,c,d)^2],
$$
since the intermediate pair is uniquely determined. This bounds $\rho(T)^4$ from above. For an upper bound put a factor equal to one unless its three steps are crossings with an endpoint that overlaps the starting rod, in which case the unsquared weight is at most $1/2$. Let $p$ be the probability of this three-step event and $p_2$ the probability of both overlapping events. The expectation is at most $1-3p/2+9p_2/16$.

Conditional on crossings, the coordinate swaps leave all scalar step coordinates independent uniform on $S_k$. Given a sum $2i$ of two consecutive scalar steps, of probability $(k-|i|)/k^2$, a third value completes an overlap in that coordinate with probability $q_i=(k-|i|)/k$. For both triples condition on the middle two scalar steps, leaving the outer steps independent. Hence
$$
 p=(k^2/D)^3\left(\sum_{|i|<k} q_i^2/k\right)^2
   =(k^2/D)^3\left(\frac{2k^2+1}{3k^2}\right)^2,
$$
$$
 p_2=(k^2/D)^4\left(\sum_{|i|<k} q_i^3/k\right)^2
   =(k^2/D)^4\left(\frac{k^2+1}{2k^2}\right)^2 .
$$
The bound on the expectation tends to $91/192$. Taking $h=D(1-3p/2+9p_2/16)^{1/4}$ and using $hL(h)\to e$ proves the claimed asymptotic window.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. The standard-library script uses integer transfer powers and rational activity bounds. At length seven it also checks the overlap test directly against lattice site intersections. Floating point estimates are diagnostic only. See [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with derivation, checks and writing. This note has no assigned grade.
