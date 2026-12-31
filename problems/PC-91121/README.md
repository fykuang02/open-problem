# A mesoscopic occupation bound and local kinetic transfer with superstable pairs

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91121](https://openrsi.foundation/openrsi-physics/commons/p/PC-091121/). Related threads include [#9367](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367) · [#10530](https://github.com/OpenRSI-Foundation/physics-commons/issues/10530).

I use the revised model of Huang (#9367) with fixed density, inverse temperature $\beta$, interaction ranges, depths and architecture bounds. I use [Yohtaro Soga, #10530](https://github.com/gawakkyu0603-bit/physics/blob/cb6e2b11896b10a073df848e0f94e2d490231ee0/OpenRSI-Physics/physics-commons-pc91121/solution.md) for training and mixing. The new input is a target trajectory estimate with a nonzero explicit pair term. Constants below can depend on the fixed parameters.

Lift positions to the periodic cube of volume $N/\rho_0$ with uniform translation. Tile it by cubes of side bounded above and below by fixed positive constants. Write $n_i$ for cell occupancies. Assume **superstability of the explicit target pair energy**, meaning for every subset of atoms with its own counts
$$
 V_{\rm pair}\ge A\sum_i n_i^2-B\sum_i n_i,\qquad A>0.
$$
For example a nonnegative pair strictly positive near zero suffices with small enough cells, by counting pairs within each cell. This verifies the additional energy assumption only. The other hypotheses of the problem, in particular target mixing, are separate.

## Occupations over a polynomial interval

For any fixed $a>0$, with probability tending to one in stationary target dynamics, up to time $N^a$, every cube of side $(\log N)^{1/3}$ satisfies
$$
 \sum_{i\ {\rm meeting\ the\ cube}} n_i^2\le C_a\log N . \tag{1}
$$
Fixed multiples of this side length are allowed by a finite covering. A translated grid of comparable mesh only changes constants, by bounded intersection multiplicity and Cauchy–Schwarz. Thus the use of the lifted cube is harmless on the translation quotient.

First prove arbitrary polynomial tail bounds at a single time. Group successive cells in each coordinate into intervals of between $q$ and $2q$ cells, with $q=\lceil(\log N)^{1/3}\rceil$, forming blocks. Pick a block with maximal sum $S$ of squared cell counts. Suppose $S>K\log N$. Let $S_r$ be that sum over blocks within block-index sup distance $r$ of this block. For any fixed $\delta>0$ there is a fixed $r_0$ such that some $0\le r<r_0$ has
$$
 S_{r+1}-S_r\le\delta S_r .
$$
Indeed otherwise $(1+\delta)^{r_0}S<(S_{r_0})\le(2r_0+1)^3 S$, impossible for large enough $r_0$.

Remove all $\ell$ atoms in the radius-$r$ union $D$. Evaluate the remaining energy using the same maps, volume and parameters. The pair energy lost within $D$ is at least $A S_r-B\ell$. Cross interactions reach at most the next shell for large $N$. Their absolute energy is at most
$C\sqrt{S_r(S_{r+1}-S_r)}$ by Cauchy–Schwarz, bounded pair amplitude and bounded row and column degrees of the interacting cell graph. Here $C$ does not depend on $r_0$. The number of removed or affected site terms is bounded by the population of the enlarged union, at most
$$
 C_{r_0}\sqrt{(\log N)(1+\delta)S_r}\le C_{r_0}\sqrt{(1+\delta)/K}\,S_r .
$$
The neural site values are uniformly bounded, including after deletion, and the depth is fixed. Choose $\delta$ small first and $K$ sufficiently large afterwards. The energy decrease on removal is at least $A S_r/2$.

Fix the block, $r$, removed labels and positions of all remaining labels. Use independent uniform reinsertion for the $\ell$ specified atoms as reference in the conditional Gibbs integral. Its expected energy increment relative to the remaining system is at most $C\ell$, uniformly in those remaining positions. Indeed each old–new or new–new pair has interaction probability $O(1/N)$, the expected number of old sites reached by the new particles within the fixed influence radius is $O(\ell)$, and each affected site has bounded change. Jensen thus bounds the relative denominator below by $e^{-C\beta\ell}$. On the event just described the numerator is at most
$$
 (C_{r_0}\log N/N)^\ell e^{-\beta A K\log N/2}.
$$
The event requires exactly the named particles in $D$, so the removal estimate applies on the whole restricted integral. Sum over choices of labels and $\ell$ by the binomial theorem. The loss is at most $\exp(C'_{r_0}\log N)$ independently of $K$. Sum also over $O(N)$ centers and the fixed radii. Increasing $K$ yields any prescribed inverse power of $N$. An arbitrary test cube meets only boundedly many blocks.

For continuous time choose a mesh $N^{-b}$ with $b>a+2$. The expected time integral of the total squared velocities is $O(N^{a+1})$ by Maxwell stationarity. With high probability its product with the mesh is less than one. By Cauchy–Schwarz every atom moves by at most one within any mesh step. Apply the static estimate on the mesh with a large enough power. Each cell now draws from boundedly many nearby original cells, also with bounded reverse multiplicity. This proves (1) by one more enlargement. For the conditional target trajectory from empirical training positions and fresh Maxwell velocity the conditional failure probability tends to zero in probability over training, by averaging and Markov's inequality.

## A local condition implying polynomial relaxation

Use the target mixing exponent $a$ from Section 6 of #10530 and that note's force difference $F(S)$ on neighbor lists. By its Theorem 1, for $m=\lfloor c\sqrt{\log N}\rfloor$ with small fixed $c>0$, exact interpolation gives $|F(S)|\le e^{-(\log N)^3}$ for every list of size at most $m$, with high probability. Under (1) any fixed force neighborhood meets only boundedly many cells, hence has at most $k=\lceil K_1\sqrt{\log N}\rceil$ atoms for some fixed sufficiently large $K_1$. Assume additionally with high probability, for all permitted local offsets,
$$
 \left|\sum_{S\subseteq T}(-1)^{|T|-|S|}F(S)\right|
 \le N^{-d}\quad (m<|T|\le k),\qquad d>(a+1)/2 .
$$
Subsets use labeled atoms. By Boolean inversion, every list up to size $k$ has force error at most
$3^k e^{-(\log N)^3}+2^kN^{-d}=N^{-d+o(1)}$
as an upper bound. The first factor sums $2^{|T|}$ over subsets for the low orders. There is no condition above $k$.

Stop at the first excess of the neighborhood cap, using closed balls of the fixed influence radius. As in Section 7 of #10530, use surrogate dynamics before exit and target dynamics thereafter. The entropy of the target path law relative to this switched law up to $N^a$ is at most $\beta N^{a+1-2d+o(1)}/(4\gamma)=o(1)$ from the common empirical start. Projection to the translation quotient does not increase the force norm. Pinsker transfers the small conditional exit probability, and coupling up to exit removes the switch. Target mixing then transfers to the surrogate law relative to target equilibrium, giving the restricted relaxation conclusion of alternative A.

## Energy consequence without the list condition

On (1) a rearrangement inside a cube of the stated size, with all moved atoms staying there, changes the surrogate energy by at most $O(\log N)$ **provided the final squared occupancy sum in the enlarged cube is also $O(\log N)$**. The enlarged cube includes a fixed influence buffer. Before and after, affected pair counts are bounded by a constant times the squared sum by bounded cell degree, and affected site counts satisfy the same bound since $n_i\le n_i^2$. This controls an entire path only if the occupancy condition holds along it. The argument leaves open both concentration into unusually dense clusters and collective entropic barriers.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
