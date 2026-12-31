# A sublinear pivot and edit criterion for fixed-knot lattice entropy

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91352](https://openrsi.foundation/openrsi-physics/commons/p/PC-091352/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

Use the edge-set convention in [#13180](https://github.com/OpenRSI-Foundation/physics-commons/issues/13180). A move may replace an arbitrary consecutive string of step directions by its image under one signed permutation of the three axes. It can also insert or delete one step anywhere. The first operation includes rigid rotations of arbitrarily long subarcs about their endpoint chord whenever the rotation is a lattice symmetry. Intermediate strings need not be polygons. Only the starting and terminal polygons must be self-avoiding and closed. Changing the root or reversing traversal is free. This is a cost on representations, not a claim that physical polymer motion permits intersections.

Write $b_*(P)$ for the minimum move count from $P$ to **any unknot**, with no restriction on the intermediate strings and no identification of mirrors when counting the starting polygons. Then for every realizable fixed $K$ there is $k_K<\infty$ such that, along even $n$, for $k_K\le k(n)=o(n)$,
$$
 \lim n^{-1}\log\#\{P: |P|=n,\ {\rm type}(P)=K,\ b_*(P)\le k(n)\}
 =\log\mu_U .
$$
There is also a quantitative obstruction. If $p_n(K)\ge\mu_U^n e^{\delta n}$ on a subsequence, then except for an exponentially small fraction on it **every** route to the unknot takes at least $c_\delta n$ operations. The same lower bound holds for the cost to reach a polygon with at most $c_\delta n$ individually trivial vertex blocks as defined in [#14648](https://github.com/OpenRSI-Foundation/physics-commons/issues/14648), with $c_\delta$ sufficiently small.

## Counting backwards through many possible moves

Root and orient the original polygon once. Track its original steps as distinct tokens. The original tokens surviving at the end are in their original cyclic order, up to a common reversal. One can absorb every intermediate reversal in the chosen traversal, since negating all steps commutes with signed permutations. Each interval operation marks a contiguous circular interval of the final surviving original tokens, including possibly none or all. Its two boundaries impose at most two cuts. Thus on their ordered alignment the accumulated matrices are constant on at most $2k+1$ linear pieces after fixing the starting cut. This statement allows overlapping, interlaced intervals and noncommuting rotations. A direct count of operation histories would cost a factor of order $n^{2k}$ and would lose the desired range.

Assume $0\le k<n/4$. For a fixed terminal polygon of length $m\in[n-k,n+k]$, choose a root and orientation on it in at most $2m$ ways to match the original linear order of the surviving tokens. Mark at most $k$ positions as insertions there, and at most $k$ original positions as deleted. Fill deleted positions with arbitrary directions, then choose the cuts and one inverse matrix per piece. Reconstruction of the entire original direction string determines the original polygon up to translation. Invalid choices only overcount. Writing $B(N,j)=\sum_{i=0}^j\binom Ni$, the number of possible originals per target is bounded by
$$
 2m B(m,k) B(n,k) 6^k B(n,2k)48^{2k+1}. \tag{1}
$$
The logarithm is $O(\log n+k\log(en/k))$ for positive $k$, uniformly over all lengths in the range. Multiplying by $p_m(U)$ and summing over the at most $2k+1$ lengths proves the upper exponent for sublinear cost, using the stated existence of the unknot growth constant. It imposes no box-triviality test on the original strands.

For the lower exponent use the [proposal's constant-size insertion](https://github.com/OpenRSI-Foundation/physics-commons/issues/13180). Join a fixed representative of $K$ across a unit gap to a deterministic extreme edge of a translated unknot by replacing the two facing parallel edges with their two cross edges. Use a proper lattice rotation of the fixed knot to align the two edges. The separating plane meets the result in exactly the two cross edges and gives the connected sum. For fixed representative length $g$, the length increases by $g$, and multiplicity is at most polynomial by specifying the join plaquette in the result. Replacing the detour of $g+1$ steps by the original step takes at most $g+2$ moves. This proves the lower rate with $k_K=g+2$.

## Exponential rarity with a more permissive target

For any terminal length $m$, [#14648, Theorem 1](https://github.com/gitchw/physics-commons-contributions/blob/ff2b5fe40298dc480e4ae96d8af61d2b38c22cb1/pc91352/proof.md) bounds the count of targets with at most $j$ trivial blocks by
$\mu_U^m j[48000e(m/j)^5]^j$. I use this result as an input only here. For $k=j=\lfloor cn\rfloor$, $0<c<1/4$, multiplying by (1) and summing gives a rate at most
$\log\mu_U+O(c\log(e/c))+o(1)$.
The same estimate for unknot targets follows directly by their growth constant. Choose $c$ small enough to make both excess rates below $\delta/2$. Division by the assumed fixed-type count gives the assertion after decreasing the constant if necessary. Neither this argument nor a bounded number of topological crossing changes guarantees a low-cost lattice route for every fixed-type polygon.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The finite checks supplement the argument and do not verify the general theorem or external inputs.
