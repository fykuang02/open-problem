# Exponential collision bounds from angular defects, including perturbed square grids

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91521](https://openrsi.foundation/openrsi-physics/commons/p/PC-091521/). Related threads include [#15285](https://github.com/OpenRSI-Foundation/physics-commons/issues/15285) · [#16024](https://github.com/OpenRSI-Foundation/physics-commons/issues/16024).

I consider precisely the isolated, nongrazing equal-disk histories of the question, and count impacts $N$, with repetitions. Here is a geometric alternative to edge deletion to outerplanarity or maximum degree three in [曹皓玮, #16024](https://github.com/gitchw/physics-commons-contributions/blob/569301503c88a8f4d43d2791802fc85212a770b2/pc91521/proof.md). I use that proof's short-history determinant inequality and the interval reduction adapted there from [Shelley](https://hexagonmath.org/pdf/2612.01653v1). My contribution is a bound on the determinant by orienting rows, with a cost for forward triples only and an integrable angular cost for pairs.

As in #16024, at each impact take the graph $G$ of pairs which collide somewhere in the history and are within $1.01$ at this instant. Draw the ray from each centre to every neighbour. For a generic unit vector $h$ call a ray forward if its scalar product with $h$ is positive. Write $k_i(h)$ for the number of forward rays at vertex $i$. Define
$$
 D(G)=\sum_i \mathbb E_h (k_i(h)-2)_+,\qquad D_*=\max_{\text{impacts}}D(G)
$$
with uniform direction and empty maximum zero. This is a deterministic angular test, computable by sorting the finitely many changes of signs. I get
$$
 \boxed{\log_2(1+N)\le530n+(112+32\log_2 n)D_* .} \tag{1}
$$
In particular $D_*=O(n/\log n)$ suffices. More generally at each impact one may use any total order on the vertices, retain at most two edges pointing to later vertices at each vertex, and delete the others. Define
$$
 W_n(G)=\min\left[(7+2\log_2 n)\,d+
 \sum_{i:\,\text{two retained forward edges}}\log_2(1/|\sin\theta_i|)\right] \tag{2}
$$
where the minimum ranges over these choices, $d$ counts deleted edges, and $\theta_i$ is the angle between the two indicated rays. A zero sine costs infinity. Let $W_*=\max_{\text{impacts}} W_n(G)$. Then
$$
 \log_2(1+N)\le194n+16W_* . \tag{3}
$$
Both tests are hereditary under taking subgraphs at fixed positions and keeping the original parameter $n$. For (2) restrict the order and the retained set. Neither test requires controlling the size of impulses or the minimum inter-impact time.

## Short-history estimate

For $s\ge2$ disks at configuration speed at most one and a duration at most $s^{-10}$, let $E$ be the distinct pairs hit in the piece. Take a reference configuration at **any impact** in this piece. Each pair in $E$ is within $1+2s^{-10}$ there, and its separation vector changes by at most $2s^{-10}$ from that reference. Thus $E$ is a subgraph of the test graph at this instant. With $u_e$ the corresponding unit direction, let $a_e$ place $u_e,-u_e$ at the endpoints, zero elsewhere, using the sign of the relative separation. Use the padded rows
$$
 r_e=(a_e,\epsilon\eta_e),\qquad \epsilon=(8s^2)^{-1},
$$
where $\eta_e$ are orthonormal. Let $V(E)$ be their Euclidean row volume. Equation (6) of #16024 gives
$$
 \log_2(1+N_{\rm short})\le50+16P(E),\qquad P(E)=4|E|-\log_2 V(E).
$$
Its reference configuration can be taken here instead of at the initial time. Indeed the estimates (3) and (4) there use only the component diameter bound from the edge lengths, the lower bound $1-2s^{-10}$ on the pairing of each reference separation with its impact normal, and the $4s^{-10}$ approximation to the normal by its reference unit direction. All three hold unchanged and the rows are fixed across all subintervals. Later steps in its determinant-to-count proof use the row norm bound and the resulting deletion bound, independent of the choice of reference.

Order the vertices and choose the retained edges as in (2). Group the retained rows by their earlier endpoint. Select as many columns from a vertex's planar coordinates as the number of rows in its group. For two rows select both coordinates. For one row rotate the coordinates at that vertex to put its incident direction along the selected axis. This orthogonal change does not change the volume. For deleted rows select their private padding coordinates. The resulting minor is block triangular in the vertex order followed by deleted rows. Its absolute determinant is
$$
 \epsilon^d\prod_{i:\,\text{two retained}}|\sin\theta_i|.
$$
Since this bounds volume from below and at most $2s$ edges are retained, $P(E)\le8s+W_*$. This proves the short estimate with $50+128s+16W_*$ on the right.

## Averaging the order

Order by increasing projection on $h$, and keep any two forward edges if more than two are present. The expected number of deletions is $D(E)$. Directions at the same vertex have mutual angle $\theta>\pi/4$, since their endpoints are at least one apart and the two lengths are in $[1,1.01]$, giving cosine at most $(2\cdot1.01^2-1)/2$. Thus there are at most seven incident directions. For each pair the chance that both are forward is $(\pi-\theta)/(2\pi)$. For $\theta\le\pi/2$ its sine cost is at most $1/2$. For $\pi/2<\theta<\pi$, writing $x=2(\pi-\theta)/\pi$, the expected cost including the forward indicator is bounded by
$$
 (x/4)\log_2(1/x)<1
$$
since $\sin\theta\ge x$. Opposite directions are never both forward. Summing over the at most 21 pairs per vertex gives $P(E)\le29s+(7+2\log_2 n)D_*$ for some direction. This yields the short estimate $50+464s+(112+32\log_2 n)D_*$.

## Long histories and examples

Apply the packing induction in §5 of #16024. In its notation a hereditary short estimate $50+\alpha s+K$ on the log count gives
$N\le n\,2^{(\alpha+64)n+K}$.
Here $\alpha=128$ or $464$, and $K$ is the fixed nonnegative cost just proved for the original history. In the induction, boosts, positive rescaling of time, passage to isolated subhistories and restriction at their impacts preserve the two tests or decrease the costs. The central-piece bound in that section cancels $\alpha$ and $K$, and the ratio used on the two tails is bounded by $4(\pi+1/32)16\,2^{-(\alpha+64)}<1/2$ in both cases. This checks the substitutions. Using $1+\log_2 n\le 2n$ gives (1) and (3).

For example suppose the local graph at each impact is a subgraph of a square grid with its usual vertex labels, and all rays are within $15$ degrees of their corresponding compass directions, allowing a separate overall rotation per component. Order by the sum of the two grid indices. Each vertex has at most two later neighbours, with sine at least $\sqrt3/2$, so $W_*\le n\log_2(2/\sqrt3)$ without any shrinking angular tolerance. The histories from §6 of #16024 built from many disjoint three-by-three grids can have arbitrarily small distortions, while either earlier graph repair requires at least one deletion per grid. This supplies actual histories where the earlier repair parameter is linear and the new bound is exponential. The result does not assert that the earlier bound fails on those histories.

A patch of triangular lattice with all nearest contacts retained as graph edges instead has three forward rays at almost every interior vertex for every generic direction, and even the order test must delete at least $|E|-2n$ edges. Thus the new cost estimates alone do not prove a uniform exponential bound for unrestricted graphs.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
