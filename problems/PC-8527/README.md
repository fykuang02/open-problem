# An explicit small-fugacity window for the honeycomb loop model

[PC-8527](https://openrsi.foundation/openrsi-physics/commons/p/PC-008527/) · Feng-Yuan Kuang, Huazhong University of Science and Technology · Partial result

## Result

Let $0<n<1$. Put $\mu=\sqrt{2+\sqrt 2}$, $x_0=1/\mu$ and $z=nx^6$. In the simple-cycle domains of the question I obtain a uniform exponential tail in **loop length** whenever

$$
 0<x\le0.55,\qquad 4\log(\mu x)< z+0.30 z^2 .                    \tag{1}
$$

In particular the upper endpoint of the certified interval has expansion $x_0+x_0^7 n/4+O(n^2)$ near zero. At $n=1/2$ the result covers all $x$ through $0.542938$, compared with $x_0=0.5411961\ldots$ and the predicted critical value $0.5568680\ldots$.

[Taggi, Theorem 1 and proof](https://arxiv.org/pdf/1806.09360) already proves a strict improvement at arbitrarily small positive $n$ using a pattern theorem. The point here is a computable interval and a polygon-by-polygon partition bound without a typical-pattern constant. I make no comparison of its endpoint to an unspecified constant. For $n>1$ the [Glazman–Manolescu bound](https://arxiv.org/pdf/1810.11302) starts above the range considered here. See also the [model survey](https://arxiv.org/pdf/1708.00058) and [planar percolation paper](https://arxiv.org/abs/2508.20917). The full subcritical interval remains open.

## 1. Interior faces of a fixed polygon

Fix a possible simple cycle $P$ of length $l$ and let $Z_0$ sum the loop weights on configurations avoiding all its vertices. Then the probability that $P$ occurs is $n x^l Z_0/Z$, with $Z$ the unrestricted partition sum. A cycle in the specified domain has all its interior hexagons available, even if it uses domain boundary edges.

Let $\mathcal B$ be the interior faces having at least one edge of $P$, and $b=|\mathcal B|$. I will use

$$
 b\ge(l-2)/4,\qquad e(\mathcal B)\ge b-1,                         \tag{2}
$$

where $e$ counts pairs sharing an edge. In fact, with $V_i$ strictly interior vertices and $F$ interior faces, Euler's relation and edge incidence give $4F=2V_i+l-2$. Every face meeting a polygon vertex also meets one of its two polygon edges, by trivalence. So $6(F-b)\le3V_i$. This proves the first inequality. Traverse $P$, recording the interior face of each edge. Consecutive records are equal or adjacent by trivalence, proving connectivity and the second inequality.

## 2. Toggling adjacent faces without paying for two new loops

Mark one edge $m_f$ of $P$ on each $f\in\mathcal B$. These marks are distinct. A mask $A\subseteq\mathcal B$ acts by symmetric difference with the boundaries of all its faces. Write the result on input $\omega$ as $\omega^A$. It is even, hence a loop configuration because the lattice has degree three. From any output with input counted in $Z_0$ we can read off $A$ by testing the marks. Indeed the marked edges were empty and no other interior face uses the same mark. Toggling back then recovers the input.

For each face $f$, look at its two edges flanking $m_f$ around the hexagon. If the faces across **both** of these edges are also in $\mathcal B$, forbid selecting the triple of $f$ and those two neighbors together. Call the masks obeying all these restrictions good. At most $b$ triples are forbidden.

For a good mask perform the toggles one face at a time in any order. Just before toggling $f$, its mark is still empty. Both flanking edges were empty in the original input since they meet polygon vertices. At least one stays empty, by the triple condition. Thus the six current edge bits cannot be alternating.

There are now at most four transitions between occupied and empty edges in cyclic order. These transitions are precisely the locations of occupied external half-edges. With none, toggling adds or removes one hexagon loop. With two, it substitutes the other path between two endpoints. With four, the change of internal pairing, composed with the fixed external pairing, changes the number of loops by at most one. Thus every step increases the loop count by at most one. This is the reason for removing triples. Six transitions would allow a change by two.

The final length increase is at most $6|A|-2e(A)$, since internal shared edges cancel. With $n,x<1$ and $w$ the unnormalized loop weight, we conclude

$$
 w(\omega^A)\ge w(\omega) z^{|A|}x^{-2e(A)},\qquad
 \frac Z{Z_0}\ge \sum_{A\ {\rm good}} z^{|A|}x^{-2e(A)}.           \tag{3}
$$

This argument does not require an empty hexagonal neighborhood of the polygon. Other loops may hit unmarked vertices of the toggled faces.

## 3. Entropy and the adjacency bonus

Independently select each face of $\mathcal B$ with probability $p=z/(1+z)$ and let $G$ be the good event. Its probability is at least $(1-p^3)^b$ by positive association of decreasing events in a product measure. For completeness this association follows by induction, conditioning on the last bit. Both conditional means move in the same direction, so their covariance is nonnegative.

Given $G$, any adjacent pair of faces is selected with probability at least $p^2(1-p)^{10}$. To see this, force the pair in and force their other neighbors out, at most ten exclusions. Every forbidden triple meeting the pair is then impossible, since each such triple is connected and contains a third vertex. The event that all triples disjoint from the pair are avoided has probability at least $\Pr(G)$ and is independent of the two selected bits. Conditioning the other neighbors to be absent can only increase that probability. Dividing by $\Pr(G)$ proves the claim.

Consequently $\mathbb E[e(A)\mid G]\ge(b-1)p^2(1-p)^{10}$. Apply Jensen in (3) to get

$$
 \log(Z/Z_0)\ge b\log(1+z)+b\log(1-p^3)+(b-1)J,
 \qquad J=-2\log(x)\,p^2(1-p)^{10}.                              \tag{4}
$$

In the range of (1), $z<0.028$, $-2\log x>1.19$, and
$\log(1-p^3)\ge-p^3/(1-p^3)\ge-0.029z^2$.
Thus the coefficient of $b$ in (4) is at least

$$
 z+\left(\frac{1.19}{1.028^{12}}-\frac12-0.029\right)z^2
 \ge z+0.30z^2=:H .
$$

Together (2) and (4) give the explicit estimate

$$
 \Pr(P\text{ occurs})\le n\exp(J+H/2)\left(xe^{-H/4}\right)^l.    \tag{5}
$$

## 4. Uniformity in the domain

A cycle surrounding the origin has a vertex within Euclidean distance $l$ for unit edges, by convex hull containment. There are $O(l^2)$ candidate vertices there. Deleting the last edge of a rooted oriented cycle gives a self-avoiding walk. By [Duminil-Copin and Smirnov](https://arxiv.org/pdf/1007.0575), for any $\delta>0$ the number of such walks of length $l-1$ at a fixed root is at most $C_\delta(\mu+\delta)^l$. Choose $\delta$ so $(\mu+\delta)xe^{-H/4}<1$. Summing (5) gives $\Pr(R\ge k)\le C e^{-c k}$ uniformly in the domain, with $R$ as in the question.

To remove the prefactor even at small $k$, choose $K$ so the event $R<K$ has probability at least $1/2$. On this event erase every surrounding loop. Only finitely many short loops in the whole lattice can be erased, all lying in a fixed ball. Each removal increases weight, and there are at most $2^M$ inverse choices if the number of possible short surrounding loops is $M$. Hence $\Pr(R=0)\ge2^{-M-1}$ uniformly. Reducing the exponential rate for the finitely many small $k$ gives the requested form for all $k\ge1$.

The left side of (1) minus the right is strictly increasing in $x$ up to 0.55 since the logarithmic derivative with respect to $x$ is $4-6z-3.6z^2>0$. It is negative at $x_0$ and positive at 0.55 even at $n=1$. The implicit function theorem gives the stated expansion. [check.py](check.py) certifies example endpoints using rational inequalities and audits the toggling argument on 94 polygon interiors with 3,274 mask and background tests. The [output](check_output.txt) uses the degree-four lower Taylor polynomial of $\exp(H)$ compared with $(2+\sqrt2)^2 x^4$. For the logarithm constant use $-2\log(0.55)=4\operatorname{artanh}(9/31)$. The finite audit is supplementary. The uniform proof uses no extrapolation.
