# Local transformation with the normalization retained

We use the **spin** transformation of [OpenAI, Sections 5.1–5.2 and 6.1](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf), including its carrier and anchor conventions. This note gives a derivation of the estimates needed here. In particular they apply to rectangular tori, keep the scalar at each step and are estimates in absolute value before cancellations. The only reference probability used in this step is the critical nearest-neighbor model.

## The map

Use the max metric with periodic distances on a torus. A list $h$ has entries $f_{A,z}$ supported on finite connected sets $A$ with anchor $z\in A$. Functions with the same index are added. Write $B_r$ for a closed square of radius $r$ about zero and use the norm
$$
 n_r(A)=|A+B_r|/r^2,\qquad
 \|h\|_r=\sup_x\sum_{A\cap B_r(x)\ne\varnothing,\ z\in A}
 e^{n_r(A)}\|f_{A,z}\|_\infty .
 \tag{1}
$$
Here $A+B_r$ denotes thickening. Take $R=br$ for a sufficiently large fixed integer $b$. On a torus require $R$ at most a sufficiently small constant times the shorter period. Use $M=\lceil(\log b)^2\rceil$. A short carrier, with $n_r(A)\le M$, fits strictly inside $B_R(z)$ by the path estimate below. For such an entry put $g=P_{R,z} f$, its nearest-neighbor conditional mean given the cutting square's boundary spins, on carrier $B_R(z)$. For a long entry take $g=f$ on $A$. The interior law in the former rule depends only on the boundary, with the internal couplings fixed at criticality. The rule is identical in every embedded square.

Form the exponential series of the sum of the entries in finite volume, using ordered tuples and the factor $1/k!$ at order $k$. Join two occurrences when their sets $U_i=A_i+B_{2R}$ intersect. Replace each isolated occurrence by $g_i$, leaving all other factors as they are, and call the resulting series $W$. Repetitions are allowed and touch each other. Conditional on the exterior of the interiors being averaged, the isolated short factors integrate independently and no retained factor uses any of those interiors. Hence
$$
 \mathbb E_0 W=\mathbb E_0\exp\left(\sum f_{A,z}\right).
$$
Take the logarithm of $W$ pointwise as a power series. Its coefficients vanish on disconnected tuples as shown below. Keep the linear rule above. At higher order use the union $Q=\bigcup_i U_i$ as carrier and divide the coefficient equally among the $k$ input anchors, counting repetitions. For estimates alone use $Q=U_1$ also at order one.

Subtract from each entry its expectation under **independent uniform spins**. This is the same projection $\pi$ as in the plane transformation. The retained list is $\mathcal R h$. Denote the removed numbers by $c_{A,z}$, with output indices. In finite volume we have the exact identity
$$
 \mathbb E_0\exp\left(\sum f_{A,z}\right)
 =\exp\left(\sum c_{A,z}\right)
 \mathbb E_0\exp\left(\sum (\mathcal R h)_{A,z}\right).
 \tag{2}
$$
Convergence and analyticity near zero follow from the next estimates. On the infinite lattice the coefficients define lists by local sums. No infinite-volume partition function occurs in this definition.

## Absolute bounds

The following three estimates hold on both geometries with uniform constants. In the last one the constant may depend on $b$.
$$
 \operatorname{diam} A\le C r n_r(A),\qquad
 n_R(U(A))\le C(1+n_r(A)/b),\qquad
 A+B_{5R}\ \text{is covered by at most } C_b(1+n_r(A))\ r\text{-squares}.
 \tag{3}
$$
For the first, along a path to distance $D$ take points at successively increasing distances spaced $3r$ apart. Their disjoint $r$-squares supply area of order $Dr$ if $D\ge 3r$. For the second, use a maximal set in $A$ at mutual distances greater than $6R$. The $9R$-squares cover $A+B_{3R}$. If there are two or more centers, a path from each to another exits radius $R$ and its initial part supplies thickened area at least $cRr$ inside radius $2R$. These contributions are disjoint. Covering the enlarged squares by $r$-squares also gives the third bound. The estimates use only the size of the shortest period for the lower bounds on box areas.

Here is a direct bound on the order-$k$ coefficient on a specified tuple, prior to division by $k!$. Let $G$ denote its contact graph. Its absolute sup norm is at most
$$
 2^{k-1}\sum_{T\ {\rm spanning\ tree\ of}\ G}
               \prod_i\|f_i\|_\infty .
 \tag{4}
$$
To see this, view a connected block of labels as a polymer, of weight the original product for size at least two and the averaged or unchanged function for size one. The tuple weight in $W$ is the sum over partitions into connected blocks of the products of the weights times the indicator of no contacts between blocks. Exactly one partition survives. Expand the indicator as the product of $1-{\bf1}_{\rm contact}$ over block pairs. Grouping graphs into their connected components gives the exponential formula, so the logarithm retains exactly connected block graphs, with sign $(-1)^{\#\text{edges}}$. This argument can be made with distinct square-zero labels for the occurrences, then polarized back to the Taylor series.

For a fixed block partition the absolute value of that alternating graph sum is bounded by the number of block spanning trees. Indeed order the contact edges and group connected subgraphs by their greedy minimum spanning tree. Edges outside the tree larger than every edge on the corresponding tree path can be added freely, and no others can occur. The alternating sum over each such interval has absolute value at most one. For each block choose an internal tree and for each edge of a block tree choose a witnessing contact. Their union is a spanning tree of $G$. Marking the edges between blocks recovers the partition and block tree. This proves (4), including the disconnected case.

For a root test $Q\cap B_R(x)\ne\varnothing$, designate any witnessing vertex as root at a cost of at most $k$. Its carrier meets $B_{3R}(x)$. Sum (4) with the weight $e^{2n_R(Q)}$. By (3) and subadditivity, for sufficiently large $b$ this is at most $C^k\prod_i e^{n_r(A_i)/2}$ as a weight. Each child has to meet $A_{\rm parent}+B_{4R}$. The cover (3) costs $C_b(1+n_r(A_{\rm parent}))$ in the child sum in (1). The first vertex costs $C_b$ blocks. Thus at a vertex with $d$ children the remaining budget absorbs the covering factors by
$$
 e^{-s/2}(1+s)^d\le C^{d+1}d!,\qquad s=n_r(A).
$$
Summing from the leaves upwards leaves $(C_b\|h\|_r)^k\prod_i d_i!$ for a tree. Summed over rooted labeled trees the factorials count orderings of children. There are at most $4^{k-1}k!$ rooted ordered labeled trees by the contour encoding. This includes the possible roots. Division by $k!$ gives a convergent geometric majorant. Anchor splitting does not increase it. The same proof with one specified input changed gives a Lipschitz bound on a smaller ball by summing the $k$ positions for the difference.

Consequently the preprojection, scalar and projected lists have rooted bounds $C_b\|h\|_r$ and Lipschitz constant $K_b$ on a common small ball, even if summing the absolute terms with test weight $e^{2n_R(Q)}$. In the ordinary output norm one power of this weight remains available, giving the extra factor
$$
 e^{-cD/R}\quad\text{on tuples with }\operatorname{diam} Q\ge D
 \tag{5}
$$
by the first bound of (3) for the connected set $Q$. Projection costs at most two. In finite volume the exponential of the convergent log series agrees with $W$ by Taylor expansion, proving (2). The preliminary step to fixed $r_0$ applies the short rule to every isolated microscopic entry. The input carriers have bounded range and there are only finitely many shapes. The sum at each contact then costs a fixed constant, and $n_{r_0}(Q)\le Ck$, giving the same statements with constants depending on the microscopic interaction and $r_0$.

## From a rooted bound to a scalar density

Apply the anchor count from Section 5.4 of the cited preprint (used there for short fields) to translation-invariant scalar lists, in particular to the discarded scalar differences. Suppose the list is translation invariant. For any translation-invariant selection of the tuples, write $s$ for the sum of their scalar contributions anchored at the origin. This equals the total divided by the volume on a torus. If the rooted absolute bound with output radius $R$ is $B$, then
$$
 |s|\le B/(2R+1)^2 .
 \tag{6}
$$
In fact the block at zero counts every entry anchored at any point in $B_R(0)$, and each anchor has the same sum of absolute values. The same estimate applies to differences and tails. It also bounds the sum of the sup norms per anchor of a translated nonscalar list. Keeping this factor of inverse area is essential in summing errors down to the last scale.
