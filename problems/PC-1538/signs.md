# Signed polynomials for the triangular lattice

We give the finite algebra used in [the decay proof](solution.md). All parity calculations in this file take place over $\mathbb F_2$. Work on the rectangular quotient of the triangular lattice with periods $N,M\ge5$, writing the six directions in cyclic order as
$$
 e_0=(1,0),\quad e_1=(0,1),\quad e_2=(-1,1),\qquad
 e_{i+3}=-e_i\quad(0\le i<3).
$$
The axes form an angle of 60 degrees. Use $x=-\tanh(\beta/2)$. Expanding each bond weight as a spin-independent constant times $1+x\sigma_u\sigma_v$ and summing spins gives
$$
 \langle\sigma_a\sigma_b\rangle=\frac{Z_{ab}}{Z},\qquad
 Z=\sum_{\partial F=0}x^{|F|},\qquad
 Z_{ab}=\sum_{\partial F=\{a,b\}}x^{|F|}.                       \tag{1}
$$
Here $a\ne b$ and $\partial F$ is the set of odd vertices of the edge set $F$. We use the polynomials for complex $x$ as well.

## 1. The even expansion

Order vertices in any fixed order. Give each vertex six consecutive legs numbered $0,\ldots,5$. Let $K$ be skew symmetric with each diagonal block equal to the skew matrix with every strictly upper entry one. The only other nonzero entries, up to skew symmetry, are
$$
 K_{(u,i),(u+e_i,i+3)}=-x,\qquad i=0,1,2.
$$
For $s=(s_0,s_1)\in\{0,1\}^2$ let $K_s$ include an extra factor $\chi_s(e)=(-1)^{s\cdot h(e)}$ on these external edges, where $h(e)$ records crossings of the two period seams modulo two. This also applies to diagonal edges crossing both. Extend $h$ additively and $\chi_s$ multiplicatively to edge sets.

Selecting external edges $F$ in the Pfaffian expansion leaves a principal submatrix of the internal block at each vertex. Each must have even size, so $\partial F=0$. Every such principal Pfaffian equals one by the alternating expansion along its first row, including the empty case. Pull the selected legs to the front in order. With zero-based global indices the sign has exponent
$$
 \sum_{\text{selected legs}} \operatorname{index}
   -\binom{2|F|}{2}=0\pmod2,
$$
since each edge joins opposite index parities. The remaining external pairing has sign given by crossings of chords between paired legs in the linear order. This follows by counting inversions, since nested pairs give two inversions and interleaved pairs give one.

Define $Q(F)$ for **any** edge set by summing the number of these interleavings and the number of edges whose oriented tail precedes the head. The latter accounts for the minus sign of the upper entry when the chosen orientation is in order. Thus the term in $\operatorname{Pf}K_s$ is $(-1)^{Q(F)}\chi_s(F)x^{|F|}$ for even $F$. The polar form
$$
 B(F,G)=Q(F+G)+Q(F)+Q(G)
$$
is bilinear, and counts crossings between a chord of $F$ and a distinct chord of $G$. Addition of sets is symmetric difference.

## 2. Reducing signs to the two winding parities

For a cycle $C$ (any even subgraph) we have
$$
 B(F,C)=|F\cap C|+
 \sum_{(u,d)\ \text{leg of }F}
   \#\{j<d:(u,j)\ \text{leg of }C\}.                             \tag{2}
$$
Indeed a chord of $F$ crosses as many other chords of $C$ modulo two as there are $C$ endpoints strictly between its endpoints. Counting the $C$ endpoints preceding each of its two legs counts its own first endpoint once if shared, giving the correction. Earlier complete vertex blocks contribute zero by evenness of $C$.

For the boundary of an up triangle the pairs of legs are $(0,1),(2,3),(4,5)$. The second term counts the odd-numbered selected triangle legs, exactly one per shared edge, so $B(F,C)=0$. For a down triangle the pairs are $(1,2),(3,4),(0,5)$. At the last vertex the indicator of a preceding odd number of triangle legs is one on $1,\ldots,5$. Replace it by the indicator of leg 0 at the cost of adding the parity of the $F$ degree there. Now one counts the even-numbered triangle legs. Hence
$$
 B(F,C)=\mathbf 1_{\{u\in\partial F\}}
 \quad\text{for the down triangle with legs }(0,5)\text{ at }u. \tag{3}
$$
In both cases $Q(C)=0$. For a direct check order the three vertex blocks as in the displayed pairs. The up triangle has three forward edges and three interleavings, the down triangle two of each. Reordering vertex blocks does not change $Q(C)$ because both the full blocks and their selected subsets have even size.

Consequently $Q$ on cycles is unchanged by toggling faces. Modulo face boundaries the cycle space has dimension two. Indeed the cycle dimension is $3NM-NM+1$ by a spanning tree, and the $2NM$ face boundaries have just one linear relation as the dual graph is connected. A horizontal and a vertical circuit have independent seam parities. Each circuit has $Q=1$ since, in traversal order, all but the closing edge are forward and precisely consecutive edges interleave cyclically. Their polar pairing is one by (2) at their common vertex. Thus $Q(F)=q(h(F))$ for cycles, where $q(0)=0$ and $q(u)=1$ for the three other elements of $\mathbb F_2^2$.

Put $c_{00}=-1/2$ and $c_s=1/2$ for $s\ne00$. Since $\sum_s c_s(-1)^{s\cdot u}=(-1)^{q(u)}$,
$$
 Z=\sum_s c_s\operatorname{Pf}K_s .                              \tag{4}
$$

## 3. Two odd sites

Choose a simple path $P$ from $a$ to $b$. Add one leg at the **end** of each of those two vertex blocks, using the same internal upper entries one. The new legs have no external edge. Define a sign on each ordinary edge by
$$
 \eta(e)=(-1)^{B(P,\{e\})}.
$$
Multiply the external entries of the enlarged $K_s$ by these signs to obtain $K'_s$. Only $F$ with boundary $\{a,b\}$ contribute. The added legs shift the global indices of subsequent blocks. The change in the extraction sign is minus one because the first extra leg precedes exactly one odd block and the second precedes none. All relative orders among ordinary legs are unchanged. Therefore the coefficient sign apart from the seam character is
$$
 (-1)^{1+Q(F)+B(P,F)}
    =(-1)^{1+Q(P)+Q(F+P)} .
$$
As $F+P$ is a cycle we get
$$
 Z_{ab}=(-1)^{1+Q(P)}\sum_s c_s\chi_s(P)\operatorname{Pf}K'_s. \tag{5}
$$
Every term of each enlarged Pfaffian separately has degree at least the graph distance from $a$ to $b$.

Two locality properties will be used.

1. By (2)–(3) the product of $\eta$ along a face is positive except on the two down triangles with the distinguished vertex $a$ or $b$. Thus on any simply connected patch avoiding these faces the signs can be removed by assigning a sign to each vertex and conjugating all its legs by that sign. One obtains the signs by multiplying along paths from a basepoint, since the face products guarantee path independence.
2. We can make $\eta$ supported on edges incident to vertices of $P$. For any chord $e$, count preceding $P$ legs at its two endpoints as in (2), now retaining the contributions from complete earlier vertex blocks. These extra terms are a vertex function $f(u)=\sum_{v<u}\deg_P(v)\bmod 2$ at each endpoint. Hence multiplying $\eta(e)$ by $(-1)^{f(u)+f(v)}$ removes them. The remaining signs are one away from the path vertices. This conjugation changes all enlarged Pfaffians by the same global sign $(-1)^{f(a)+f(b)}$. We can incorporate it in (5), or keep only the absolute value of the sum. The localized signs depend only on the path and cyclic directions, independently of the rest of the torus.
