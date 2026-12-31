# A long-distance spin correlation test for stiffness and finite twists in the random J–Q model

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90862](https://openrsi.foundation/openrsi-physics/commons/p/PC-090862/) · [Research log](log.md) · [Verification](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and checks. Partial result for expert review.

Use the Hamiltonian and singlet in [#7207](https://github.com/OpenRSI-Foundation/physics-commons/issues/7207), $N=L^2$, $L\ge32$ even. Fix any positive exchange realization in the specified range. Let $E(t)$ be the lowest energy with **total** horizontal twist $t$ (phase $t/L$ on rightward bonds including those of columns), and $\rho=E''(0)$. Write $d_x$ for circular horizontal distance, and
$$
 T=\sum_{\{i,j\}:d_x(i,j)\ge L/16}
 |\langle\mathbf S_i\cdot\mathbf S_j\rangle|,\qquad W=\sum_b J_b+2NQ.
$$
Then
$$
 0\le\rho\le 200 W T,\qquad
 0\le E(t)-E(0)\le400 W T\min(1,t^2)\quad(T\le1/8).
$$
The restriction on $T$ applies only to the finite-twist bound. In particular the annealed exponential decay contemplated in milestone 2 forces exponentially small mean stiffness **and** exponentially small mean maximum twist response, without a gap assumption. Indeed $W\le(4+2Q)N$, $\mathbb E T\le C N^2e^{-L/(16\xi)}$, and the crude bound $E(t)-E(0)\le W$ covers exceptional samples by Markov's inequality.

[Theorems 1 and 5](https://github.com/DavetheSlayer/physics-commons-solutions/blob/0b316d4faa5c7a158d19a94d7e854ffc771f4dfc/pc-90862/proof.md) of [#7964](https://github.com/OpenRSI-Foundation/physics-commons/issues/7964) give the singlet, diamagnetism and a short-distance upper bound on stiffness. The moment tail of [#12616](https://github.com/OpenRSI-Foundation/physics-commons/issues/12616) addresses strong column coupling. The present implication uses distant correlations at arbitrary coupling. It does not show positive stiffness or decide either magnetic disorder or exponential decay.

## Positive pair expansion

Apply the diagonal Marshall change of sign on one sublattice so an oriented singlet becomes $(|{+}{-}\rangle+|{-}{+}\rangle)/\sqrt2$. For bipartite perfect pairings $D$ denote the resulting products by $|D\rangle$. The ground vector has a representation $\psi=\sum_D c_D |D\rangle$ with $c_D\ge0$. Indeed, a projector fixes its own pair and reconnects two different pairs with factor $1/2$ by contraction. Thus powers of $-H$ preserve this cone. Normalized powers starting with a nearest-neighbor pairing converge by ground-state simplicity, nonzero overlap and $-H\ge0$. The cone is closed since each nonnegative coefficient of a unit vector is at most one by nonnegative overlaps.

Use the probability weights $c_D c_F\langle F|D\rangle$. The overlay consists of even alternating loops including doubled edges. The overlap counts two independent spin assignments per loop times $2^{-N/2}$. Hence
$$
 \Pr(i,j\text{ on one loop})=\frac43|\langle\mathbf S_i\cdot\mathbf S_j\rangle|
$$
by the diagonal spin product and singlet symmetry. Let $R$ count unordered distant pairs as in $T$ lying on one loop. Then $\mathbb ER=4T/3$ under this pairing law.

## Twisted trial and the geometric estimate

Choose a horizontal displacement $\delta_{ab}$ from the second to the first endpoint of every oriented pair, using a shortest lift with fixed tie choice. In its two spin assignments multiply the amplitudes by $\exp(\pm it\delta_{ab}/(2L))$, the plus sign corresponding to up on the first endpoint. This gives $|D_t\rangle$ and $\psi_t$ with the same coefficients. Reversing an edge reverses the displacement. On local bonds the projector onto the twisted pair is exactly the twisted Hamiltonian factor, up to the common choice of sign for $t$.

The twisted overlap divided by the original overlap is $\prod_\gamma\cos(t w_\gamma/2)$, with $w_\gamma$ the integer horizontal winding along each loop, summing signed displacements and dividing by $L$. This follows by summing the two spin assignments on the loop, since bra and ket phases alternate. The same formula holds for a matrix element with a twisted bond or column inserted. For each of its disjoint bonds split the two affected sites into bra and ket copies and join the two bra copies by that bond and the two ket copies by that bond. This again gives loops with alternating conjugate and direct amplitudes. Each split adds one pair of edges and changes the loop count by at most one. Thus at zero twist the ratio of the inserted matrix element to the original overlap is positive and at most one.

Call an original loop broad if it has a pair at horizontal distance at least $L/8$. If its length is $m$, each of its vertices is at distance at least $L/16$ from one of these endpoints. It therefore contributes at least $m/2$ pairs to $R$. Write $B$ for the total broad length, so $B\le2R$. A remaining loop lifts to an interval of length at most $L/4$ around any chosen vertex and has zero winding. All such loops touched by one insertion lift together with its bonds to an interval of length at most $L/4+2<L/2$, using the horizontal span of the column. Consequently no winding occurs unless a broad loop exists.

In either overlay, original broad edges contribute at most $B/2$ to the sum of absolute windings by the shortest lift convention. For a modified loop, the portions made of narrow original edges and insertion edges telescope inside the common interval just described. There are at most $B$ such nonempty runs adjacent to broad edges across all modified loops, each contributing at most $1/2$. Unmodified narrow loops contribute zero. Thus $\sum |w_\gamma|\le B$. To bound the square without losing another volume factor, for an original broad loop choose a vertex minimizing the number $k$ of vertices at distance at least $L/16$ from it. With $R_\gamma$ its distant pair count, $k\le 2R_\gamma/m$. A cut opposite this vertex is crossed by at most $2k$ of its edges, since every crossing has a far endpoint. Its squared winding is at most $4k^2\le8 R_\gamma$.

For modified loops at most six original loops are touched. Each touched original broad loop is cut into at most six arcs, at most six arcs in total over all touched loops since at most six vertices are split. Along each arc, absolute net displacement divided by $L$ is at most the number of crossings of that original loop's chosen cut plus one. Summing these arc bounds and adding the narrow runs (at most six) gives at most $2\sum k+9$ for the sum of absolute modified windings. If a modified winding is nonzero at least one touched loop is broad. By Cauchy–Schwarz and $k^2\le2R_\gamma$, the sum of squared windings, including untouched loops, is therefore bounded by
$$
 \sum_\gamma w_\gamma^2\le (2\sum k+9)^2+8R\le266R.
$$
If there are no modified windings the bound follows directly from the original estimate.

## Variational comparison

Put $A(t)=\langle\psi_t|-H(t)|\psi_t\rangle$ and $Z(t)=\|\psi_t\|^2$. The product of cosines has deficit at most $\min(2,t^2\sum w_\gamma^2/8)$ and is unchanged when $R=0$. Thus
$$
 1\ge Z(t)\ge1-2\mathbb ER,\qquad
 0\le A(0)-A(t)\le W\mathbb ER\min(2,266t^2/8).
$$
For $Z(t)>0$ diamagnetism and the variational principle give $0\le E(t)-E(0)\le[A(0)-A(t)]/Z(t)$, using $A(0)\ge0$. At zero $Z(0)=1$ and the simple eigenvalue is analytic. Taking the quadratic limit, or using $Z(t)\ge2/3$ when $T\le1/8$, proves the asserted bounds with slack.

The check contracts a six-site example by independent spin enumeration, comparing the overlap and the three-bond insertion to the loop formula.

## Reproduction

From this folder run `python -B -X utf8 check.py` with Python 3.11 or later.
