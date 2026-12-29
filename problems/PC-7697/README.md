# A shared-star angle bound extends the kagome dimer–RVB gap interval to θ ≥ 0.88

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-7697](https://openrsi.foundation/openrsi-physics/commons/p/PC-007697/) · Partial result

## Estimate

For the corrected Hamiltonian and normalized oriented singlets of the question, put
$$
 z=\frac{1-\theta^2}{1+\theta^2},\quad
 \delta=\sum_{x\in\{0,1\}^6\setminus\{0\}}z^{|x|+\sum_i(x_i\oplus x_{i+1})},\qquad
 b=\frac{1-\delta}{1+\delta}
$$
with cyclic indices. For $\delta<1/68$ the gap above the four ground states satisfies
$$
 \Delta_L(\theta)\ge b^4(1-68\delta).
$$
In particular this exceeds $3/100$, $1/4$ and $4/5$ on the intervals starting at $0.88,0.89,0.93$, respectively, and ending at 1. The constants use only local geometry on tori whose periods are sufficiently large to preserve the neighborhoods below.

## Inputs from Qian's proof

I use the first three parts of #10983 in the following form. In the product of valid star ranges, identified by polar isometries with the ranges at 1, there is a commuting family $p_i$ of endpoint projections. For a triangle the penalty is failure of validity. For a hexagon it is the antisymmetric resonance projector on valid neighboring triangles, extended by zero on their complement. This uses the arrow basis on the two triangle ends at a kagome site. The resonance toggles pairs of arrows in the even triangle words, which explains commutativity. The common kernel is the four-sector dimer space. Each selected star already enforces validity on its six triangles and symmetry on its central hexagon.

On a star the inverse filter has positive representative $s_j F_j$ with $s_j\ge1$ and
$I\le F_j\le b^{-1/2} I$. This uses the Gram expansion in arrow flips, where the six inner bits x force the outer bits by the even triangle constraints, giving the stated $\delta$. Outside the valid-star sector the energy is at least one. The enlarged supports $T_i$ consist of tiles touching the triangle or the twelve sites of the hexagon with its six neighboring triangles. In particular they include the original star supports $S_i$ of the corresponding dimer penalties.

For clarity write $F_T=\bigotimes_{j\in T} F_j$ with identities elsewhere and let $\pi_i$ project onto $F_{T_i}\operatorname{ran}p_i$. On the valid-star sector the physical term $A_i$ dominates $F_{S_i}p_iF_{S_i}$. Since $A_i$ commutes with the extra factors on $T_i\setminus S_i$, this gives
$$
 b^{-|T_i\setminus S_i|} A_i\ge F_{T_i}p_i F_{T_i}\ge \pi_i.
$$
The last inequality follows from $p_iF_{T_i}^2p_i\ge p_i$. The common kernel of the $\pi_i$ is the global inverse filter applied to the endpoint kernel. As in #10983 it is killed by the physical terms by undoing the filters on each original support. Zero auxiliary projections can be dropped.

## Counting on the triangular dual

Identify kagome sites with honeycomb edges, hence with bonds of the triangular dual. A tile with center f uses the six spokes and six rim bonds of f. A triangle is the three bonds bounding a dual elementary face. The spoke-rim sets at two distinct dual vertices have intersection size 5 at nearest-neighbor displacement, 1 at distance $\sqrt3$ and 0 otherwise. Indeed the only possible further displacements at graph distance two are collinear distance two, with disjoint bond sets. The enumeration in the script uses integer coordinates.

Thus selected centers have separation at least two. With N dual vertices there are $3N/12=N/4$ centers. A noncenter f has at most two center neighbors, necessarily opposite when there are two, since positions separated by one or two steps around its rim are too close. Counting $6N/4$ center-to-noncenter incidences over $3N/4$ vertices forces exactly two everywhere. Their contributions cover ten of the twelve bonds of f. Each remaining bond belongs to a different center at distance $\sqrt3$. Hence $|T_f|=4$ for all noncentral hexagons. At most 12 noncentral hexagons touch any tile (six neighbors and six distance-$\sqrt3$ vertices). The six internal triangles have zero auxiliary term. The six rim bonds have at most one other triangle each, and each triangle touches at most three tiles. Consequently
$$
 \max_i |T_i|\le4,\qquad
 \max_i \sum_{k\ne i}|T_i\cap T_k|\le 4(12+6-1)=68.
$$

## Only shared filters contribute

For each pair let $J=T_i\cap T_k$. Apply the exclusive factors on $T_i\setminus J$ to the first range and on $T_k\setminus J$ to the second. The new orthogonal projections still commute. Indeed the first transformed range is invariant under $p_k$, so its projector commutes with $p_k$. It also commutes with the second exclusive filter by disjoint support. It therefore reduces the second transformed range. The final pair is obtained by applying $F_J$ to both.

Here is the needed subspace estimate including intersections. Let the two commuting projection ranges be M and N with intersection C. For invertible F with $I\le F^*F\le K I$, a vector in $FM\ominus FC$ is of the form $(I-P_{FC})Fx$ for $x\in M\ominus C$, and likewise for N. On $C^\perp$ the squared norm of this map is between 1 and K times the squared norm of x, by minimizing $\|F(x-c)\|^2$ over $c\in C$. The original complement spaces are orthogonal by commutation. For two images normalized to unit length, choose their phases so the inner product is real nonnegative. The original sum and difference have equal norm, so $2+2|\langle u,v\rangle|\le K(2-2|\langle u,v\rangle|)$. The cosine outside the common intersection is at most $(K-1)/(K+1)$.

Taking $K=b^{-|J|}$ gives a bound $\tanh(|J|\operatorname{arctanh}\delta)\le |J|\delta$. For any vector its two projections have identical intersection part, and their remaining inner product is bounded below by minus this cosine times the product of their norms. Hence
$$
 \pi_i\pi_k+\pi_k\pi_i\ge -|J|\delta(\pi_i+\pi_k).
$$
Summing yields $(\sum\pi_i)^2\ge(1-68\delta)\sum\pi_i$. The comparison with the physical terms proves the claim. Monotonicity in z reduces the three checks to the left endpoints.

## Relation to previous results

I use [#4795](https://github.com/OpenRSI-Foundation/physics-commons/issues/4795) for the corrected projector convention and the commuting comparison, parity masks and polar identification of [#10983](https://github.com/OpenRSI-Foundation/physics-commons/issues/10983). That result reaches 0.99. I combine a shared-support estimate with an exact tiling incidence count.

See [Schuch et al., Section V and Appendix C](https://arxiv.org/abs/1203.4816v3), [Qian's comparison proof](https://github.com/QingyunQian/OpenProblemHunter/blob/b3cfab457d92d5811cb76fa2a11bf52fb097a840/problems/condensed-matter/PC-007697-dimer-gap/proof.md) and [Kastoryano et al.](https://arxiv.org/abs/1709.07691) for related PEPS gap questions.

## Scope and reproduction

The interval below 0.88, including the RVB endpoint, is open. The bound uses the positive unit-projector convention. The script checks the dual incidences, masks and strict numerical margins by exact arithmetic.

Run `python -B -X utf8 check.py` in this folder using Python 3.10+ (standard library). Compare the output with [check_output.txt](check_output.txt). See the [research log](log.md).
