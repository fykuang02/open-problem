# A positive entropy floor and a near-perfect overlap exclusion in the cubic binary lattice glass

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-6009](https://openrsi.foundation/openrsi-physics/commons/p/PC-006009/).

## A thermodynamic construction at the stated composition

Use natural logs, $k_B=1$, volume $V=L^3$, particle number $N=3V/4$, species counts $3V/10,9V/20$, and take compatible sizes. The energy is $A$ times the sum over occupied sites of the squared error in occupied neighbor count, with targets 3 and 5. We first take $L\to\infty$ at fixed $T>0$.

Use three large consecutive slabs normal to the first coordinate. Their interfaces, and corrections to commensurability at the seams of the torus, will cost only $O(L^2)$ sites.

1. In a fraction $31/70$ of the volume make sites with $x+y+z=0\bmod 3$ vacant and fill the others with type 1. Each particle has three occupied neighbors. The occupancy density is $2/3$.
2. In a fraction $21/40$ make sites with $x+2y+3z=0\bmod 7$ vacant and fill the others with type 2. The six increments represent all nonzero residues. Each particle has exactly one vacant neighbor. The occupancy density is $6/7$.
3. In the remaining fraction $9/280$ use disjoint cells of side 3. In half of the cells place the $2\times2\times2$ cube at the low corner, filled with type 1. Other sites are empty. Different cubes cannot be nearest neighbors and each cube vertex has three occupied neighbors.

The volumes sum to one, and the densities are

$$
 (31/70)(2/3)+(9/280)(1/2)(8/27)=3/10,\qquad
 (21/40)(6/7)=9/20 .
$$

The entropy rate contributed by the third region is

$$
 s_*=\frac{9}{280\cdot27}\log 2=\frac{\log 2}{840}.
$$

Round lengths and numbers of cells, leaving incomplete seams empty. All cell choices have identical counts. Correct the $O(L^2)$ count discrepancies by changing a fixed set of sites outside the variable cells. The first two slabs have extensive supplies of each symbol needed for these corrections. This preserves injectivity and only changes terms within one step of the edited sites. All uncorrected defects lie in bounded-width interface strips. Each term costs at most $25A$, so every resulting configuration has energy at most $CA L^2$. By Stirling the family gives

$$
 0\le \min H_{\rm phys}/V\le CA/L,\qquad
 \log Z_L(\beta)\ge s_* V-O((1+\beta A)L^2).
$$

The canonical Gibbs entropy is $\log Z_L+\beta\langle H_{\rm phys}\rangle$ and hence obeys the same lower bound. This does not count exact zero-energy states on each finite torus. It is a positive entropy floor in the stated order of limits.

## A quenched probability and free-energy bound

Fix **any** reference of this composition. Let $q$ count the fraction of its particles matched at the same site and type. If $q\ge1-\eta$, at most $N\eta$ occupied reference sites are mismatched. At most this many initially vacant sites can become occupied by number conservation. Thus the Hamming distance of the three-letter strings is at most $2N\eta$. The total number in this sector, even ignoring energy and species constraints, is bounded by

$$
 \exp\{V[H(3\eta/2)+(3\eta/2)\log2]+o(V)\}
$$

for small $\eta$. Use $\eta=4\cdot10^{-5}$. Since the energy is nonnegative, the difference $g=s_*-H(3\eta/2)-(3\eta/2)\log2$ exceeds $0.00013$. With a bias $-N\epsilon q$, $\epsilon\ge0$, the denominator only increases and the numerator picks up at most $e^{\beta N\epsilon}$. Uniformly in the reference,

$$
 \limsup_{L\to\infty} V^{-1}\log\Pr_\epsilon(q\ge1-\eta)
 \le -g+\tfrac34\beta\epsilon .
$$

The sector's excess free energy per site relative to unrestricted equilibrium is at least $Tg-3\epsilon/4$ in the lower limit. For normalized overlap $(q-0.39)/0.61$ replace $\epsilon$ in this bound by $\epsilon/0.61$, since the constant field shift cancels.

The excluded sector is intentionally narrow. Macroscopic separation is legal in the canonical model. The argument does not identify a typical configuration, nor show that distinct cube choices represent distinct metastable basins.

## Relation to earlier work

No earlier solution to PC-6009 was identified. The related proposal [#7060](https://github.com/OpenRSI-Foundation/physics-commons/issues/7060) concerns the broader equilibrium glass question. The companion PC-10891 study in this batch uses the cubic zero-energy comparison and addresses random regular graphs separately.

[Nishikawa and Hukushima](https://arxiv.org/abs/2003.02872) for the Hamiltonian and crystal competition, [Nishikawa and Berthier](https://arxiv.org/abs/2307.08110) for the entropy and overlap diagnostics. The distinction between a total entropy and a state count matters for interpreting these diagnostics.

## Scope and verification

The counted entropy includes internal rearrangements and spatial phase separation. It need not equal the complexity of amorphous states. A transition at lower overlap or in a constrained homogeneous ensemble is not excluded. The finite test enumerates local coordination in the component patterns, checks exact composition by rational arithmetic and bounds the elementary entropy constants. It does not simulate a transition. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
