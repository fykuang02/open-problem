# From the open XXZ ground state to wired square-lattice loops by a two-row transfer

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91603](https://openrsi.foundation/openrsi-physics/commons/p/PC-091603/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Proposed full proof, subject to independent review.

## Claim and input

For the boundary fields in [Xiaotian Li's proposal #15757](https://github.com/OpenRSI-Foundation/physics-commons/issues/15757), my answer is **yes**. I use [D'Alimonte, v2](https://arxiv.org/pdf/2612.13690v2), specifically the critical wired FK facts in §2.1.1, the height coupling in Proposition 2.1 and the evaluated neighbouring height difference in Corollary 1.1. Those results supply the infinite **isotropic** square-lattice calculation. I give a finite-strip identification to connect it to the chain. I use neither a periodic form factor nor an assumption that the two leading eigenstates coalesce. The phase-selecting Hamiltonian is the one in [Aizenman, Duminil-Copin and Warzel, §1.2](https://arxiv.org/pdf/2002.02543v3).

Write $M=2L$, $d=e^\lambda+e^{-\lambda}$, $q=d^2>4$. In the notation of D'Alimonte, $c=e^{\lambda/2}+e^{-\lambda/2}$, so $c^2-2=d=\sqrt q$ as in equations (2), (4) and (7). Number sites from left to right by $1,\ldots,M$. In the $Z$ basis put
$$
 w=e^{-\lambda/2}|+-\rangle+e^{\lambda/2}|-+\rangle,\qquad
 e_i=(|w\rangle\langle w|)_{i,i+1},\qquad S=\sum_{i=1}^{M-1}e_i.
$$
Expansion gives $H_L=-S$, including the telescoping field. The two-leg matrix of $w$ squares to the identity. Thus contracting a neighbouring cap and cup straightens a strand in either order. A closed circle has weight $d$. In particular $e_i^2=d e_i$, $e_i e_{i\pm1}e_i=e_i$, and disjoint generators commute.

### Choice of sector

The top eigenvalue of $S$ is simple in each fixed total $Z$ sector by adjacent exchanges and Perron–Frobenius. Here is a check that the global maximum is strictly in sector zero. Set $D=\exp(-\lambda Z/2)$ and
$$
 J^\pm=\sum_{i=1}^M(-1)^{i-1}(D^{-1})^{\otimes(i-1)}
 \otimes \sigma^\pm\otimes D^{\otimes(M-i)} .
$$
They are mutual adjoints and commute with all $e_i$. Indeed $D\otimes D$ fixes $w$ and $(\sigma^\pm\otimes D-D^{-1}\otimes\sigma^\pm)w=0$. Cross terms cancel in the commutator by $D\sigma^\pm D^{-1}=e^{\mp\lambda}\sigma^\pm$. The equal-site terms telescope to
$$
 [J^+,J^-]=\sinh(\lambda\textstyle\sum_i Z_i)/\sinh\lambda.
$$
Hence lowering is injective on positive sectors and raising on negative ones by the norm difference. A maximizer from a nonzero sector would map to a nonzero maximizer in sector zero orthogonal to $v=w^{\otimes M/2}$, since both operators kill $v$. This contradicts positivity and simplicity there. Write $g$ for the normalized ground vector.

### An isotropic transfer that preserves the selected vector

On $M+1$ strands let $R_i=1+e_i$ and take
$$
 P=R_M\cdots R_1,\quad X=PP^*,\quad
 T=(I_M\otimes\langle w|)(X\otimes I_1)(I_M\otimes |w\rangle).
$$
Here $I_j$ is the identity on $j$ spins. The last two spins are auxiliary. The closing operation $\mathcal E$ in this formula is a bimodule map over the physical spins, with $\mathcal E(1)=dI$ and $\mathcal E(e_M)=I$ by straightening.

For $a=e_i,b=e_{i+1}$ direct multiplication gives
$$
 aR_{i+1}R_i-R_{i+1}R_i b=(d+2)(R_i-R_{i+1}).
$$
Move $a$ through the descending pair and then move $b$ through the ascending pair using the index-swapped identity. All intervening generators have indices $\le i-1$ and commute with $b$. With $P_{\hat j}$ denoting omission of factor $j$, this gives
$$
 [e_i,X]/(d+2)=(P_{\widehat{i+1}}-P_{\hat i})P^*
                -P(P_{\widehat{i+1}}-P_{\hat i})^* .
$$
Sum over $1\le i<M$. The index-1 terms cancel since $P=P_{\hat1}R_1$. What remains is $Y R_M-R_M Y$ for $Y=P_{\hat M}P_{\hat M}^*$. Its closure vanishes since $\mathcal E(R_M)$ is scalar. Consequently $[S,T]=0$.

$T$ preserves total $Z$ and is nonnegative entrywise. Its expansion contains positive multiples of the identity and every physical $e_i$. It is therefore primitive in sector zero. The strictly positive $g$ is its Perron vector by commutation and simplicity for $S$. For physical site $i=L$ (original site zero),
$$
 \langle Z_0\rangle_{L,+}
 =\lim_{k\to\infty}\frac{v^* T^k Z_i T^k v}{v^* T^{2k}v}.\tag{1}
$$

### Exact rectangle and boundary wiring

The denominator is the loop sum on an $M$-column, $4k$-row rectangle of **vertices** of the square grid. At each vertex independently allow the two planar elbow pairings of north, east, south, west, with unit coefficient before circle evaluation. On each of the four sides join the dangling edges consecutively in pairs starting at a corner. There are no connections across corners.

To see the geometry, feed a horizontal auxiliary strand from the right of the bottom row. At each step the current input pair in left-to-right contour order is (south,east), the output pair (west,north). Identity connects south to west and east to north. The other term joins the inputs and joins the outputs. Thus $R_M$ acts first, then $R_{M-1}$ down to $R_1$. Turn the auxiliary strand at the left and use the reversed sweep on the next row, with inputs (west,south) and outputs (north,east). This gives $PP^*$ in operator order. Closing on the right completes that side pair. Stacking repeats the rule. The bottom and top pairings are $v,v^*$. This explains why a single diagonal update of alternate bonds would not suffice.

More explicitly one may orient each loop, with the spin on a vertical upward-directed edge equal to $+1$. Give each quarter turn the factor $\exp(\pm\lambda/4)$, positive sign for a left turn. The spin label on a deformed cut records the direction of crossing. A semicircular cup with the left arrow upward is clockwise and contributes $e^{-\lambda/2}$, as does the cap with left arrow upward. The reverse gives $e^{\lambda/2}$. Straight through strands have weight one in the straightened picture. Bending a through strand changes the local factors but cancels over a closed loop by total turning number. Equivalently cut the full rectangle at the middle horizontal seam: on either half, straightening leaves a noncrossing pairing with the two entries of $w$ for each arc, plus circle factors. Thus the numerator in (1) inserts the signed vertical arrow, without a change of measure. Each loop contributes $d$, with independent counterclockwise probability $e^\lambda/d$.

Colour the grid faces by the parity of $(x,y)$ where $0\le x\le M,0\le y\le4k$ count the columns and rows to their left and below. The even faces are primal. At each vertex put a primal diagonal edge open exactly when its two primal faces communicate between the elbows. The other choice opens the dual diagonal. The outside arcs isolate the **odd** boundary faces individually on the outside, joining all even boundary faces to the exterior. For example the bottom arcs enclose the faces $(1,0),(3,0),\dots$, and both dimensions are even. This is fully wired primal boundary, with no boundary loop fugacity change.

On the sphere the number of loops is the sum of primal and dual component counts minus one: the regions are just the two kinds of components and each disjoint simple loop adds one region. Equivalently thicken the open primal graph with the wired boundary contracted to one vertex, counting the external region as that vertex. Its boundary has $2c-|V|+|A|$ circles by Euler's formula for planar surfaces, where $c$ counts open components including the wired one and $A$ is the open edge set. This formula includes isolated discs and edges becoming loops under wiring. Thus the law has weights proportional to $q^c d^{|A|}$, the critical wired random-cluster law with $p/(1-p)=d$. On crossing a loop from parent to child let height increase by one for counterclockwise orientation and decrease by one otherwise. Across the marked edge the height difference from right face to left face equals the signed arrow, since the interior is on the left when travelling counterclockwise.

### Limits

Translate the middle edge to a fixed location. Its left and right faces have coordinates $(L-1,2k)$ and $(L,2k)$, respectively odd and even. For any sequence along which both dimensions diverge, the wired laws converge locally to the critical wired law. Indeed they are squeezed for increasing cylinder events between the infinite wired state and the wired restriction to any fixed inner box, by boundary monotonicity. This also gives convergence for all finite patterns by inclusion-exclusion.

The arrow bias might in principle depend on where the entire marked loop runs. Under the limiting wired law every dual cluster is finite by the cited FK input. The marked loop follows the boundary of the dual cluster incident to the marked edge, so it is almost surely finite. The event that it closes inside a fixed box, and its two possible orientation signs there, are local pairing data. The contribution from failure to close is bounded in absolute value by that failure probability. Taking box size to infinity after local convergence proves convergence of the expected arrow. In the limit this is exactly the parent-to-child bias in Proposition 2.1 of D'Alimonte, with the infinite primal cluster as root. By Corollary 1.1 the expectation from even to odd is
$$
 \prod_{j\ge1}\tanh^2(j\lambda).
$$
Finally choose $k(L)\ge L$ large enough to achieve error below $1/L$ in (1) at that fixed width. The simultaneous rectangle limit just proved applies to this sequence. This proves the claimed absolute magnetization in the prescribed order of limits without a uniform strip gap.

The two nontrivial external inputs are the infinite-volume FK phase facts and the isotropic height evaluation. The new step proposed here for scrutiny is the open-strip transfer and its exact boundary closure. The check below tests that identification at small sizes independently of the thermodynamic argument.
