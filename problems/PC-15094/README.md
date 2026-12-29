# A staircase of mutual-information and negativity plateaus for nested charge noise

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-15094](https://openrsi.foundation/openrsi-physics/commons/p/PC-015094/).

## Model and result

Let $G$ be finite Abelian of order $N$ and choose a chain in its character group,

$$
 0=H_0<H_1<\dots<H_k=\widehat G,\qquad b_j=|H_j|/|H_{j-1}|.
$$

On the edges of a connected spherical cellulation take the equal superposition of gradients of $G$-valued vertex potentials modulo a constant, the untwisted quantum-double ground state in the difference basis. On each edge independently draw $T_e\in\{0,\dots,k\}$ with probabilities $p_0,\ldots,p_k$. Twirl by a uniform character in $H_{T_e}$, retaining an orthogonal flag for $T_e$ only. Put $D_j=\{e:T_e\ge j\}$ and $q_j=\Pr(T_e\ge j)$. The $D_j$ are coupled, decreasing percolation sets.

For the square-lattice annular construction below, if no $q_j=1/2$,

$$
 \gamma_{\rm MI}=\tfrac12\sum_{j=1}^k \log b_j\, (1+{\bf1}_{q_j<1/2}).
$$

For a straight periodic cut and any $0\le m\le k$, throughout a sufficiently small neighborhood of $p_m=1$,

$$
 E_{\cal N}=\alpha(p)L-\log(N/|H_m|)+o(1).
$$

For example with $G=\mathbb Z_4$, take the intermediate subgroup of order two. Two independent Bernoulli trials of probability $p$ per edge can set the level by their number of successes. Then $q_1=2p-p^2$ and $q_2=p^2$, giving three mutual-information plateaus $2,\tfrac32,1$ in units of $\log 2$. For the separate path that interpolates linearly between neighboring deterministic levels, the negativity constants near the three vertices are $2,1,0$ in these units. This does not rely on decomposing $\mathbb Z_4$ into two copies of $\mathbb Z_2$.

## Counting compatible shifts

For an edge set $X$ let $c(X)$ include isolated vertices. A gradient shift $\delta h$ survives the twirl when $h$ modulo the annihilator of $H_j$ is constant on each $D_j$ component, for all $j$. To require that the shift vanish also on $X$, replace $D_j$ by $D_j\cup X$. From quotient $j-1$ to quotient $j$, there are precisely $b_j$ choices per component of $D_j\cup X$: its old value is constant by nesting, and the lift has kernel of order $b_j$. Removing the single global constant gives the shift group size

$$
 R(X)=\prod_j b_j^{c(D_j\cup X)-1}.
$$

This lifting step applies even to an extension without a group section.

A region $A$ has $N^{|V|-c(A)}$ equiprobable diagonal strings. After tracing the complement the shifts surviving inside $A$ have size $R(A^c)$ and give uniform pure blocks on translation orbits. Outside flags are irrelevant there. Thus

$$
 S(A)=|A|H(p)+\sum_j\log b_j\,E[|V|-c(A)-c(D_j\cup A^c)+1].
$$

For the bipartition, condition first on all flags. The full state is a mixture of uniform coset vectors distinguished by the edge residues exposed by the twirls. Each pair of distinct residue records has orthogonal local supports on at least one side, still orthogonal after transposition in the difference basis. For each pure coset vector the Schmidt spectrum is flat of rank $R(\varnothing)/(R(A)R(A^c))$ by grouping shifts modulo the two single-side subgroups. Hence

$$
 E_{\cal N}=\log E\prod_j b_j^{r_j},\qquad
 r_j=c(D_j)-c(D_j\cup A)-c(D_j\cup A^c)+1 .
$$

In particular, the average must be taken jointly even though each exponent resembles the binary formula.

## Annulus

Use the geometry of [#7122](https://github.com/OpenRSI-Foundation/physics-commons/issues/7122). Let $A,C$ be connected radial sectors separated on both sides by disjoint parts of $B$, all separations and widths macroscopic and proportional to $L$. Both connected supports of the complement of the annulus meet each radial sector. Half the entropy combination $S(AB)+S(BC)-S(B)-S(ABC)$ cancels flags. Adding a connected sector merges all graph components it touches. If $M_j$ components of $D_j\cup(ABC)^c$ touch both $A$ and $C$, the savings in merging them a second time is $(M_j-1)_+$. For $B$ alone the analogous count is two. This yields the stated mutual-information sum with $E(M_j-1)_+$ in place of the indicator. Below the square bond threshold the two wired sides stay separate and no other shared component crosses the separation except with exponentially small probability. Above it, failure of the two sides to connect requires a macroscopic closed dual separator. A macroscopic shared cluster avoiding both sides would also have a macroscopic closed dual boundary. Subcritical exponential decay in the applicable lattice and a polynomial union bound then give the indicator limit in expectation.

## Joint expansion at an intermediate level

Use a square cylindrical band of circumference $L$, capped to a sphere at distances at least $L$ on both sides, with bounded primal and dual degrees and polynomial total size. The two connected regions meet along a single equatorial cycle of $L$ vertices with period-one edge assignment. The deterministic level $m$ has $r_j=0$ for $j\le m$ and $r_j=L-1$ otherwise. Extract its factor $(N/|H_m|)^{L-1}$ from the expectation.

Call an edge exceptional when $T_e\ne m$. For $j>m$, $D_j$ consists of exceptional edges. The exponent $r_j$ counts components touching the cut minus one, by the merger identity above. Its correction to $L-1$ is additive over connected occupied components, with each component visiting $u$ cut vertices contributing $-(u-1)_+$. For $j\le m$, write $F_j=E\setminus D_j$ for the exceptional holes. The spherical Euler identity gives $c(E\setminus F)=1+\beta_1(F^*)$, where $\beta_1$ counts independent dual cycles. Thus

$$
 r_j=\beta_1(F_j^*)-\beta_1((F_j\cap A)^*)-\beta_1((F_j\cap A^c)^*).
$$

This correction is additive over dual connected components, bounded in absolute value by their edge count, and vanishes away from the cut. The primal correction has the same two bounds.

Use the auxiliary graph of edges, adjacent when sharing a primal **or** a dual vertex. The total multiplicative correction factors by connected exceptional sets $P$ in this graph. Their activities sum the possible nonreference labels on $P$ with weights $\prod_{e\in P}p_{T_e}/p_m$, multiplied by the corrections. The expectation after removing the deterministic factor is the ratio of this polymer partition function to the one omitting all corrections. In both gases polymers must be disjoint and nonadjacent and absolute activities are bounded by $(Nz)^{|P|}$ with $z=(1-p_m)/p_m$.

For auxiliary maximum degree $\Delta$, the number of size-$s$ sets containing a fixed edge is at most $(\Delta+1)^{2s}$ by traversing a spanning tree. Choose $z$ so

$$
 (\Delta+1)\sum_{s\ge1}[(\Delta+1)^2 N z e^2]^s<1.
$$

Then even after multiplying activities by $e^{|P|}$ the Kotecký–Preiss incompatibility bound holds with size function $|P|$, by summing over the closed neighborhood of a test set. The log series therefore has exponentially small tails in total size for clusters rooted at any fixed edge. In the log ratio only clusters reaching a bounded neighborhood of the cut survive. Clusters of size below $cL$ for sufficiently small $c$ see precisely the infinite straight geometry. Share their weights equally among the cut periods touched by this neighborhood. Translation along the cut gives $L$ times a size-truncated density. Larger clusters and the omitted density tail contribute $O(L e^{-c'L})$. This gives only a perimeter correction to the extracted deterministic log, proving the plateau claimed above.

## Prior work and scope

Qingyun Qian [#7122](https://github.com/OpenRSI-Foundation/physics-commons/issues/7122) studied a binary flag for no twirl versus a full charge twirl. I use its connectivity and straight-cut method. A nested sequence of partial twirls produces multiple transitions, including nonsplit examples. A single joint expansion near an intermediate subgroup must handle both primal and dual rare sets.

[Cai and Cheng](https://arxiv.org/abs/2602.16597) and [Kataoka, Kuno, Orito and Ichinose](https://arxiv.org/abs/2604.22521) discuss decohered topological orders. I use [Bernoulli sharpness](https://arxiv.org/abs/1502.03050) and the cluster expansion criterion discussed by [Fernández and Procacci](https://arxiv.org/abs/math-ph/0605041).

The channel records the chosen subgroup at each edge. I do not treat erased flags, arbitrary incomparable subgroup noise, critical crossing limits or the full negativity phase boundaries.

## Verification

The test uses the nonsplit order-two subgroup of the Z4 character group on a triangle. It checks every flag configuration against direct partial transpose and diagonalization, and compares the joint average with a product of marginal averages. Run `python -B -X utf8 check.py` with Python 3 with NumPy and compare with [check_output.txt](check_output.txt).
