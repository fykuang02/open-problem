# Linear mismatch under a single short diagonal translation of a tree packing

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-90987](https://openrsi.foundation/openrsi-physics/commons/p/PC-090987/). Let $F$ be any occupied set inducing a forest on the simple cubic torus of side $L=10k$, $k\ge2$. These are exactly the states reachable from the empty lattice by changing a site only when it has at most one occupied neighbor. Put $E=3L^3/5-|F|$ and $B_u=|F\triangle(F+u)|$.

**Theorem.** For every distinct $i,j$ and either sign, $u=2(e_i\pm e_j)$ satisfies
$$
 E+B_u\ge L/20.
$$
More precisely, if $10E<L$ then
$$
 4L B_u+(5+2/L)E\ge L^2/5. \tag{1}
$$
Thus every sequence of sublinear deficit must have at least $(1/20-o(1))L$ mismatches under **each** of these shifts. As a consequence it has Hamming distance at least $(1/40-o(1))L$ from any seed invariant under even one such shift, since $B_u\le2|F\triangle X|$ for an invariant $X$.

[Zhang and Cui #8870](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870) give the parity and compression arguments and a period-five row obstruction. [Soga #9812](https://github.com/OpenRSI-Foundation/physics-commons/issues/9812) gives a general subgroup edit bound and a square-root obstruction for the combined mismatch of two independent periods. Here a single specified diagonal translation forces linear mismatch for arbitrary forests of sublinear deficit. The general subgroup ratio of order to exponent is one for the single cyclic subgroup used here. The argument below instead exploits the two horizontal link directions in each translated row and a cycle of length $2L$. No row pattern or fully occupied parity is assumed.

## 1. One clean slab suffices

By coordinate reflection and permutation take $u=2(e_1-e_2)$, with axis 3 called vertical. Write $c$ for the number of occupied components and $M$ for the number of vacant-vacant edges. The occupied graph has $|F|-c$ edges. Subtracting from the total $3L^3$ the sum of degrees of vacant vertices and correcting for repeated vacant edges gives the same count. Hence $5E=M+c$, as in [Chen and Zhou](https://arxiv.org/abs/2612.33817).

Suppose $10E<L$. Each vacant-vacant edge lies in at most two slabs of elementary cubes between successive first-coordinate planes. Since $2M<L$, one slab has no such edge. In each cube of this slab at least three sites are vacant. Deleting two vertices leaves at least six edges on six vertices, and fewer deletions also leave a cycle. The vacant sites have a common parity of coordinate sum. Opposite parities without adjacency would have to be antipodes, which have no common nonneighbor in a cube. Neighboring cubes in the slab agree because every square face has a vacancy. Denote the common vacancy parity by $B$ and its opposite by $A$. All sites of parity $A$ in the two layers of this slab are occupied.

Call an orbit of translation by $u$ a row. Every row has length $L/2$ and its first coordinates visit all residues of one parity, hence the row meets the slab. Thus every $A$ row contains an occupied site. A row containing both values is called mixed. Each mixed row contributes at least two changes to $B_u$. If $P$ is the set of all sites on mixed rows, then
$$
 |P|\le L B_u/4,\qquad \{\text{vacant sites in }A\}\subseteq P. \tag{2}
$$

## 2. Horizontal links require a mixed row

On the occupied sites of parity $B$ make an auxiliary graph, joining two whenever they share an occupied $A$ neighbor. Its components correspond to the occupied components containing at least one $B$ site. There are at most $c$ of them. The auxiliary graph need not itself be a forest.

A right-angle link between two such sites has two possible intermediate $A$ sites. One must be vacant to avoid a square. Charge the link to that site in $P$. At most $\binom32 2^2=12$ such links can be charged to any site.

Consider a straight horizontal link from $x$ to $x+2e_i$, where $i=1,2$ and $j$ is the other horizontal index. At least one of the four sites
$$
 x,\quad x+2e_i,\quad x+e_i,\quad x+e_j
$$
lies in $P$. Otherwise their rows are full. The first two sites are occupied and both $A$ rows meet the clean slab. Put $w=2(e_i-e_j)=\pm u$. Starting at $a=x+rw$, follow
$$
 a,\quad a+e_i,\quad a+2e_i,\quad a+w+e_j,\quad a+w.
$$
All four steps are occupied nearest-neighbor steps. Repeating $L/2$ times closes a simple cycle. The four rows are distinct, since their horizontal coordinate sums differ except for the two intermediate rows and those have different first-coordinate parity. Each is visited once per repetition, at distinct translates. The forest condition forbids this cycle.

For a fixed site of parity $B$ there are at most four horizontal links for which it is an endpoint. For a site of parity $A$ there are two possible starts $x$ and two choices of direction in the displayed test. Thus at most $4|P|$ horizontal straight links exist.

## 3. Component count

Delete all turns and all horizontal links from the auxiliary graph. The resulting graph has at most $c+16|P|$ components. Each remaining component is in a vertical line and contains at most $L/2$ sites by parity. At least $L^3/10-E$ occupied sites have parity $B$ because there are only $L^3/2$ sites of parity $A$. Consequently
$$
 L^2/5-2E/L \ \le\ c+16|P|\ \le\ 5E+4LB_u,
$$
as asserted. Since $5+2/L\le4L$, this implies the first inequality, which is immediate when $10E\ge L$.

## Checks and limits

Run `python -I -B check.py` to test the winding walk for both orientations and the slab and incidence counts. See the [code](check.py) and [output](check_output.txt). The proof applies on all allowed sides. It does not bound the mismatch above for an optimizing forest and does not decide whether unrestricted $E_L=o(L)$ occurs on a subsequence.
