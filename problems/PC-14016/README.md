# Linear stability of the seven-site higher tensor network test

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-14016](https://openrsi.foundation/openrsi-physics/commons/p/PC-014016/) · Research extension · Not independently refereed

## Scope and result

The uniform background is [Delcamp and Kjær](https://arxiv.org/abs/2611.12658). We adopt the split coordinates, shapes and exact reconstruction of Qingyun Qian [#6918](https://github.com/OpenRSI-Foundation/physics-commons/issues/6918), [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4dabe0d5d4afddf97ec30ddcb1bb4c62b90220d4/problems/PC-014016-solution/proof.md). The extension here is a uniform **Lipschitz** inverse estimate modulo gauge, including exact recovery of discrete block data, with no propagation along a spanning tree.

Consider two systems on the full square lattice. Orient bonds east and north. A bond is an orthogonal direct sum indexed by its two incident face labels, with no missing row or column. The vertex maps take matched W,S inputs to matched N,E outputs, preserving the NW and SE labels. Boundaries use vectors $v$ on inputs and covectors $\phi$ on outputs with ordinary bilinear evaluation. Write $P$ for the matrix whose columns are the two-output preparations after feeding both boundary inputs, and $D$ for the matrix whose rows are two-input tests after contracting both outputs. Extend by zeros on mismatches. Use Euclidean norms in the chosen coordinates.

Assume in **both** systems the physical dimensions (equal at corresponding sites), total bond dimensions, norms of boundary data and vertex maps are at most $M\ge2$. Each allowed boundary component on a nonzero block has norm at least $1/M$. Each $P$ is onto its matched space and $D$ is injective there, with smallest required singular values at least $1/M$. Suppose every raw amplitude differs by at most $\epsilon$ on all translates of the single site, both dominoes, the two forks (both successors or both predecessors), the square and the $3\times3$ square missing SW and NE.

There exist universal polynomials $p,q$ with positive coefficients such that if $\epsilon<1/p(M)$, there are coherent bijections of the face labels and invertible bond maps $Q$ respecting the relabeled blocks exactly, including their dimensions. Their norms and inverse norms are at most $q(M)$ and
$$
\|Qv_A-v_B\|,\quad\|\phi_B Q-\phi_A\|,\quad
\|(Q_N\otimes Q_E)T_A^i-T_B^i(Q_W\otimes Q_S)\|
\ \le q(M)\epsilon
$$
on each appropriate domain. This concerns comparison of two valid models. No fitting algorithm for inconsistent data or claim of stability of extensive amplitudes is implicit.

## Proof

Use $O_*(1)$ for a universal polynomial bound in $M$, $O_*(\epsilon)$ for this times $\epsilon$, and “large” for at least an inverse polynomial. Every operation below involves bounded patch size, polynomially many coordinates and a fixed number of algebraic stages. At each smallness requirement take $\epsilon$ smaller than an inverse polynomial. A finite sum of the corresponding denominator bounds suffices for $p$. In particular no estimate relies on a determinant of order growing with $M$.

**Continuous domino maps.** Contracting one output of $P$ gives the single-bond preparation matrix $U$, and feeding one input of $D$ gives a single-bond test $V$. Both have the requisite one-sided inverses of norm at most $M^2$. For example lift each output group by tensoring with a compatible vector pairing to one on the other output, of norm at most $M$, then use a right inverse of $P$. The lifts on different groups are orthogonal. The dual argument applies to $V$. Hence the domino $VU$ has rank the bond dimension and all its positive singular values are at least $M^{-4}$. The errors in the matrices are $O_*(\epsilon)$, so ranks agree by the singular value perturbation inequality.

Take $Q=U_B U_A^+$, where $+$ denotes the Moore–Penrose inverse. Then $V_BQ=V_A+O_*(\epsilon)$ by multiplying the domino difference on the right. Testing $QU_A-U_B$ against $V_B$ now bounds that difference by $O_*(\epsilon)$. The first identity bounds $Q$ below since $V_A$ is bounded below and $V_B$ bounded above. Thus $Q,Q^{-1}=O_*(1)$. Single-site differences using $\phi U$ and $Vv$ give the two claimed boundary estimates. The successor fork, tested with the two independent $V_B$ matrices, yields
$$
(Q_N\otimes Q_E)P_A=P_B+O_*(\epsilon).
$$
The other fork gives $D_B(Q_W\otimes Q_S)=D_A+O_*(\epsilon)$ on ordinary products. Both relations can be reversed with the same precision.

**Rounding the labels.** By the right inverses of the preparations, for unit vectors $x,y$ in corresponding outgoing groups of one shared A label, $Q_Nx\otimes Q_Ey$ has off-match norm $O_*(\epsilon)$ in B. Normalization costs at most polynomial factors. If $a_i,b_i$ are the squared group norms of the normalized factors and the off-match norm is $\delta<1/4$, then $\sum_i a_i b_i\ge1-\delta^2$. The maximum $a_j$ is at least $1-\delta^2$ and $b_j\ge1-2\delta^2$. Both factors thus have leakage **in norm** at most $\sqrt2\delta$ to all other groups. Holding either vector fixed and varying the other makes the dominant label independent of both. This assignment is onto, since a missed group would have projection of $Q_N$ of norm $O_*(\epsilon)$ (sum over at most $M$ groups), contradicting bounded invertibility. Apply the same reasoning to the reversed relation for the opposite cardinality inequality. Thus the assignment is bijective. Apply the argument to the transposed test relation for the two incoming groups, from B duals to A duals. Transposition converts the resulting off-block bounds into primal bounds with the inverse label permutation.

Every bond has one assignment for each of the two faces, from its tail and head respectively. Zero all entries incompatible with either assignment. The change in norm is $O_*(\epsilon)$ by entrywise bounds, so the new map is still invertible. It follows at once that corresponding block sizes agree for these assignments. All estimates above survive the change. A given face may still have distinct proposed permutations from its SW and NE sites.

**Compatibility and scale.** In the square the two mixed corners each give a transfer family $K$ from one internal edge to the other, after closing their other legs. They preserve the shared face label. For each label the restricted family has large norm because feeding its group boundary vector produces the corresponding row group of $U$, which has a bounded right inverse. In particular a matrix entry for some physical choice is large by the dimension bound. Select by $P_A,D_A$ a pure preparation and test for that label extracting one such entry at each mixed corner. The coefficient norm cost is $O_*(1)$. If the two permutations disagree there, B gives only $O_*(\epsilon)$ by the fork estimates and exact label preservation, whereas A gives a large product. Thus they agree.

Transport B back by the rounded maps, including its boundary data. For each label, square comparison with arbitrary unit selections now gives
$$
K_{1,A}\otimes K_{2,A}=K_{1,B}\otimes K_{2,B}+O_*(\epsilon)
$$
including physical indices. To remove scalar freedom contract factor 1 against its A boundary vector on the input and a coordinate on output and physical index giving a large scalar. This scalar agrees to $O_*(\epsilon)$ in B by the boundary and $U$ estimates. Division gives the estimate for factor 2, then a large coordinate of factor 2 gives it for factor 1.

**Central entries.** In the seven-site patch prepare at W and S, test at N and E, and use the mixed transfers at NW and SE. For any allowed central entry choose its four legs as basis vectors or duals. For each bypass choose a large entry of the required face group. This specifies two matched pure preparations and two matched pure tests, realized by the one-sided inverses of $P_A,D_A$. Their norms cost $O_*(1)$ and in aligned B the preparations and tests differ by $O_*(\epsilon)$. The chosen amplitude in A equals the central entry times the bypass entries by the face matchings. In B the analogous formula holds to $O_*(\epsilon)$ with the same bypass factors by the preceding step. Divide by the large product. Passing to operator norms and undoing the transport costs only polynomial factors. All choices of maps used the same domino at each bond, proving the uniform assertion.

Small singular values really matter. Already with scalar bonds, scaling every outgoing covector to $h$ and comparing two distinct positive scalar vertex values with all incoming vectors one makes every tested amplitude difference tend to zero. Boundary-preserving approximate gauges with errors tending to zero would have to tend to one by the incoming vectors, contradicting the vertex equation.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The rational checks isolate a shear and the square normalization step. They do not simulate an infinite lattice or determine optimal polynomials. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
