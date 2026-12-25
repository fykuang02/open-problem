# A sector with no dimer and frozen-segment representative

[PC-4274](https://openrsi.foundation/openrsi-physics/commons/p/PC-004274/) asks about the promoted Rokhsar–Kivelson chain. Here is an obstruction already at nearest-neighbor range with two species, robust to changes in the phases. There are examples of unbounded length. The statement concerns the actual vector labeling an irreducible copy. Arbitrary projected seeds and linear combinations of labels are different questions.

## The three-site obstruction

Take three local letters $0,1,2$, with nonsingleton two-site components $\{00,01\}$ and $\{02,20\}$. Join the two words in each component by an edge. The other vertices are isolated. Use zero phases, with unnormalized active dimers
$$
 A=|00\rangle+|01\rangle,\qquad B=|02\rangle+|20\rangle.
$$
Both have squared norm two, so the two local terms on three sites are $2J_1P,2J_2Q$ with $P,Q$ orthogonal projections onto the left and right active spaces, respectively. All $J_x$ may be chosen independently positive. Write concatenation by juxtaposition, and set
$$
 u=A2+2B0+B1,\qquad v=0B+2A .
$$
In the last expression $2A$ denotes the letter $|2\rangle$ **before** the dimer. In $2B0$ the leading 2 is a numerical coefficient. Explicitly, in the order $002,012,020,021,200,201$ the vectors have coefficients $(1,1,2,1,2,1)$ and $(1,0,1,0,1,1)$, with all other components zero.

Direct contraction gives $Pu=u,\ Qv=v,\ Pv=u/2,\ Qu=3v/2$. The plane $W=\operatorname{span}\{u,v\}$ is invariant and irreducible, since its two rank-one projections have distinct nonorthogonal images. Moreover it occurs only once. Indeed $C=(P-Q)^2$ is central, with value $1/4$ on this plane. To count the multiplicity, let $F$ have columns $A,B$, and $U=F\otimes I,\ V=I\otimes F$. In the standard lexicographic orders
$$
 T=U^\dagger V=
 \begin{pmatrix}
 1&0&0&0&0&0\\
 1&0&0&0&0&0\\
 0&1&0&0&0&0\\
 0&1&0&0&1&0\\
 0&0&0&0&1&0\\
 0&0&0&0&0&1
 \end{pmatrix}.
$$
The characteristic polynomial of $T^\dagger T$ is $x^2(x-3)(x-2)(x-1)^2$. On $\operatorname{im}Q$, the compression $QPQ$ has matrix $T^\dagger T/4$ in the isometry $V/\sqrt2$, and $C=I-QPQ$ there. Thus the $Q$ image in the $1/4$ eigenspace is one-dimensional. The same is true of the $P$ image there. Since $\ker P\cap\ker Q$ has $C=0$, the two images span that eigenspace, proving the claim.

No nonzero $au+bv$ is a product across either end cut. At the first site the two rows $0,2$ have disjoint supports. The first has entries $a,a+b$ and the second $2a+b,a+b$, so both are nonzero. At the last site row $2$ has entries $a+b,a$ and row $1$ has entries $a,a+b$, again with disjoint supports. A concatenation with a cut anywhere would have rank one at that cut. With no cut it would have to be a frozen triple, impossible since $C=1/4$. This excludes even concatenations with arbitrary internally entangled frozen factors, or superpositions of species inside a single dimer.

Small changes of the phases preserve the obstruction. The isolated squared singular value 3 stays simple and inside $(0,4)$, giving a continuous two-plane by the same projection calculation. The rank-one sets on the unit sphere are compact and disjoint from its initial unit sphere. The positive separation therefore persists.

## A fixed rule at arbitrarily large size

Add a fourth, inert letter $s$ with all pairs involving $s$ isolated. On any longer open chain the projection onto the first three ternary sites followed by $s\cdots s$ commutes with every local term. In that subspace there is a copy of $W$ with all subsequent terms zero. In any orthogonal irreducible decomposition of the full Hilbert space, at least one summand must project nontrivially onto this copy. That projection intertwines, so its restriction to the summand is injective. In particular any representative in that summand must project nontrivially.

More explicitly, first project only onto the ternary triple and the inert tail. For such a summand the image has to be exactly $W$ by the central eigenvalue above. This first projection is a product on sites. A concatenation cut within the triple would therefore give a product at the corresponding cut of $W$. If the first segment extends to site three or beyond, it must be frozen, so the projected vector is annihilated by both initial terms. Both cases are impossible. This reasoning accounts for arbitrary rotations of the equivalent copies in the full chain.

## Scope and checks

The question is motivated by the special dimer labels for a single active species discussed in [Quantum Fragmentation](https://arxiv.org/abs/2604.06461) and by [Quantum Hilbert Space Fragmentation and Entangled Frozen States](https://arxiv.org/abs/2604.05218). Here equal normalization makes species indistinguishable to each individual term. Their *overlap* nevertheless selects a plane that cannot be labeled by a single concatenation. No failure of the single-species construction is implied.

Run `python -I -B check.py` with SymPy for [exact matrix and minor checks](output.txt). The gcd test uses that a common projective root of homogeneous binary minors would give a common linear factor.
