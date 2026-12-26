# PC-90891 · A bounded number of disturbed checks suffices in non-Abelian quantum doubles

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090891/) · [Lucia, Pérez-García and Pérez-Hernández (LPPH)](https://arxiv.org/pdf/2505.08991) · [Haoyu Sun, #8526](https://github.com/OpenRSI-Foundation/physics-commons/issues/8526)

**Theorem.** For every fixed finite group $G$, the canonical purified Hamiltonian of the question satisfies
$$
 \inf_{N\ge2}\operatorname{gap}(\mathbf H_{\Lambda_N,\beta})
 \ge c_G e^{-C_G\beta},\qquad \beta\ge1 .
$$
The constants here are not optimized. The same conclusion for dissipative Davies relaxation follows by [LPPH, Propositions 13–14](https://arxiv.org/pdf/2505.08991#page=13). The complete edge basis has exactly the commutant required in Assumption 1 and can be rotated to a Hermitian basis without changing the dissipator because the rates are identical across basis elements. The terms commute, have bounded range and the couplings are on-site, giving Assumptions 2–3. Only four checks meet each edge. Thus $\Omega_x\subseteq\{-4,\ldots,4\}$, $\hat g_{\min}(x)\ge e^{-4\beta}/2$ and $|R_x|=O(1)$ in (26) of that paper. Proposition 14 gives a single-exponential local lower bound and Proposition 13 multiplies it by the canonical gap. For the displayed generator with Hamiltonian part the decay gap refers to real parts, since the commutator term is skew-adjoint.

I use the **large-scale** correlation estimate of [LPPH, Theorem 44](https://arxiv.org/pdf/2505.08991#page=40). The new ingredient is a finite-region Poincaré bound polynomial in the area and exponential in $\beta$. Its proof uses group registers to compare commutators. Only a bounded number of checks need to be dropped at **any prefix** of each circuit, even if the whole circuit is long. A one-layer enlargement in the estimate for rectangles accounts for exterior interactions. The last section supplies the corresponding averaging argument.

## 1. Variances and the finite-region target

Use $\sigma=\sigma_\beta$, $\|X\|_\sigma^2=\operatorname{Tr}\sigma X^\dagger X$ and
$$
 D_R(X)=\inf_{Y\text{ supported outside }R}\|X-Y\|_\sigma^2.
$$
The observable space is the full matrix algebra. Thus $D_R$ is the form of $I-\Pi_R$ on $X\sigma^{1/2}$, with $\Pi_R$ as in LPPH, and the desired Poincaré inequality bounds $D_{\Lambda_N}$ by a multiple of $\sum_x D_{\{x\}}$. Write $D_x=D_{\{x\}}$.

Let $R$ be a closed rectangular lattice box of plaquettes, including its perimeter edges. Let $S$ be the box enlarged by one row or column in all four directions. Assume $S$ embeds as a proper box with no identified vertices. Alternatively take $R=S=\Lambda_N$ on the torus. Set $m=1+|S|$ counting edges. I prove
$$
 D_R(X)\le C_G m^5 e^{C_G\beta}\sum_{x\in S}D_x(X).
 \tag{1}
$$
The state here is always on the **original torus**. No open-boundary gap substitution is made.

## 2. Tensor coordinates after omitting two terms

Use the oriented edge labels and star transformations of the question. A vertex transformation $a$ left-multiplies outgoing labels by $a$ and right-multiplies incoming labels by $a^{-1}$. Transport along a path is the ordered product, using inverse labels for reverse traversals.

**Box.** Choose a boundary vertex $r$, a boundary edge $b$ and a spanning tree $T$ extending the perimeter with $b$ removed. For every vertex $v$ in $S$, let $t_v$ be transport along the tree from $r$ to $v$. On an edge $a:u\to v$ put
$$
 k_a=t_u g_a t_v^{-1}.
$$
Tree edges have $k_a=e$. Boundary $t_v$ and $k_b$ are functions of the physical perimeter labels alone. Keep all bare perimeter labels and all exterior labels as spectator coordinates. Keep the $t_v$ at strictly interior vertices as active coordinates.

The non-tree edges off the perimeter form a dual spanning tree of the faces of $S$, rooted at the face $p_0$ adjacent to $b$. Indeed the complement of a planar spanning tree is a dual spanning tree including the outside face (a dual cycle would cut the primal tree, and the edge count is right). Its only edge at the outside face is dual to $b$. Orient the face walks consistently. For each $p\ne p_0$ start the cyclic walk so the edge to its dual parent is **last**. Keep the coordinate
$$
 c_p=\prod_{a\in\partial p}^{\rm ordered} k_a^{\epsilon_{p,a}},
 \qquad \epsilon_{p,a}=\pm1
$$
with signs from the walk. This is conjugate to the raw face holonomy. Successively solving for the last edge from leaves to root recovers all internal chords. No such formula uses $k_b$, since $b$ belongs only to $p_0$. Finally $g_a=t_u^{-1} k_a t_v$. This proves a basis permutation between the old and new tensor coordinates.

Under a vertex change at $v\ne r$ in the box, $t_v$ becomes $t_v a^{-1}$ and all other transports from $r$ are unchanged. All dressed $k$ are unchanged. Thus an internal star projector becomes $|+\rangle\langle+|$ on one $t_v$ with $|+\rangle$ uniform. Boundary stars other than $r$ act solely on spectator coordinates, even though in physical variables they act on spokes into the box. All outside plaquettes involve spectators alone. The projector at $p\ne p_0$ in the box is the single-coordinate projector onto $c_p=e$.

**Support of the spectator algebra.** Changing the bare boundary at fixed active coordinates leaves every internal $k$ unchanged. For an oriented spoke from a boundary vertex $u$ to an internal vertex $v$, the label then changes by left multiplication by $(t'_u)^{-1}t_u$, depending only on the old and new boundary. Reversed spokes have the corresponding right multiplication. Every edge with both ends strictly interior stays fixed. Consequently each matrix unit on the spectators tensored with active identity is a physical operator outside $R$. Its input condition involves only bare spectator labels and its updates only the spectators and the spokes. This support statement is needed also for off-diagonal matrix units.

**Torus.** Use all nonroot $t_v$ and all but one $c_p$ as above, together with two active dressed handle edges. For an explicit choice denote by $H_{i,j}$ the horizontal edge from $(i,j)$ to $(i-1,j)$ and by $V_{i,j}$ the vertical edge from $(i,j)$ to $(i,j-1)$, indices modulo $N$. Take as $T$ all $V_{i,j}$ with $j\ne0$ and all $H_{i,0}$ with $i\ne0$. Use handles $H_{0,0},V_{0,0}$, both incident to the root face with top right vertex $(0,0)$. The remaining chords give the dual tree, since the $H_{i,j}$ with $j\ne0$ join every face column and the $V_{i,0}$ with $i\ne0$ link those columns in a path. This works with parallel edges at $N=2$ as well. Set $r=(0,0)$. There are no spectators. Leaf reconstruction now uses the two handle coordinates.

In both cases delete only the root star and the root plaquette from the Boltzmann weight. Denote the normalized result by $\rho$. Commutativity and positivity of the checks give
$$
 e^{-2\beta}\sigma\le\rho\le e^{2\beta}\sigma .
$$
By the coordinate calculation, $\rho$ is a product of individual active states and a possibly correlated spectator state. The handle factors are tracial. The noncommuting group multiplication has not been replaced by scalar addition.

## 3. Reduction to finitely many commutator types

In the $\rho$ norm the projections onto operators trivial on individual active coordinates commute, being weighted partial expectations on product factors. The squared distance to their common range is bounded by the sum of their individual squared distances, by simultaneous diagonalization. For each coordinate one candidate approximation is its normalized tracial twirl, valid regardless of its factor state. This twirl averages conjugations by left translations and diagonal signs (all independent choices of signs on the group). Averaging the signs kills off-diagonal entries and averaging translations equalizes the diagonal. By convexity and left unitary invariance,
$$
 D_R(X)\le e^{4\beta}
 \sum_{i\ {\rm active}}\max_{U_i}\|[X,U_i]\|_\sigma^2 .
 \tag{2}
$$
Here $U_i$ is the physical implementation of a translation times a sign on coordinate $i$. The twirl uses $U_i^\dagger X U_i$, so the difference from $X$ equals $U_i^\dagger[U_i,X]$. Right translations work equally well. We used the spectator support just proved and changed norms twice. I next construct each $U_i$ by $O_G(m^2)$ elementary gates with a constant number of finite registers.

## 4. Register circuits and their prefixes

The ancillary registers have group bases, initially at identity, and are returned to that state. A gate is a unitary on the registers and **at most one** physical edge. The registers may be reused at different edges. There is no locality restriction on ancillary transport in this algebraic comparison. Denote by $W_j$ the isometry obtained by initializing the registers and applying the first $j$ gates. The required property is
$$
 (Q\otimes I)W_j=W_j Q
 \tag{3}
$$
for every physical star or face projector $Q$ except a set of bounded cardinality depending on $j$. This is an intertwining on initialized inputs.

### Reading transport and writing a chord

A path product can be accumulated into a clean register by successive controlled right multiplications using one edge each. At a partial prefix the product is invariant under all gauge changes except at its two endpoints. Reading a dressed $k_a$ uses the closed walk along the tree to the tail, through $a$, and back along the tree. When complete it has only $r$ as an exceptional vertex. Reversing these gates erases a read on unchanged data. No read disturbs any diagonal face projector. Products, inverse products and diagonal phases on a bounded number of such reads can be computed reversibly, then the reads erased. In particular phases for $t_v$, $k_a$ and $c_p$ cost $O(m)$ gates. Right translation of $t_v$ is a single star transformation, split into its at most four edge gates. Only that star neighborhood can be disturbed in the split.

For clarity, a reversible update of a **single** dressed chord and a register, controlled by other fixed dressed chords, is performed as follows. Read those controls and the two tree transports $t_u,t_v$ to its endpoints. Conjugate the desired permutation of $(k_a,d)$ by the known substitution $k_a=t_u g_a t_v^{-1}$, using just the physical edge $a$ and the registers in one gate. Erase the controls and transports by reversing their reads. These paths avoid $a$, since it is a chord and the controls refer to other chords. Thus the controls can be erased even on superpositions. During the update only a bounded number of read endpoints and $r$ need be excepted for gauge covariance. Upon completion the changed physical configuration is gauge equivariant away from $r$ provided the carried data were gauge invariant away from $r$, since the updating rule was expressed entirely in dressed variables. Only faces incident to $a$ can change in this step.

### Transporting a face correction

To left-multiply the coordinate of a chosen nonroot face by $d_0$, initialize a register to $d_0$ and follow its unique dual path to the root. Suppose the current face word is $A k^\epsilon$ and its parent word is $C k^{-\epsilon}D$, where $k$ is the shared dressed chord. At the root choose any fixed cyclic order. Write $z=k^\epsilon$. Implement the permutation
$$
 z'=A^{-1}d A z,\qquad
 d'= C z^{-1} z' C^{-1}
    = C (z')^{-1} A^{-1}d A z' C^{-1}.
 \tag{4}
$$
This is invertible on $(z,d)$ for fixed $A,C$, as the second expression gives $d$ from $z',d'$ and then the first recovers $z$. Each control is a bounded word of other dressed chords, with tree labels trivial. The current face receives exactly its requested left multiplier, and the next face now needs left multiplier $d'$ to restore its former value. Indeed $d' C(z')^{-1}D=C z^{-1}D$. At a completed step only the starting and the next face can differ from their original values. At the root its word is free to change.

Crucially the last register can be erased. At a step of (4), $A$ involves only edges that will never again change. The same holds for $C$ because the parent's eventual outgoing chord is last in the parent word, after our shared chord. At the root there is no later update. Thus the second expression in (4) is conjugation of $d$ by a word readable on the **final configuration**. Walk the steps in reverse applying the inverse conjugations to the register only, using fresh reads and erasures, and undo the constant initialization. This returns every register to identity with all physical outputs unchanged.

For a torus handle, left-multiply its dressed $k$ by the desired constant using the single-chord operation. Besides the free root there is exactly one neighboring face to correct. If its word was $C z D$, with $z=k^{\pm1}$ and updated factor $z'$, initialize the correcting register by $C z(z')^{-1}C^{-1}$. This too is readable from final data, since the old handle follows from the new handle and the known multiplier, and $C$ precedes the outgoing chord. Apply (4) from that neighbor to the root, erase in reverse and subtract the initialization by inverse multiplication.

These operations accomplish each prescribed coordinate unitary. At completed chord updates the physical maps are equivariant under every vertex change away from $r$, and the carried data are invariant there. During a read, write or erasure only a bounded number of additional endpoints enter. This follows by the path transformation law even for paths revisiting vertices. Hence the individual gauge transformations intertwine away from these vertices, giving (3) for their averages. For face projectors, the two possibly changed face words during propagation and the faces of the currently written edge suffice, with the root included for a handle. During final erasure all face values stay fixed. A preliminary diagonal sign on the chosen coordinate introduces at most its own two exceptional gauge endpoints and no changed face values. This verifies (3) with a uniform constant. There are $O(m)$ steps, each with a bounded number of walks of length $O(m)$ on the tree. Both the ancillary dimension and the maximum number of exceptional checks are independent of $m$.

## 5. Comparing a long circuit to the edge forms

For each prefix omit just its at most $b_0$ exceptional checks from the full unnormalized Gibbs weight, calling the result $B_j$. By (3),
$W_j B_j W_j^\dagger\le B_j\otimes I$, using $W_j W_j^\dagger\le I$. Since $B_j\le e^{-\beta H_N}\le e^{b_0\beta}B_j$,
$$
 W_j\sigma W_j^\dagger\le e^{b_0\beta}\sigma\otimes I .
 \tag{5}
$$
In particular this comparison is made afresh for each prefix against the original state.

For a gate $V$ at $x$, let $Y=X-O$ where $O$ attains $D_x(X)$. Then $[X\otimes I,V]=[Y\otimes I,V]$. Omitting the two incident stars and two faces makes the weight trivial on $x$, and gives
$V(\sigma\otimes I)V^\dagger\le e^{4\beta}\sigma\otimes I$.
Therefore
$$
 \|[X\otimes I,V]\|_{\sigma\otimes I}^2
 \le 2\,\dim(\text{ancilla})(1+e^{4\beta})D_x(X).
$$
Pure register gates commute with $X$. Telescope the commutator through a circuit of length $L$. For each term the later gates are unitary on the left and the earlier gates form $W_j$ on the right. Taking Hilbert–Schmidt norms after multiplying by $\sigma^{1/2}$ on the right, using (5) and squaring the triangle inequality gives
$$
 \|[X,U_i]\|_\sigma^2\le C_G e^{(b_0+4)\beta} L^2\sum_{x\in S}D_x(X).
$$
The clean output registers justify the left side. Since $L=O_G(m^2)$ and there are at most $m$ active factors, (2) proves (1).

## 6. From a one-layer enlargement to the global bound

I give the geometric step explicitly because the right side of (1) extends beyond $R$. Use [LPPH, Assumption 5 and Theorem 44](https://arxiv.org/pdf/2505.08991#page=23). In their three allowed splits of a torus, a cylinder and a proper rectangle, respectively, with overlap thickness at least $\ell$ and all required transverse lengths and clearances at least $\ell$, their projection overlap is bounded by
$$
 \delta(\ell)\le \exp(-\ell^2/(2e^\beta))
 \qquad (\ell\ge 2^9 e^\beta(1+\log |G|)+1).
$$
This follows from their (88) using $1+\gamma_\beta\le e^\beta$. For a split $R=R_1\cup R_2$ this implies
$$
 D_R\le (D_{R_1}+D_{R_2})/(1-\delta(\ell))
 \tag{6}
$$
by the two-projection inequality (their Lemma 15). In fact the intersection of the two trivial-on-region subspaces is exactly the trivial-on-union subspace, and off that intersection the sum of the two projections has norm at most one plus their overlap.

Choose $M=\lceil 2^{14}(1+\beta)e^\beta(1+\log |G|)\rceil$. If $N\le 100 M$, apply (1) on the whole torus. Otherwise split the torus along one axis into two overlapping cylinders, then each cylinder along its wrapping axis into two proper rectangles. On each circular axis use the two closed arcs from $0$ to $3q$ and from $2q$ through the seam to $q$, with $q=\lfloor N/4\rfloor$. Overlaps have width $q$ and separated pieces have width at least $q$. These are the first two splits in LPPH. Twice applying (6) costs only an absolute factor, leaving four boxes with aspect ratio at most two, longest side at most $N-q$.

Recursively split a box of longest side $L>100 M$ along that side, writing $w=\lfloor\sqrt{ML}\rfloor$. Choose integer starting points $a$ in $[\lceil L/3\rceil,\lfloor L/2\rfloor]$ spaced $3w$ apart starting at the left endpoint, and average (6) over the splits into intervals $[0,a+w]$ and $[a,L]$. There are at least $cL/w$ choices. Both new lengths lie between $L/3$ and $2L/3$. Thus aspect ratio at most three is preserved, the shorter side is at least $w$, and the original clearance $q$ exceeds $w$. This is the third allowed split. Each child enlarged by one lies in the parent enlarged by one. The duplicated strips $[a-1,a+w+1]$ for the different splits are disjoint. Hence if both child inequalities hold with constant at most $K$ multiplying the sum of $D_x$ over their respective enlargements, the parent inequality holds on its enlargement with constant at most
$$
 K\,\frac{1+Cw/L}{1-\delta(w)} .
$$
This averaging counts edge midpoints including perimeter edges.

Along a branch the longest side drops by a factor at most $2/3$ every two splits. Read backwards from the last split, $\sum\sqrt{M/L}$ is therefore bounded by an absolute constant, and so is $\sum\delta(w)$ since $w^2\ge ML/4$. All denominators are bounded away from zero. The product of the displayed losses is uniformly bounded, also for the worst branch of the recursion. Terminal boxes have $m=O(M^2)$ including enlargement, so (1) supplies a common terminal constant $C_G e^{C_G\beta}$. Adding the four initial box bounds now proves the theorem.

## Attribution and checks

[Sun, #8526](https://github.com/OpenRSI-Foundation/physics-commons/issues/8526) discusses open-patch factorization, a conditional block argument, a local Davies estimate and an upper bound. The proof here uses a different finite-region comparison on the original torus and the published large-scale estimate, without assuming short-scale mixing. [Verification code](check.py) tests the noncommuting updates and their reversal, the boundary action and the two-step split geometry. Run `python -B -I -X utf8 check.py`. See [output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
