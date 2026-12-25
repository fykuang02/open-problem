# A component-size criterion for long Bell pairings

For [PC-1374](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/) the large-irreducible-block test can be decided exactly on a class of states with unbounded Schmidt ranks. Different answers occur even among states having **identical maximally mixed reductions on every fixed-length interval and identical maximal entanglement across the middle cut**. The inputs that distinguish them are nonlocal pair correlations.

## Result

Take $2n$ sites of dimension $q\ge2$, with a perfect matching. The state is the tensor product over matched pairs of maximally entangled states. On-site unitaries preserve the test, so take each pair in $q^{-1/2}\sum_a|a,a\rangle$. Work on the open chain, and call an operator local at range $r$ when its support is contained in an interval of at most $r$ sites. Include all sums of such operators that are Hermitian and have the state as an eigenvector. Assume that the shortest matched distance exceeds $2(r-1)$.

Construct a graph $G_r$ on the $n$ pairs. Join two pairs if their four sites can be grouped into two disjoint short links, each link joining the two pairs with distance at most $r-1$. Let the connected component sizes be $s_1,\ldots,s_b$. Then the exact largest irreducible dimension for the unital complex algebra of parents is
$$
 D_{\max}=\prod_{j=1}^b(q^{2s_j}-1).
$$
In particular, for families whose shortest matched distance diverges, the scar criterion holds **if and only if** for some fixed $r$,
$$
                 \sum_{j=1}^b q^{-2s_j}\longrightarrow0 .
$$
This follows from $1-\sum x_j\le\prod(1-x_j)\le\exp(-\sum x_j)$ with $x_j=q^{-2s_j}$. The same proof works on rings with the distance and interval test taken cyclically.

## Why all sums of local parents are controlled

Orient every pair temporarily. On its first endpoint take a Hermitian operator basis of the identity and traceless matrices, and on the other take their transposes. A local basis string uses at most one endpoint of each pair. On the selected state the resulting vectors are orthogonal for different abstract labels (the set of occupied pairs and their basis indices), choosing a Hilbert–Schmidt orthogonal basis. The two choices of endpoint give the same vector.

A nonempty abstract label has at most two local lifts. Indeed two distinct lifts agreeing on any one endpoint would place both endpoints of a changed pair within $r-1$ of that common endpoint, violating the distance condition. Hence distinct lifts must be complementary on the whole label. Coefficient cancellation for an eigenvector is therefore possible only by differences of the two lifts, up to scalars. This argument allows cancellations across the entire chain. It does not assume termwise annihilation.

All pairs in any such difference belong to a single component, in fact to a clique. A difference annihilates the product of Bell pairs within that component and is Hermitian. Every parent therefore preserves the two local subspaces of each component, the Bell line and its orthogonal complement. Jointly choosing one subspace per component gives the stated upper bound on $D_{\max}$.

## Sharpness and the entire decomposition

Within each connected component choose a spanning tree and reorient the pairs recursively so that the two links witnessing each tree edge are first to first and second to second. The orientation need not fit the nontree edges. Identify the component Hilbert space with matrices on $s$ qudits by vectorization in this orientation. The Bell product becomes the identity. For every Hermitian single-qudit or tree-edge matrix $M$, the difference between $M$ on the first endpoints and $M^T$ on the second is an allowed parent acting by
$$
                         W\longmapsto [M,W].
$$

These commutators generate the adjoint action of $\mathfrak{sl}_{q^s}(\mathbb C)$ under brackets and complex linear combinations. To see this, grow the tree one edge at a time. For an old connected set of dimension $d$ and a new leaf of dimension $q$ we already have $\mathfrak{sl}_d\otimes I$ and $I\otimes\mathfrak{sl}_q$ before applying the adjoint representation. A tree interaction supplies a nonzero simple tensor of two traceless matrices. Repeated brackets with the two local algebras span the full tensor product of the two traceless spaces, since each simple Lie algebra is its own irreducible adjoint module. The three spaces together span all traceless matrices. This proves the induction, including a single vertex as base.

The traceless subspace is irreducible under the resulting action, again by simplicity. The unital associative algebra restricted there is the full matrix algebra by Burnside's theorem. Independent components can be acted on separately, so each joint subspace described above is irreducible, with dimension the product of $q^{2s_j}-1$ over the selected complements. They are inequivalent because each component algebra acts trivially on its Bell line and nontrivially on its complement. Extra parents cannot join the subspaces by the upper-bound argument. This proves the formula.

## Geometry without any difference in local marginals

Match the two halves of an open chain in the same order. With $r=2$ the graph is connected, and only the Bell line is lost from the largest block.

For an opposite example take $n=k^2$. Number the sites of each half from zero and pair $i=ka+b$ to the second-half position $kb+a$. Every pair has distance at least $2k-1$. For each fixed $r$, eventually there is no edge at all. Indeed if the first-half sites are distinct and within $r-1$, the change in $a$ is at most one and the change in $b$ is nonzero, so the change in the second-half position is at least $k-1$. Two links crossing the middle would force the endpoints of a pair near the same cut, also impossible. The largest dimension fraction is $(1-q^{-2})^n$. Defining any additional lengths by the same-order matching still gives failure of the limit along the square subsequence.

One can also replace each of the $k^2$ letters by an ordered block of $s$ sites in both halves, preserving internal order. For any fixed $r\ge2$ and sufficiently large $k$ the graph consists exactly of the $k^2$ blocks. Indeed close sites in different first-half blocks must come from block indices within $r-1$, so their second-half blocks differ by at least $k-1$. The fraction is $(1-q^{-2s})^{k^2}$. The transition in this example is governed by $s-\log_q k$: divergence to positive infinity gives the criterion, divergence to negative infinity gives zero fraction, and a finite limiting offset $c$ gives $\exp(-q^{-2c})$. Thus graph connectivity itself would be too strong a requirement.

## Context and checks

The criterion being tested is the algebraic one in [Moudgalya and Motrunich](https://arxiv.org/abs/2209.03377), with general background in [Serbyn, Abanin and Papić](https://arxiv.org/abs/2011.09486). [Dooley](https://arxiv.org/abs/2601.10805) constructs local parents through factorizations of stabilizers, including antipodal pairs. The present calculation uses cancellation of lifted strings to determine the **irreducible dimensions** for arbitrary separated pairings and local dimension. No claim is made about generic thermalization or all volume-law states.

Run `python -I -B check.py`. For small separated qubit matchings it enumerates the two-lift Pauli strings directly. Acting on a vectorized Pauli basis element gives zero for even anticommutation parity and a single other basis vector up to scale for odd parity, by moving transposes across the vectorization and comparing the two orders. The connected orbit sizes are compared to all the predicted block dimensions, including multiplicities of dimensions. The script also counts the components of block transposes. See [output](output.txt).
