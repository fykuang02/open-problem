# Locality from two-fermion entanglement growth: uniqueness, stability and a local counterexample

[PC-14684](https://openrsi.foundation/openrsi-physics/commons/p/PC-014684/). On the periodic XXY chain in Piazza's example with nonzero coupling and $N\ge5$, the only simultaneous minimizers for every input pair and test mode are the site modes, up to phases and permutations. There are exceptions at $N=3,4$. For one fixed input pair alone the answer is quite different. A translation-invariant range-three quartic interaction can even make the site basis fail to be stationary for the sum of the tests.

## 1. Entropy and a useful total cost

Use the interaction-picture prescription of [Piazza, Section 4 including Eqs. (4.51)–(4.52)](https://arxiv.org/pdf/hep-th/0506124), with additional context in [New views on the low-energy side of gravity](https://arxiv.org/abs/0910.4677). At the initial instant the generator after removal of the quadratic part is the interaction $V$ restricted to the two-particle exterior square. The mode basis can be specified by any orthonormal columns $u_l$ in site coordinates, since the fixed Fourier change of reference does not restrict the optimization.

For the mode number $N_l=d\Gamma(|u_l\rangle\langle u_l|)$, where $d\Gamma$ acts on each particle and sums the two actions, an input pair $A$ is an eigenstate with eigenvalue $n_l(A)$ equal to zero or one. The one-mode state stays diagonal by number conservation. If its occupation is $p$, its linear entropy is $2p(1-p)$. The probability of changing occupation at time $t$ is $t^2$ times the sum of the squared first-order amplitudes. Time dependence of the interaction-picture generator affects only higher orders in that probability. Thus
$$
 S_l''(0;A)=4\sum_{C:n_l(C)\ne n_l(A)} |V_{CA}|^2.
$$
Summing over unordered input pairs and test modes gives
$$
                \mathcal C(U)=4\sum_l\|[V,N_l]\|_{\rm HS}^2
$$
with the unnormalized Hilbert–Schmidt norm. Since all the tests are nonnegative, whenever zero is attainable this cost and every strictly positively weighted sum have the same minimizers. Equivalently all the input wedges must be eigenvectors.

## 2. All weighted density interactions

Consider $D=\sum_{i<j}J_{ij} n_i n_j$ with real symmetric weights, omitting diagonal entries. Piazza's momentum-space kernel gives such a $D$ with constant nonzero weight $J$ on nearest-neighbor edges of a cycle and zero otherwise. To see this, project onto the site wedges $|x\wedge(x+1)\rangle$ and sum over $x$ in the Fourier basis. Each matrix element has a factor enforcing $j+k=l+m$ modulo $N$. The remaining factor is proportional to
$$
 (e^{-ik}-e^{-ij})(e^{im}-e^{il})
 =2[\cos(j-l)-\cos(k-l)]
$$
on that constraint, using angles for momenta. The proportionality factor depends on the coupling normalization and does not affect uniqueness.

Write $p_{il}=|u_l(i)|^2$ and
$$
 d_{ij}=\sum_{k\ne i,j}(J_{ik}-J_{jk})^2 .
$$
Only pairs differing by one occupied site enter the commutator. A replacement of $j$ by $i$ with spectator $k$ has number-projector entry of magnitude $|u_l(i)u_l(j)|$ and interaction-energy difference $J_{ik}-J_{jk}$. Hence
$$
                    \mathcal C(U)=4\sum_{l,i\ne j}d_{ij}p_{il}p_{jl}.       \tag{1}
$$
Call distinct sites twins when $d_{ij}=0$ and include self-equivalence. This is transitive: for three sites the two assumed equivalences force all three internal edge weights equal, and external weights agree already. The minimizing bases are exactly arbitrary unitary changes within each twin class, followed by column permutation. Indeed each column must have support within a single class, and unitarity makes the columns there a basis.

On a cycle with $N\ge5$, the external neighbor sets of distinct sites differ in at least two entries. The minimum disagreement is $2J^2$ and the maximum at most $4J^2$. Thus uniqueness follows. For $N=4$ the opposite pairs are twin classes. At $N=3$ the entire graph is one class. The two-mode case has only a one-dimensional two-particle space. For vanishing interaction every basis qualifies.

There is also a size-independent stability estimate for the unaveraged total cost. Put $\eta=\min_{i\ne j}d_{ij}>0$. By a convex combination of permutation matrices realizing the doubly stochastic $p$, some permutation $\pi$ has $\sum_l p_{\pi(l),l}\ge\sum_{il}p_{il}^2$. Choosing phases to align those entries gives
$$
 \min_{\text{monomial }M}\|U-M\|_{\rm HS}^2
 \le2\sum_l(1-\sqrt{p_{\pi(l),l}})
 \le 2\sum_l(1-\sum_i p_{il}^2)
 \le \mathcal C(U)/(2\eta).
$$
The normalization matters when averaging over many empty-mode tests.

## 3. A fixed input pair

For simultaneous zero across the test modes of just one input wedge $u\wedge v$, the exact condition is that the wedge be an eigenvector of the interaction. All other columns are arbitrary orthonormal completions. For the cycle, group the nonzero rows $(u_i,v_i)$ by proportionality. Nonzero wedge coordinates join precisely different groups. All these pairs must be edges, or all must be nonedges. For $N\ge5$ the edge case is a single edge or a two-edge star, since the cycle has neither triangles nor four-cycles and has maximum degree two. The nonedge case says that adjacent nonzero rows are always proportional. Two orbitals supported on widely separated subsets of an independent set illustrate the degeneracy. For just one probe $l$, the first displayed equation gives the complete zero test by vanishing of occupation-changing entries alone.

## 4. Local quartic interactions need not select the given sites

Start with the unit-weight cycle $D$ and a real symmetric nearest-neighbor hopping matrix $K$ of unit amplitudes. Let $G=d\Gamma(K)$ and define
$$
              Y=i[G,D],\qquad V_\epsilon=D+\epsilon Y .
$$
Use the same definitions on Fock space. A one-body commutator with a normal-ordered quartic is quartic. The hopping terms commute with disjoint density pairs and with the double occupation of the hopping bond, so this is a translation-invariant interaction on intervals of at most three sites. It is Hermitian and $Y$ has nonzero off-diagonal matrix elements: a single hop can take an adjacent pair to a separated pair.

Along $U(t)=\exp(itK)$ the interaction expressed in the moving basis has initial derivative
$$
           -Y+\epsilon[G,[G,D]].
$$
Here $t$ parametrizes the choice of basis, independently of the short physical evolution in Section 1. In the site basis the double commutator is real and $Y$ is purely imaginary. In the squared-modulus cost the real term therefore contributes no first derivative, while the diagonal $D$ never changes occupations. Exactly,
$$
        \left.\frac{d}{dt}\mathcal C_{V_\epsilon}(U(t))\right|_0
          =-2\epsilon\,\mathcal C_Y(I)\ne0\quad(\epsilon\ne0).
$$
This refutes universal selection of the specified site basis even arbitrarily near the density kernel. It does not imply that optimal orbitals are spatially extended or that no alternative notion of locality works.

Run `python -I -B check.py` with NumPy and SciPy. [The checks](output.txt) compare (1), the full pair sum and the commutator expression and test the directional derivative by finite differences.
