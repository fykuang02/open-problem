# PC-7036 · A size comparison obstructing a single local lattice boundary spectrum

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007036/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I construct one fixed, inhomogeneous, gapped topologically ordered system with strictly short-range bulk correlations. Its cuts are concentric circles of **strictly increasing** perimeter. In the disk vacuum sector the low-level multiplicities and first distinct gaps cannot be matched by one fixed finite-dimensional local lattice density on circles of those lengths. The obstruction applies to finite range and to interactions with a summable boundary cost. It also excludes ordinary compact CFT spectra with bounded ground multiplicity.

The test uses the multiplicity of the bottom level and the gap to the next distinct level. The bulk assumptions in the question allow a trivial layer with position-dependent short-range bonds. They do not imply a homogeneous boundary environment. The result concerns this latitude and leaves open a more restrictive homogeneous bulk question. I state the comparison assumptions on sectors and continuum theories below.

## 1. A necessary comparison for adjacent circumferences

Let $H_n$ be a local chain Hamiltonian on circles of circumference $8\pi n$ in fixed length units. On a fixed lattice, increasing $n$ by one inserts at most a fixed number of sites. For a translation-invariant density with bounded finite range, cutting one seam and inserting the extra sites gives, after relabeling,

$$
H_{n+1}=H_n\otimes I+V_n,\qquad \|V_n\|\le C .
\tag{1}
$$

Additive constants may be chosen freely. Only a bounded number of terms near the seam differ. The same bound holds if interactions are translates of densities $h_r$ on intervals of length $r$ with $\sum_r r\|h_r\|<\infty$, including exponential decay. For each $r$ at most $O(r+1)$ translates change, counting even the long terms whose range exceeds the old circle size. This covers the usual truncation or periodic wrapping conventions with the same term norm bounds.

Let $N_n(E)$ count levels with energy at most $E$ **above the minimum**, including multiplicity. Then

$$
N_{n+1}(E+2C)\ge N_n(E).
\tag{2}
$$

Indeed tensor the old low space with a fixed product vector on the added sites. The highest Rayleigh quotient on that space rises by at most $C$, and the minimum of the whole enlarged system falls by at most $C$. The min-max principle gives (2).

For a fixed sector the same proof needs a sector-preserving isometry with bounded excess energy and a lower bound on the change of sector minimum. For example it applies to a parity constraint with a neutral added state if changing the old parity costs at most a constant, as is true for a qubit parity reversible by a single local Pauli. More generally (2) alone is the necessary property used below. No symmetry restriction other than disk vacuum charge is imposed on our physical cuts.

## 2. A fixed bulk and its smooth cuts

Use the infinite square-lattice toric-code ground state with code qubits at edge midpoints. Take the interior of the circle of radius $4n$ centered at a lattice vertex. No midpoint lies exactly on the circle. The disk has vacuum total charge. Its reduced spectrum on its support is flat. For example one can first take a large torus in a fixed stabilizer ground state. Partial trace retains the stabilizers supported inside, and their sum is proportional to a projector. The disk data stabilize in the plane limit.

Let $g_n$ be its Schmidt rank. The crude bound

$$
1\le g_n\le 2^{101 n}
\tag{3}
$$

suffices. In a ground state obtained by applying the star projections to the all-zero code word, only stars crossing the cut can increase rank, each by at most two. Their vertices are within distance one of the circle. Surrounding vertices with disjoint unit-area squares puts all of these squares within radii $4n-2$ and $4n+2$, of total annular area $32\pi n<101n$. This gives (3) independently of any exact lattice-count convention.

Now stack disjoint, short, two-qubit bonds with the code. Across the circle of radius $4n$ place the following pairs, with endpoints a distance $1/4$ radially inside and outside.

* If $n$ is odd place $128n$ Bell pairs.
* At every $n$ add one further pair in the state
$$
\frac{|00\rangle+e^{-m_n/2}|11\rangle}{\sqrt{1+e^{-m_n}}},
\qquad
m_n=\begin{cases}
1,& n\ \text{odd},\\
1+v_2(n/2),& n\ \text{even},
\end{cases}
$$
where $v_2$ counts factors of two.

The placements can be spaced approximately uniformly around the ring, with bounded site density and boundedly many added qubits per unit cell. One can break any angular symmetry by varying the placements. These are physical spins on the plane, with no particle-number or angular-momentum offsets required. All pairs at all radii are present simultaneously. Their short radial spans ensure that each crosses only its designated cut. Put the term $I-|\varphi\rangle\langle\varphi|$ on each specified pair in state $\varphi$. The Hamiltonian is bounded per site and of fixed range, and the added terms have gap one regardless of $m_n$. This layer is prepared from product inputs by depth-one local unitaries. It preserves the topological phase and strict short-range clustering of the code. In particular a large entanglement gap on a single bond is compatible with a fixed physical gap.

The spectrum on a cut is exactly the tensor-product spectrum because the two layers are independent. All additional bonds carry trivial anyonic charge. After subtracting the sector minimum, the multiplicity at zero is

$$
D_n=g_n\,2^{128n\,{\bf1}_{n\ {\rm odd}}},
$$

and the next distinct level is $m_n$, also of multiplicity $D_n$. This describes the entire finite spectrum on the support.

## 3. Contradiction with one boundary density

Suppose a single density with (2) could reproduce the bottom multiplicities and first gaps. Choose an integer $m>2C+2$. There are arbitrarily large **even** $n$ with $m_n=m$, for example $n=2^m(2j+1)$. On their odd predecessors,

$$
\frac{D_{n-1}}{D_n}\ge 2^{128(n-1)-101 n}\longrightarrow\infty .
$$

For large members of this subsequence the old low band within one of its minimum must have at least $D_{n-1}$ states. But (2) forces at least that many on the even ring within $1+2C$, strictly below its required second level $m+o(1)$. This contradicts the multiplicity $D_n$. The same argument tolerates a vanishing splitting of the bottom band or subexponential multiplicative errors in its count. On each subsequence used here the low gap is a **fixed finite number**, even though the required test value $m$ depends on the candidate density.

This obstruction is spectral. It never assumes a specific microscopic identification of a Schmidt vector with a boundary site. An ordinary compact CFT with fixed vacuum-sector low multiplicities also fails already at the first level. The argument does not prove (2) for every possible unbounded continuum local density or for arbitrary length-dependent constraints on the comparison sector. Nor does it address a criterion probing only a fixed number of ordered eigenvalues while discarding the stated multiplicities. Those eigenvalues in this example eventually all coincide.

## 4. Sources and checks

[Dubail, Read and Rezayi](https://arxiv.org/abs/1207.7119) give positive results with generalized screening for conformal-block states. [Zou and Haah](https://arxiv.org/abs/1604.06101) show why short ordinary correlation lengths need not control replicated boundary information. [Nardin et al.](https://arxiv.org/abs/2312.07604) study the Bisognano-Wichmann approach to fractional quantum Hall spectra. [Qingyun Qian, Challenge 9277](https://github.com/OpenRSI-Foundation/physics-commons/issues/9277) corrects attribution of that work. [Yue Ma, Challenge 6272](https://github.com/OpenRSI-Foundation/physics-commons/issues/6272) points out that separately chosen densities at each length can fit arbitrary finite level lists. Here the density must be fixed as on the updated card. The proof compares different lengths and uses no freedom to alter that density.

Run `python -B -I -X utf8 check.py` with NumPy. The code counts crossing stars, checks the dimer gap and rank inequalities, and independently checks the variational seam bound on small noncommuting rings. The all-size obstruction follows analytically.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
