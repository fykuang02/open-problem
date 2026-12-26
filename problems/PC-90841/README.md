# PC-90841 · Energy and stationarity obstructions to product states

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090841/)

For every allowed exchange on either lattice we prove two exclusions.

1. The energy per site of **any** singlet matching exceeds the infimum by a positive amount depending only on the exchange. This includes periodic products for the milestone, translation-invariant mixtures of matchings, and matchings with arbitrarily long bonds.
2. A translation- and SU(2)-invariant ground state cannot factor across the cosets of **any proper subgroup** of the translation lattice. In particular a product of decoupled interacting chains cannot realize the liquid even if the individual chains are critical.

These results do not exclude entangled arrays of chains or general valence-bond superpositions. Both the existence question and the periodic paramagnet milestone remain open.

### 1. A strict variational bound independent of the matching

Use the spin-$1/2$ convention of the question and set $M=\max(0,\max_v J(v))$. A singlet bond contributes $-3J(v)/4$, with zero correlation between different dimers. Its best possible energy per site is bounded below by $-3M/8$, by assigning half of each bond to each endpoint. This also bounds spatial averages of the local energy from below even in the absence of a limiting frequency. If $M=0$ the fully polarized state already has negative energy $\sum_v J(v)/8$.

Suppose $M>0$ and fix $v$ with $J(v)=M$. Put $r_m=Rv+mv$ for the lattice rotation $R$. Then $f_m=J(r_m)$ is finitely supported with $f_0=M$. Some $m$ has

$$
 D=2J(r_m)-J(r_m+v)-J(r_m-v)\ne0,
$$

since a sequence with vanishing second difference is affine. In fact, if $f_{\pm h}=0$ for an integer $h>0$, summing the second difference against $h-|m|$ for $|m|<h$ gives $2M$. One may choose $|D|\ge 2M/h^2$.

Write $r=r_m$. The four sites $0,v,r,r+v$ are distinct and tile the whole lattice by translates. Partition into cosets of the finite-index subgroup $\mathbb Zv+\mathbb Zr$, then into two-by-two cells in each such coordinate grid. Each cell has bonds $12,34$ of strength $M$, bonds $13,24$ of strength $J(r)$ and the two remaining bonds of strength $J(r+v),J(r-v)$. On the singlet space spanned by the two singlets on $12,34$ and the total singlet of the two triplets, the cell Hamiltonian has matrix, up to a basis sign,

$$
 \begin{pmatrix}
 A & \sqrt3 D/4\\
 \sqrt3 D/4 & B
 \end{pmatrix},\quad
 A=-3M/2,\quad B=M/2-\frac{2J(r)+J(r+v)+J(r-v)}{2}.
$$

Indeed each cross-pair in the triplet singlet has expectation $-1/2$, since the sum of the four is $-2$ and the pairs are symmetric. On the dimer product the cross terms act as $D\,\mathbf S_1\cdot\mathbf S_3$, creating an orthogonal singlet with norm $|D|\sqrt3/4$ by the one-spin marginals.

The product of the lower cell singlets has zero intercell energy by spin symmetry. Average over its finite translation orbit. We obtain

$$
 e_0(J)\le -\frac{3M}{8}
 -\frac{\sqrt{(B-A)^2+3D^2/4}-(B-A)}{8}
 <-\frac{3M}{8}.
$$

This bound is strict even if the candidate matching has exact cancellation of all dimer-pair excitations. The competing cells need not preserve that matching. The bound passes to weak limits of translation-invariant matching mixtures by locality of the energy.

### 2. The coset obstruction

Assume $\omega$ has the two invariances and minimizes the energy. We use stationarity $\omega([H_J,F])=0$ for every local $F$, which follows from the ground-state characterization in [Bratteli, Kishimoto and Robinson](https://doi.org/10.1007/BF01940760). All commutator sums here are finite.

Suppose the state is a product of its restrictions to the cosets of a proper subgroup $U$. The restrictions are spin invariant. Write $C(x)=\omega(\mathbf S_0\cdot\mathbf S_x)$, so $C(0)=3/4$. Correlations across different cosets vanish. Since $e_0(J)<0$ by Section 1 there must be a nonzero $a\in U$ with $C(a)\ne0$. Choose a different coset $V$ meeting the support of $J$, possible by the generating hypothesis. Define, for $z\in V$,

$$
 l_z=J(z)-J(z-a).
$$

This is a nonzero finite sequence. Equality of the two functions on $V$ would make a nonzero finite support periodic under $a$.

For each $y\in V$ test stationarity with $F_y=(\mathbf S_0\times\mathbf S_a)\cdot\mathbf S_y$. Only the bonds $0z,az$ for $z\in V$ contribute in expectation. Internal bonds in $U$ leave one spin in $V$ and internal bonds in $V$ leave a vector with vanishing mean in $U$. Bonds involving a third coset leave a single spin there. In commuting a bond touching $y$ with $F_y$, the contribution from the commutator on $y$ leaves just one spin in $V$ when the other endpoint is in $U$. This also applies if the other endpoint is $0$ or $a$.

Explicitly, the part from a commutator on $0$ is

$$
 i\sum_{b,c,d,e,f}\epsilon_{bcd}\epsilon_{ebf}
 \omega(S_0^f S_a^c)\omega(S_z^e S_y^d)
 =\frac{2i}{3} C(a) C(y-z)
$$

by the invariant two-point tensor, valid also at $y=z$. Commuting on $a$ reverses the sign. Hence

$$
 \sum_{z\in V} l_z C(y-z)=0\qquad(y\in V).
$$

Multiply by $l_y$ and sum. Each spin component $T^b=\sum_z l_z S_z^b$ has $\omega((T^b)^2)=0$ by invariance. In the GNS representation $T^b$ and every translate therefore annihilate the state vector.

Choose $p,q$ the unique minimum and maximum of a generic real linear functional on the support of $l$. Translating by $q-p$ leaves exactly one common site $q$, as follows by equality in the maximal possible difference of the functional. Thus

$$
 [T^1,\tau_{q-p}T^2]=i l_q l_p S_q^3.
$$

The left side annihilates the state vector, whereas the right side has norm $|l_q l_p|/2$ on it. This contradiction proves the second exclusion without a gap, purity, a decay assumption or a chain ansatz.

### Relation to prior work and checks

[Haoyu Sun, #8438](https://github.com/OpenRSI-Foundation/physics-commons/issues/8438), [proof, Theorems 3–4](https://github.com/DavetheSlayer/physics-commons-solutions/blob/57e46b7b63f0c91d31ba0c708a1e0d61a70bb8dc/pc-90841/proof.md), studies cancellation for exact dimer eigenstates, gives a five-shell energy exclusion and uses four-site variational states for specific exchanges. The new point in Section 1 is a universal choice of a competing cell by a transverse second difference. The coset stationarity argument is separate. Models using other interactions or decorations, such as [Raman et al.](https://arxiv.org/abs/cond-mat/0502146) and [the decorated Heisenberg construction](https://arxiv.org/abs/2004.02174), are outside this class.

Run `python -B -I -X utf8 check.py` with NumPy. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The checks project the full spin matrices, include an exchange with zero central second difference, and test both coincidence and noncoincidence in the chirality contraction.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
