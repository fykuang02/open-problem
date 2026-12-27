# PC-8907 · Constant storage time in a weakly linked noncommuting regime

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008907/) · Partial result for a fixed family of gauge couplings and coarse-grained thermal baths.

## The regime

Take a periodic [Bombín subsystem code](https://arxiv.org/abs/0908.4246) with bounded local stabilizer generators, bounded degree and dressed distance at least $c_0 L$ on the torus, as for regular tilings of linear systole (see the [homological distance bound on p. 10](https://arxiv.org/pdf/0908.4246#page=10)). Use compatible sizes. Partition the spins periodically into fixed finite blocks. On all gauge links wholly inside blocks keep arbitrary fixed bounded nonzero couplings. On crossing links keep fixed nonzero couplings of magnitude at most $J$. Blocks may contain intersecting noncommuting checks. All links are present even as $L$ grows.

Use independent reservoirs for each single-spin Pauli, at any **fixed** positive temperature, with a common finite coarse-graining window $T_a$. Use the time-independent [Mozgunov–Lidar CGME, Eqs. (65a,b)](https://arxiv.org/pdf/1908.01095#page=13), in units $\hbar=1$. Assume an integrable correlation kernel on the finite time square with continuous spectral density positive on an open interval. For example take the same strictly positive spectrum proportional to $\exp(\beta\omega/2-\omega^2/\Omega^2)$ for every channel, with the convention $S(-\omega)=e^{-\beta\omega}S(\omega)$. Its prefactor can be weak but is fixed and positive. This is a statement about the specified master equation, without a uniform claim of microscopic approximation accuracy.

For each such choice of blocks, internal couplings, baths and temperature, there exists $J_*>0$ independent of system size such that for $0<J<J_*$ the optimal passive storage time to any fixed Bell fidelity threshold in $(1/2,1)$ is

$$
\Theta(1)\qquad (L\to\infty).
$$

The upper bound holds for every initial encoding and readout. The lower bound applies to standard subsystem encoding with fixed starting syndrome and independent gauge state, including a low-energy one. The coupling hierarchy matters. The allowed $J_*$ can be extremely small at low temperatures or weak reservoir coupling. This does not decide the question for comparable link strengths.

## 1. Why the short-time lower bound survives noncommuting gauge terms

For each physical Pauli $P$ the Heisenberg operator $P(u)=e^{iHu}Pe^{-iHu}$ belongs to $P\mathcal G$, where $\mathcal G$ is the linear span of the gauge Pauli group. Indeed conjugation by a Pauli preserves this algebra. By the independent-bath CGME formula, one can choose jump operators channel by channel in this same subspace. In time variables the positive rate matrix is obtained by integrating the positive kernel on the square of the window against the two Heisenberg operators. The Lamb shift and every jump norm square belong to $\mathcal G$, since each product uses the same $P$. Thus a quantum-jump history has Kraus operator equal to the product of its physical Pauli labels times an element of $\mathcal G$, including the no-jump segments. In the initial sector this latter element acts trivially on the logical factor.

The summed jump intensity per site is bounded by a constant $b$, using $\|P(u)\|=1$ and the integrated absolute kernel divided by $T_a$, summed over the three channels. Thinning independent Poisson clocks of rate $b$ per site dominates the set of sites ever hit up to time $t$, by independent occupations of parameter $p=1-e^{-bt}$. This coupling allows history-dependent acceptance.

Use a minimum-weight Pauli recovery with the measured syndrome difference at readout. Join spins sharing a stabilizer generator in a bounded-degree graph. On the support of the union of actual and recovery Paulis, each connected component separately has matching syndrome, since each check touches at most one component. The recovery has no greater weight on each component than the actual error, by local replacement. Failure requires some component of size $m\ge c_0L$ supporting a nongauge centralizer element, and at least half of its sites must have been hit. Connected sets of size $m$ containing a given spin number at most $D^{2m}$ for $D$ the maximum degree enlarged to at least two, by a spanning-tree tour. The failure bound is therefore

$$
O(L^2)\sum_{m\ge c_0L} (2D^2\sqrt p)^m .
$$

For small fixed $t>0$ this vanishes. Each successful history restores the Bell pair exactly and its gauge-only factor cannot read the stored qubit. This argument does not require weak crossing links.

## 2. A size-independent entanglement-breaking criterion

We prove the upper-bound tool explicitly. Split a finite-block Lindbladian as

$$
\mathcal L=\sum_i \mathcal L_i+\sum_X V_X,
$$

with independent primitive block generators $\mathcal L_i$ of finitely many types, and Hermiticity-preserving interactions on block sets $X$. Here primitive means convergence to a unique faithful state. The perturbations need not be generators individually. Norms of maps below are diamond norms.

At time $t_*$ sufficiently large the normalized Choi matrix for each independent block has a **strictly positive** expansion in a fixed product basis of density matrices on block output and block reference. Indeed for block dimension $d_i$ choose $d_i^2$ linearly independent output densities forming a small simplex centered at its faithful stationary density in the trace-one hyperplane, and a similar reference simplex about $I/d_i$. At infinite time the product has positive uniform coordinates. By convergence the coordinates at $t_*$ exceed a common $\delta>0$. Let $C$ bound the operator norms of the local product dual matrices, enlarged so $C/\delta\ge1$. Put $B=2eC/\delta$, with $e$ Euler's number. It suffices that

$$
t_*\Lambda<1/5,\qquad
\Lambda=\sup_i\sum_{X\ni i} B^{|X|}\|V_X\|_\diamond .
$$

To see this, fix any product coordinate and divide its full Choi coefficient by the product of the independent coefficients. In the time-ordered Duhamel expansion, group insertions by connected components of their overlap graph on block supports. Disjoint components factor because the reference input is a product of normalized maximally entangled pairs, the free channels factor, and summing shuffles of ordered integrals gives the product of their simplices. Thus the ratio is a sum over disjoint nonempty block sets $U$ of products of their real connected weights $w_U$, including the empty product. For $m$ insertions with connected overlap graph and union $U$, the absolute contribution is bounded by

$$
(C/\delta)^{|U|}\frac{t_*^m}{m!}\prod_{j=1}^m\|V_{X_j}\|_\diamond .
$$

This uses trace norm one of the input, free channels of diamond norm one, and the product dual functional on $U$. The expansion is absolutely convergent at fixed volume.

In fact $\sup_i\sum_{U\ni i}2^{|U|}|w_U|\le t_*\Lambda/(1-4t_*\Lambda)$. Overcount connected lists by rooted labeled spanning trees with the root insertion containing $i$. Give each vertex of support $X$ weight $(2C/\delta)^{|X|}\|V_X\|_\diamond$. Each child meets its parent, so a vertex with $k$ children costs at most an extra $|X|^k\le k! e^{|X|}$ from choices of where children attach. Summing from the leaves gives at most $\Lambda^m\prod k!$ for each tree. The factors $k!$ order the children. There are at most $4^{m-1}m!$ rooted plane labeled trees, proving the bound by summation.

For block subset $A$ let $Z(A)$ be the same disjoint-set sum restricted to $A$. It is positive and $Z(A)/Z(A\setminus\{i\})\ge1/2$ by induction starting at $Z(\varnothing)=1$. Indeed separate out the component containing $i$. After division by $Z(A\setminus\{i\})$ the correction to one has absolute value at most $\sum_{U\ni i}|w_U|2^{|U|-1}<1/2$ by the smaller-set ratios. All full Choi coordinates are consequently positive. Trace one makes this a convex combination of product densities across output and reference, hence an entanglement-breaking channel.

## 3. Verifying the criterion for the thermal generator

At zero crossing strength the generator factors by blocks. Each block is primitive. For one reservoir the finite-window Kossakowski form on distinct Bohr frequencies is a Gram matrix of Fourier transforms of windowed exponentials against the bath spectrum. A combination vanishing on its positive interval vanishes identically by analyticity, so the form is positive definite. The jumps for this reservoir therefore span all nonzero Bohr pieces of its Pauli and in particular their sum, the Pauli itself. A stationary state exists by compact time averaging. Its support is invariant under every jump by taking the diagonal equation on its kernel, hence under every single-site Pauli, proving faithfulness. For any adjoint eigenoperator $A$ with imaginary eigenvalue, the dissipative identity

$$
\mathcal L^*(A^\dagger A)-\mathcal L^*(A^\dagger)A-A^\dagger\mathcal L^*(A)
=\sum_j[L_j,A]^\dagger[L_j,A]
$$

has zero expectation in the faithful stationary state. Thus $A$ commutes with all the Paulis and is scalar. Boundedness excludes peripheral Jordan blocks, proving convergence.

The remaining point is uniform smallness in the **weighted local** norm, since global norm continuity alone would not suffice. Write $H=H_0+H_{\rm cross}$ using the block split. In the interaction picture of $H_0$, a crossing term still has norm at most $J$ and meets two blocks. In the nested commutator expansion for $P(u)$ the $m$th insertion must meet the previous union of at most $m$ blocks. For crossing degree at most $\Delta$ counting multiplicities, at order $m$ the sum of norms for a fixed root is bounded by

$$
(2\Delta J|u|)^m ,
$$

since $\Delta^m m!$ counts choices, each commutator costs a factor two, and the ordered simplex supplies $|u|^m/m!$. Supports are connected with at most $m+1$ blocks. This bound also covers negative $u$.

The CGME terms of Eqs. (65a,b) are bounded integrals of products of two such operators from the same root, acting on either side, together with their adjoints. The terms of total order $m\ge1$ thus cost at most $C_1(m+1)(\Delta JT_a)^m$ per root in diamond norm, by the elementary bound for left and right multiplication. Pair adjoints to make each term Hermiticity-preserving. The constant covers the finite window kernel and finitely many spins per block. For a specified block in a support, possible roots are at graph distance at most $m$, numbering at most $(1+\Delta)^m$. Including the bare crossing commutator gives

$$
\Lambda\le 2\Delta J B^2+
C_1 B\sum_{m\ge1}(m+1)
[B(1+\Delta)\Delta JT_a]^m .
$$

This tends to zero uniformly as $J\downarrow0$. The proof also applies to fixed-neighborhood truncations of the evolved operators if they retain the entire root block and use the corresponding restricted Hamiltonians. Choose a positive $J_*$ satisfying the criterion. At $t_*$ no readout can produce Bell fidelity above $1/2$ since the state is separable from the reference. This persists at later times by the semigroup property.

## Scope and checks

[Eventual entanglement breaking](https://arxiv.org/abs/1902.08173) motivates the finite-block starting point. [High-temperature Gibbs separability](https://arxiv.org/abs/2403.16850) concerns states rather than the finite-time Choi coefficient argument here. The [thermal-phase memory construction](https://arxiv.org/abs/2509.15204) does not assert storage for these weak links. The result leaves the homogeneous strong-link regime open.

Run `python -I -B -X utf8 check.py` for [finite checks](check_output.txt) of the gauge coset and product dual representation. They test key algebra, not a lattice-size extrapolation.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
