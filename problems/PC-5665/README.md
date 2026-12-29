# An autonomous chain with localized wave packets, logarithmic operator entropy and bounded recurrence subsequences

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-5665](https://openrsi.foundation/openrsi-physics/commons/p/PC-005665/) · Partial result

## Model and result

Use bits for the von Neumann entropy of the vectorized operator normalized by its Hilbert–Schmidt norm, cutting the chain between its two innermost sites and assigning each copy to its physical side. I give a time-independent model with
$$
 S(t)=1+\sum_{j\ge1} f(t5^{-j})+O(1),\qquad
 f(\theta)=2 h_2(\cos^2(\theta/4)), \tag{1}
$$
where $h_2$ is binary entropy. The error is bounded uniformly over all times. The thermodynamic limit is taken first. Thus
$$
 \limsup_{t\to\infty} S(t)/\log_5 t=2,\qquad
 \liminf_{t\to\infty} S(t)/\log_5 t=0 .
$$
At a uniformly random time in $[1,T]$, the ratio tends in probability to $4-2/\ln 2$ as $T\to\infty$.

Start with two identical spinless fermion arms. Include a control qubit at the first site of each arm. For control value 11 add a rank-one one-body perturbation at the two first sites, acting only on the even combination. The other three control values leave the arms decoupled. Explicitly, with $e_L,e_R$ the first-site basis vectors, $e=(e_L+e_R)/\sqrt2$ and $\gamma>0$ specified below, set
$$
 H_*=d\Gamma(J\oplus J)+P_{11}\,\gamma a^\dagger(e)a(e).
$$
The arms use the Jacobi matrix J below. Jordan–Wigner order runs along the fermion sites of the line and the two control qubits are independent spin factors. Thus the hopping and controlled terms have range one. To have interactions throughout, take $H=W H_* W^\dagger$, where W is the product of controlled-Z gates on every neighboring pair of occupation bits **within** each arm. Interior hopping then depends on the two outer occupations through their parity. This finite-depth local dressing preserves all densities and factorizes across the cut. This is a solvable interacting spin model with exact control sectors, not a stability claim about localization under perturbations.

Take the initial observable $\sqrt2(|11\rangle\langle00|+|00\rangle\langle11|)$ on the controls, identity elsewhere, normalized for the tracial inner product. Its entropy is unchanged by the dressing even at positive times. The controls stay conserved, and the fermionic dynamics in each sector has pure point spectrum and exponentially confined wave packets from each fixed site, as verified below.

## Two interlaced spectra from one edge change

Let $a_j=1/j$, $\delta_j=5^{-j}$, $b_j=a_j+\delta_j$ on $\ell^2(\mathbb N)$, and write $A=\operatorname{diag}(a_j)$. Choose a real positive vector u by
$$
 u_j^2=\delta_j\prod_{k\ne j}\left(1-\frac{\delta_k}{a_j-a_k}\right),\qquad
 \gamma=\|u\|^2.
$$
All products are bounded above and away from zero after removing the prefactor: $|a_j-a_k|\ge1/[k(k+1)]$, and $\sum k(k+1)\delta_k=2(1/5)/(1-1/5)^3<1$. Thus $u_j\asymp\sqrt{\delta_j}$. Use the matrix of A in the orthonormal polynomial basis obtained from $u,Au,A^2u,\ldots$, the normalized u first. This is the bounded nearest-neighbor J. Indeed symmetry and degree make it tridiagonal, and polynomial density on the compact spectral support with positive mass at each atom gives completeness.

In the 11 block the even arm now sees $B=A+uu^*$, the odd arm A. The characteristic identity
$$
 1-\sum_j\frac{u_j^2}{z-a_j}
   =\prod_j\left(1-\frac{\delta_j}{z-a_j}\right)
$$
holds off zero and the poles. For finite truncations use the same product formula truncated in both indices and compare residues and values at infinity. Dominated convergence then gives the identity uniformly on compact subsets. Thus the eigenvalues of B are precisely $b_j$. No $a_j$ remains since $u_j\ne0$, and zero is not an eigenvalue by strict positivity of A. Compact self-adjointness gives completeness. All $b_j$ are simple by interlacing or the rank-one eigenvector equation.

Let R send the old eigenvectors to the normalized new ones with positive j-th coordinate. The latter are proportional to $(u_k/(b_j-a_k))_k$. Relative to their j-th component their off-axis norm is at most $C j(j+1)\sqrt{\delta_j}$ by the same spacing estimate (the shifts use a fraction bounded away from one of the nearest spacings). Consequently $\|R-I\|_1\le\sum_j\|(R-I)e_j\|<\infty$ in trace norm.

## Localization for fixed sources

For clarity the pure-point statement can be strengthened here. In one arm the span of its first M physical sites corresponds to degree below M times u. For $j\le M/8$ the Lagrange polynomial $p_j$ equal to one at $a_j$ and zero at the other first M atoms obeys for $0\le x\le a_{M+1}$
$$
 |p_j(x)|\le |p_j(0)|=\frac{j^{M-1}}{(j-1)!(M-j)!}
 \le e^j(e/7)^{M-j}.
$$
Hence the vector $p_j(A)u/u_j$ approximates $e_j$ to exponentially small norm in M using the geometric tail of u. For $j\le M/16$, $Re_j$ has exponentially small norm on old indices $k>M/8$ by the explicit eigenvector formula, since $|b_j-a_k|\ge8/M$ there. The linear combination of the first $M/8$ old vectors has only a square-root M loss in the preceding approximation.

Conversely a fixed physical basis vector is a fixed polynomial of A times u, so its old coefficients are $O(5^{-j/2})$ and its new coefficients are $O((1+j^2)5^{-j/2})$. Splitting the time evolution at eigenindex $M/16$ now bounds the wave packet outside the first M sites of both arms by $C_{\rm source}e^{-cM}$ uniformly in time. This includes both mirror sectors. There is no claim of small transfer *between* large mirror radii uniformly over the source. The compact J has decreasing-to-zero local scales in the sense that its entries tend to zero along the arms.

## Operator entropy

In finite volume the two off-diagonal control blocks of the evolved observable are second quantizations of mutually adjoint one-body unitaries. They have equal weights and orthogonal labels on **both** sides. Their common entropy is therefore augmented by one bit. Factoring off the disconnected arm dynamics and choosing the adjoint as convenient, their one-body unitary has even block $V=e^{itA}e^{-itB}$ and odd block I, in the corresponding one-arm notation. The transmission block is $(V-I)/2$.

For any number-preserving Gaussian unitary with one-body transmission singular values $s_j$, the vectorized entropy equals
$$
 \sum_j F(s_j),\qquad F(s)=2h_2((1+\sqrt{1-s^2})/2).
$$
Indeed the cosine-sine decomposition uses only local left and right rotations and independent two-mode rotations of angles $\alpha_j$ with $\sin\alpha_j=s_j$, $0\le\alpha_j\le\pi/2$. Each rotation is a product of two commuting Majorana bilinear rotations, with expansion coefficients of magnitudes $\cos(\alpha_j/2),\sin(\alpha_j/2)$ for each. Products of the selected Majoranas are trace-orthogonal on either arm. In spin order the right Majoranas carry left parity, so the left monomial gains full parity for an odd selection. This map on subsets is one-to-one because the full left Majorana number is even. Thus the expansion is a Schmidt expansion with independent squared weights.

The function F vanishes at zero and is Lipschitz on $[0,1]$ by differentiation, including the limiting derivatives. Hence the entropy difference is bounded by the Lipschitz constant times the trace norm of a transmission-block difference, by the singular-value perturbation inequality. Finite arm truncations in physical coordinates converge at fixed t in this formula: the difference $V-I$ is a time integral of unitary translates of the rank-one perturbation. Strong convergence of the bounded truncated one-body dynamics, extended by identity on omitted sites, gives trace-norm convergence of that integral by domination. Thus the thermodynamic limit exists.

In the infinite system $V$ differs from $\operatorname{diag}(e^{-it\delta_j})$ in trace norm by at most $2\|R-I\|_1$, uniformly in t. This proves (1), since the ideal singular values are $|\sin(t\delta_j/2)|$.

## Recurrences and typical times

The $2\pi$-periodic f is bounded by two and $f(\theta)=O(|\theta|)$ at zero. Terms beyond $\lfloor\log_5 t\rfloor$ cost only a constant for $t\ge1$. At $t=\pi5^m$ the first m terms equal two by oddness of 5. At $2\pi5^m$ they all vanish. Thus there is even a bounded-entropy return sequence.

Write $t=5^m x$ with $1\le x<5$. The first m terms in reverse order are $f(5^k x)$ for $0\le k<m$. Multiplication by 5 modulo $2\pi$ is ergodic for normalized Lebesgue measure (invariant square-integrable functions have zero Fourier coefficients at all nonzero indices). The ergodic theorem gives convergence of the mean for almost every x. Its limit is the period average $4-2/\ln2$, by integrating $\cos^2 y\log\cos^2 y$ via the beta integral. The exceptional fraction tends to zero on each full geometric interval. Summing those lengths, bounding a partial last interval by its full exceptional length and using $T\ge5^{\lfloor\log_5 T\rfloor}$ gives the asserted convergence in time density.

## Relation to earlier work

[#4209](https://github.com/OpenRSI-Foundation/physics-commons/issues/4209) gives a localized bounded-entropy example and [#5644](https://github.com/OpenRSI-Foundation/physics-commons/issues/5644) gives unbounded logarithmic growth in a scheduled drive. [#6510](https://github.com/OpenRSI-Foundation/physics-commons/issues/6510) reports a finite computational archive. Here a static finite-range Hamiltonian gives an all-time entropy formula and two different late-time behaviors, by interlacing the spectra of its mirror channels.

For operator entropy and numerical motivation see [Classical Simulability from Operator Entanglement Scaling](https://arxiv.org/abs/2603.05656) and [Operator delocalization in disordered spin chains](https://arxiv.org/abs/2601.12446). The inverse spectral and entropy estimates below are derived directly.

## Reproduction and limits

The construction uses compact mirror arms with decaying couplings, pure-point sectors, and an exactly solvable local dressing. The localization estimate is for each fixed source, with no uniformity under translation. It gives no conclusion for homogeneous generic many-body localized phases.

Run `python -B -X utf8 check.py` here using Python 3 with NumPy, SciPy and threadpoolctl and compare with [check_output.txt](check_output.txt). Finite rank-one spectra and full Fock-space entropy checks test the construction. The late-time statements use the infinite-chain analysis. See the [work log](log.md).
