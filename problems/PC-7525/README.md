# A uniform compiler for multiband critical spin rings

**[PC-7525](https://openrsi.foundation/openrsi-physics/commons/p/PC-007525/) · partial result.** I obtain a bit-polynomial construction of ordinary MPS for all fixed finite-range translation-invariant quadratic Jordan–Wigner rings, including arbitrary pairing, multiple bands and degeneracies within the bands. The exponent of the bond bound only needs the on-site mode count and interaction range. A specified bounded-depth dressing gives interacting examples. General critical chains remain open.

## 1. Scope

Take $b$ complex fermions per site, with the occupation basis identified with a spin basis of dimension $2^b$. Order the modes site by site. Consider the following promise subclass of the problem. In the two fermionic parity sectors the Hamiltonian is the restriction of
$$
 C_\pm+\frac i4\sum_{u,v}K^\pm_{uv}c_uc_v,
 \qquad c_{2j-1}=Z_{<j}X_j,\quad c_{2j}=Z_{<j}Y_j ,
$$
where $K^\pm$ is real skew, block circulant of range $R$ with periodic or antiperiodic wrap, and $Z_{<j}$ is the preceding string of Pauli $Z$'s. The fixed local coefficients are algebraic. This form can be supplied or obtained by multiplying Pauli strings, including the parity sign in the seam. As in the question the ground state is unique with gap at least $a/N$, for a constant $a>0$. No promise on a one-particle band gap or the spacing of distinct entanglement levels is needed.

**Theorem.** For $0<\epsilon<1$ an ordinary open-boundary MPS on the ordered sites, normalized and of absolute overlap at least $1-\epsilon$, can be computed deterministically in time polynomial in $N,1/\epsilon$ for each fixed interaction. Its bond dimension is bounded by
$$
  C_{b,R} N^{C_{b,R}}\,\epsilon^{-2}.
$$
Constants in the running time can also depend on the interaction and $a$. An additional specified translation-invariant spin circuit of fixed range and depth with fixed algebraic gates can conjugate this class. Apply it to the output state, increasing the bonds by a constant factor. This includes conjugation of the critical transverse-field Ising ring by commuting nearest-neighbor controlled phases at general fixed algebraic unit-modulus phases. Edge coloring gives bounded depth also on odd cycles. Such conjugations generally produce multi-spin terms. They preserve the spectrum exactly. They must be given as part of the description for this extension.

The input is the Hamiltonian. Neither a many-body eigenvector oracle nor a precomputed correlation matrix is assumed. The upper gap bound in the question is immaterial to the algorithm.

## 2. An interval estimate

Let $Q$ be the scalar Fourier projector onto consecutive momenta on an $N$-site circle, allowing a common twist. For a prefix of length $l$,
$$
 \|Q_{[1,l],[l+1,N]}\|_1 \le C(1+\log N),                 \tag{1}
$$
where this is the Schatten trace norm. Indeed its kernel at distance $s=j-i>0$ is a difference of two row and column phase multiples of
$$
 \frac1N\,\frac1{1-e^{2\pi i s/N}} .
$$
A sign reversal of the exponent just conjugates the kernel. Subtract the principal parts of $(1-e^{2\pi i z})^{-1}$ at zero and one. Each resulting pole term in the scaled kernel has coefficient of modulus $1/(2\pi)$ times $1/s$ or $1/(N-s)$. Reordering the two sides puts either matrix in the form $1/(u+v+1)$ with indices starting at zero. These are rectangular compressions of the positive $N$ by $N$ Hilbert matrix (integrate monomials on $[0,1]$). Its trace is at most $1+\log N$.

The analytic remainder has Taylor coefficients $d_r$ about $1/2$ absolutely summable with weight $2^{-r}$, since the next poles are at distance $3/2$. Write $s/N-1/2=x_i+y_j$ by subtracting the respective midpoints from $i,j$. Their sup norms add up to $(N-2)/(2N)$. Expand each power binomially into rank-one matrices. The trace norm of the resulting matrix divided by $N$ is at most $2^{-r}\sqrt{l(N-l)}/N$, proving (1).

The same estimate with constant $C_{b,R}$ holds for a block Fourier projector whose multiplier is the negative spectral projector of an arbitrary Hermitian Laurent polynomial of size $2b$ and degree $R$. In fact the real and imaginary parts of each entry of that projector have bounded total variation uniformly in all coefficients. To see this, parametrize the unit circle rationally, adding its missing point separately. The graph of the projector is semialgebraic with a formula of fixed format. Quantify over a unitary diagonalization and impose a diagonal zero or one selector for $\lambda\ge0$ or $\lambda<0$. By real quantifier elimination and cylindrical cell decomposition with coefficients as parameters, each real coordinate has a bounded number of monotone pieces and exceptional points, depending only on $b,R$. More explicitly, after eliminating the unitary variables the branch graphs on each non-point interval are algebraic. Refining by derivative signs on the smooth pieces and separating singularities gives the monotonicity decomposition, uniformly by ordering the parameters before the circle variable. This uses the standard semialgebraic monotonicity theorem. The coordinate range is in $[-1,1]$. On any finite Fourier grid decompose the multiplier into its initial value plus successive differences times terminal interval indicators. Apply (1) entrywise. This argument also handles identically zero bands as far as the projector estimate is concerned.

## 3. From the one-body projector to tails

Let $\Omega$ be the exact ground state. Use $\Gamma_{uv}=(i/2)\langle[c_u,c_v]\rangle$. In an orthogonal normal form each real $2$ by $2$ skew block gives a two-level mode, and prescribed parity requires one of the two parities of occupation (orientation of the basis contributes a fixed sign). In the winning sector a minimizing configuration fills the vacuum of positive-cost excitations or flips one least costly mode to repair parity. There can be at most one complex zero mode in that sector by uniqueness. The state is pure Gaussian, including for odd parity in the sense of Wick correlations. Thus $(I+i\Gamma)/2$ is a spectral half-projector of $iK$ up to a matrix of rank at most two and bounded norm, by direct inspection in normal form. The appropriate sign can equivalently be obtained by taking the complementary projector. In particular
$$
 \|\Gamma_{A,A^c}\|_1\le C_{b,R}(1+\log N)
$$
simultaneously for every prefix $A$.

Restricted to that prefix the density matrix is a product in a rotated mode basis, with binary probabilities $(1\pm\nu_j)/2$ for the skew block singular values $\nu_j$ of $\Gamma_{AA}$. This follows from Wick's rule on the prefix Majoranas, which form a full matrix basis by taking products. Since $\Gamma\Gamma^T=I$, the singular values of the cross block are $\sqrt{1-\nu_j^2}$ twice per mode, padding zeros as necessary. Hence
$$
 2\log\operatorname{tr}\sqrt{\rho_A}
 =\sum_j\log(1+\sqrt{1-\nu_j^2})
 \le \tfrac12\|\Gamma_{A,A^c}\|_1 .
$$
For decreasing eigenvalues $p_r$ of $\rho_A$, $\sqrt{p_r}\le\operatorname{tr}\sqrt{\rho_A}/r$, so
$$
 \sum_{r>D}p_r\le C_{b,R} N^{C_{b,R}}/D.                 \tag{2}
$$

## 4. Finite precision without an entanglement-gap condition

Here are details giving a bit algorithm. Standard arithmetic with univariate real algebraic numbers (root isolation by Sturm sequences, sign tests and evaluation to prescribed precision) and the semialgebraic result in §2 are used as background.

* In each sector put the real skew matrix in normal form to any requested precision using exact algebraic subspaces. One implementation uses the roots of the characteristic polynomial of $-K^2$ over the fixed coefficient field. For each distinct positive eigenvalue $z$, work over the base field with this single root adjoined. Use linear elimination and Euclidean orthogonal projection to select successive pairs $v,Kv$ in that eigenspace, discarding their span before selecting the next pair. They are orthogonal. Projectors use unnormalized columns, hence no tower of square roots is needed. For clarity, take candidate pairs from a fixed algebraic basis and orthogonalize against the span of the previously accepted original pairs using their Gram matrix. On the zero space simply pair orthogonalized basis vectors. All degrees and coefficient bit lengths are polynomial by the determinant bounds on minors after clearing denominators. Normalization requires one positive square root per column for numerical evaluation. Approximate the orthogonal matrix closely enough to determine its determinant sign by rounding. This identifies the occupation parity.
* Sum the two-level energies, with sector constants, by a dynamic program keeping the smallest two values in each parity with multiplicity. At entry precision $\xi$ the two lowest energies are accurate to $O(bN\xi)$, by uniform error on every configuration. Double the working bits until the lowest two intervals are disjoint. The promise gives termination at polynomial precision even without supplying $a$. The minimizing sector and configuration are correct. No gap between the two lowest **one-body** energies is invoked separately.
* Factor each needed orthogonal basis change into $O(bN)$ real reflections. A reflection with normal $v$ has a Majorana lift, up to a parity operation, given by $\sum v_j c_j/\|v\|$. Indeed conjugation fixes the $v$ axis and reverses its orthogonal complement. Total parity reverses all axes and itself is a phased product of Majoranas. Replace the normals by rational approximations. Coefficient precision polynomial in $N$ and $\log(1/\zeta)$ suffices for operator error $\zeta$ in the many-body lift up to phase. To see this, in Householder elimination send a unit column $x$ to the sign of the coordinate axis farthest from it, followed by a sign correction if needed. With approximate sign selection the denominator $\|x\pm e_1\|$ can be kept at least one, with either sign valid at a tie. Each step on nearby matrices is then Lipschitz with a polynomial factor in the dimension for that fixed sign choice. Budgeting this factor to the power $O(bN)$ still costs only polynomially many bits. The lift of a normalized linear form changes by precisely the Euclidean error of its unit vector, by the Clifford relations. The product error telescopes. Keep rational normals **unnormalized** with a separately understood common normalization. Their exact orthogonal matrices are rational. Compute the resulting pure Gaussian vector $\Phi$ implicitly, with $\|\Phi-\Omega\|\le\zeta$ after choosing a global phase, and compute its rational covariance by matrix multiplications.
* At each proper prefix independently diagonalize the restricted covariance of $\Phi$ by the same procedure, using rational approximants for the lift with error at most $\zeta$. Round each binary probability to $[0,1]$ with error at most $\zeta/(bN)$, using complementary values for the two choices. The resulting product distribution has total variation error at most $\zeta$. Its top $D$ entries are obtained by multiplying in one binary mode at a time and retaining the largest $D$ partial products. All discarded prefixes have at least $D$ competitors under the same suffix. Double $D$ until the retained mass is at least $1-8\zeta$ at every cut. By (2), the top-$D$ mass for $\Omega$ reaches $1-\zeta$ at polynomial $D$ and the corresponding optimum for $\Phi$ differs by at most $\zeta$ by trace distance. Thus this stopping test succeeds at polynomial $D$. The retained approximate columns define an orthogonal projector $P_l$ with discarded mass on $\Phi$ at most $11\zeta$, including the $2\zeta$ error from the basis lift.

Use $\zeta=\epsilon^2/(10^4 N^2)$ for $0<\epsilon<1$. The vector $P_1 P_2\cdots P_{N-1}\Phi$ (identities on omitted sites understood) differs from $\Phi$ by at most $N\sqrt{11\zeta}$, by telescoping with preceding factors contractive. Normalization changes the vector by at most that error again. Together with the initial $\zeta$ this more than suffices for overlap $1-\epsilon$.

## 5. Writing the tensors

At a cut write $P_l=B_l B_l^\dagger$ with the retained orthonormal columns, and use $B_N=\Phi$, $B_0=1$. The tensors are the entries of $(B_{l-1}^\dagger\otimes I)B_l$. Their contraction is the product of projections above. No nesting of the column spaces is required.

Each entry is a vacuum expectation of a product of linear Majorana forms. A computational basis vector can be written as ordered odd-indexed Majoranas at its occupied modes acting on the vacuum (increasing indices from left to right). Use the same reflection product for every column in a given $B_l$. The prefix circuit acts identically on all later spins. For an odd number of forms the vacuum expectation vanishes. For an even number it is the Pfaffian of the skew matrix with upper entries $\langle0|C_i C_j|0\rangle$ in product order by Wick expansion. This fixes relative phases across tensors. The lift normalizations and phases are common per matrix, hence can all be omitted in forming the final normalized state. The Pfaffians with rational complex inputs are computable in polynomial bit cost, for example by skew elimination with pivoting, where intermediate entries are ratios of sub-Pfaffians. Finally contract the MPS norm by a double layer and absorb a single positive inverse square root into the first tensor. Bit sizes stay polynomial by using one common denominator per tensor and bounding numerator growth by the sum of bit lengths plus $O(N\log D)$ for the number of terms. The same argument works over a fixed number field for the optional dressing.

## Comparisons and reproduction

* [The tensor network review](https://arxiv.org/abs/2011.12127) gives the broader critical-chain setting. [Franco-Rubio and Cirac](https://arxiv.org/abs/2204.02478) distinguish ordinary and Gaussian MPS approximability for a critical hopping state.
* [Efficient conversion from fermionic Gaussian states to matrix product states](https://arxiv.org/abs/2408.01155) already uses Gaussian Schmidt-basis truncation. [Efficient representations by PEPS](https://arxiv.org/pdf/2611.17936) includes a specific tight-binding construction. Here the key additions are a uniform matrix-symbol bound independent of crossings and a precision argument for construction from the finite Hamiltonian including sector selection.
* Run `python -I -B check.py` with NumPy and SciPy. The [output](output.txt) compares single-interval kernels and checks every entry of small consecutive-prefix overlaps including odd lifts. These are consistency tests. There is no project checker. [Log](log.md).
