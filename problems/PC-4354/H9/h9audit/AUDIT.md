# Independent full-Gram audit of the projected H9 energies

The [full-matrix calculation](full.txt) and [saved-orbital comparison](checkpoint.txt) passed for all 12 cases. I found no material gap in the energy or phase certificate. For the exact real orbitals encoded by the original binary64 files, the signs of $e_C-e_S$ are positive at steps 12 and 15 and negative at steps 16 and 60. Each absolute difference exceeds $0.000058$. At each of these checkpoints $e_D$ exceeds the larger of $e_S,e_C$ by more than $0.49$.

At the final checkpoint, rotating the leading Schmidt component of $C$ leaves the entire physical one-body density matrix fixed. For $x=1-\cos\theta$, the unique crossing with $S$ is in **$(0.504703,0.504706)$ for the stored binary64 states**. At $x=1$ the gap exceeds $0.000527$. For the separately defined, corrected dyadic states of the first certificate the crossing is in $[504704535662510797857652,504704535662510797857653)\times10^{-24}$. The high precision here describes evaluation of those particular states. It does not measure their variational accuracy.

The [standard-library check](exact.py) reads the 12 integer arrays in [the frozen set](../h9gaussian/cert/) and recomputes the energies without diagonalizing or approximating a Gram matrix. Run from this directory with

~~~console
python -IB exact.py
~~~

No NumPy or code from the optimization and first certificate is imported. The smaller display lines with decimal points are for orientation. A line of the form $[q,q+1)\,10^{-24}$ gives outward endpoints checked by rational inequalities. The SHA-256 digests are over the decompressed NPY members. The code computes all projected norms and the relative-phase slope by exact integer or rational operations. Only the vertical hopping constants need interval arithmetic. This is a check of the fixed trial states, including the exact change of columns at $C_{60}$. It gives no error estimate for optimization, convergence to the ground state, or floating-point measurements of the other observables.

## 1. Spin and row conventions

Use the [methods note](../h9gaussian/METHODS.md) and the [precise state definitions](../h9gaussian/CERTIFICATE.md). Take $a_i=c_{i\uparrow}$ and $b_i=c_{i\downarrow}^{\dagger}$. At a fixed physical population $m=112$ per spin and volume $V=256$, the Hamiltonian in the $V$-particle determinant is, after extracting $N_a=m$,

$$
 H=d\Gamma(T\oplus(-T))+8m-8\sum_s n_{as}n_{bs}.
$$

Here $T$ is minus the nearest-neighbor adjacency. The trace of $T$ vanishes and $\sum_s n_{as}=m$ on this sector.

Use the unscaled integer columns throughout. A common column scaling multiplies all norm and energy polynomials by the same constant. In particular, projecting a vector onto a span is insensitive to the scale of the spanning columns. The row transform retains $N=32$ coordinates, ordered by parity then by $x$, in each of $B=8$ row modes. Cosine and sine copies must agree, leaving multiplicities $1,2,2,2,1$ at $k=0,1,2,3,4$ respectively. The adjacency in the row direction is the parity interchange times $c_k=2\cos(2\pi k/16)$. This follows by adding the two translated sine or cosine functions. At the terminal mode the neighbors have opposite values. Equal copies average their two squared amplitudes to $1/B$. The endpoints have squared amplitude $1/B$ on each row of the specified parity as well. This averaging applies separately to each entry of an onsite two-spinor block, before taking its determinant.

## 2. Integer evaluation in one block

Write $W=(A^T,B_1^T)^T$ for the actual occupied columns in one mode, where $B_1$ denotes its lower half. Define

$$
 D_z=\operatorname{diag}(zI,I),\quad M=W^TD_z W,\quad
 Z=\gamma\det M,\quad Y=\gamma W\operatorname{adj}(M)W^T.
$$

The factor $\gamma$ is positive and independent of $z$. It equals one except at the corrected final state. The full norm polynomial for the block is $Z$. Normalized contractions are $D_zY/Z$, with index convention $\langle d_\beta^\dagger d_\alpha\rangle_z$. The determinant overlap follows by multilinearity in the columns. Replacing one ket orbital in this overlap gives the cofactor matrix, and replacing two gives the corresponding minors. Equivalently, at $z>0$ rotate the occupied ket orbitals by $M^{-1}$ to make the two sets dual and expand the determinant. The ordered onsite contraction of $n_a n_b$ then equals the determinant of the onsite $2\times2$ transition block.

Only certain linear functions of $Y$ are needed. The first four slots in the code store the two horizontal contractions and the two vertical parity-interchange contractions before $c_k$ is inserted, all with negative hopping sign. For each spinor half, sum $-2Y_{i,j}$ over horizontal bonds to the right and $-2Y_{i,i+16}$ over the sixteen sites on the first row for the vertical contraction. Denote these by $h_a,v_a,h_b,v_b$. The kinetic numerators are $z h_a-h_b$ and $z v_a-v_b$. For each retained site store the onsite triple $R_s=(Y_{as,as},Y_{bs,bs},Y_{as,bs})$. Symmetry gives $Y_{bs,as}=Y_{as,bs}$.

At positive integer $z$, every matrix being inverted is positive definite. The code checks the leading minors in symmetric fraction-free elimination. At step $i$ numbering from zero, let $p_i$ be the pivot and $p_{-1}=1$. Updating the trailing upper triangle by

$$
 U_{rs}\gets (p_i U_{rs}-U_{ir}U_{is})/p_{i-1},\qquad s\ge r>i
$$

forms the next bordered minors by the determinant identity for a Schur complement. Thus $p_{N-1}=\det M$. If the same row operations were applied to the identity, the transformed right hand side would be lower triangular with diagonal $p_{i-1}$. Indeed the diagonal factors telescope. To solve for the symmetric adjugate, back substitute in decreasing row order for columns $j\ge i$, taking $j=i$ last. In these positions the right hand side is exactly $\det M\,p_{i-1}\delta_{ij}$. Copy the remaining entries by symmetry. All divisions have zero remainder. As a check the code multiplies the resulting adjugate by the original matrix for two additional tests in every block.

## 3. Orthogonalization at the last coexisting checkpoint

This step avoids any small-overlap approximation. Use the split $J,K$ in the [first certificate](../h9gaussian/CERTIFICATE.md) in each mode. Let

$$
 G_a=A_J^T A_J,\quad G_b=B_{1K}^T B_{1K},\quad
 d_a=\det G_a,\quad d_b=\det G_b,\quad g=d_a d_b,\quad j=|J|.
$$

Write $P_a,P_b$ for the orthogonal projectors onto these two selected spans. In a formula on the full row space, extend each by zero on the other half. With columns ordered by $J,K$, the actual corrected columns are

$$
 W'=\begin{pmatrix}
 A_J&(I-P_a)A_K\\
 (I-P_b)B_{1J}&B_{1K}
 \end{pmatrix}.
$$

The two column groups are mutually orthogonal even with the $D_z$ insertion. Let $M_J,M_K$ be their two Gram blocks with that insertion. To calculate them using integer data, take the auxiliary column arrays

$$
 L=\begin{pmatrix} A_J&0\\ B_{1J}&B_{1K}\end{pmatrix},
 \qquad
 R=\begin{pmatrix} A_J&A_K\\ 0&B_{1K}\end{pmatrix}.
$$

A simultaneous permutation of columns is immaterial. For $X=L,R$ set $Z_X=\det(X^TD_zX)$, $Y_X=X\operatorname{adj}(X^TD_zX)X^T$. Subtracting the projection onto the pure columns is a triangular column transformation of determinant one. The weighted span resolvents $X(X^TD_zX)^{-1}X^T$ are invariant under such transformations. The resulting Gram matrices split, with pure blocks $G_b$ on the left and $zG_a$ on the right. Hence

$$
 Z_L=d_b\det M_J,\qquad Z_R=z^j d_a\det M_K,
$$

$$
 W'(W'^T D_zW')^{-1}W'^T
   =Y_L/Z_L+Y_R/Z_R-P_b-P_a/z.
$$

The code uses $\gamma=g^2$, so that $Z=g Z_L Z_R/z^j$ and $Y$ is $Z$ times the last expression. The projector numerators $d_a P_a,d_b P_b$ come from integer adjugates. Multiplying by $g$ clears their denominators. After cancellation the remaining denominator is a power of $z$. Since these are polynomials by their definitions, only nonnegative powers remain. Divisibility is also checked at each integer node.

## 4. Polynomial reconstruction and physical observables

For each mode, $Z$ has degree at most 32 and the entries of $Y$ degree at most 31. Define a symmetric pairing of the lists $R$ of onsite triples,

$$
 [R,S]=\sum_s (R_{s,1} S_{s,2}+R_{s,2} S_{s,1}-2R_{s,3} S_{s,3}),
 \qquad U_R=[R,R]/(2Z).
$$

The polynomial $U_R$ has degree at most 30. To see this, expand the determinant of the two rows of $Y$ at a site by Cauchy–Binet. Each size-two minor of $\operatorname{adj}(M)$ is $\det M$ times a signed complementary minor of $M$ by Jacobi's identity. Dividing by $Z$ thus leaves a degree-30 polynomial times the constant $\gamma$. This argument uses the actual matrix $M$, including the rational corrected columns.

The code evaluates $Z$, the two kinetic polynomials, $R$, and $U_R$ at $z=1,\ldots,34$. The degree checks leave one or more redundant nodes. Newton interpolation uses $\Delta^i f(1)/i!$ times $\prod_{k=1}^i(z-k)$. It checks all required divisions directly. The same differences extend $R$ to 63 nodes. Each mixed product $[R_k,R_\ell]$ has degree at most 62 and is recovered at those nodes. For a fully spin-separated mode with $j$ pure $a$ columns the pure-$a$ entries of $Y$ scale as $z^{j-1}$ and the pure-$b$ entries as $z^j$. The norm scales as $z^j$ and the mixed entries vanish. This shortcut is checked against a separate inversion at $z=37$.

Let $r_k$ be the five multiplicities above and put $P=\prod_k Z_k^{r_k}$. All divisions by one or two mode factors in the next expressions are omissions in a product. For $H_k=(zh_{ak}-h_{bk})+c_k(zv_{ak}-v_{bk})$, set

$$
 \mathcal K=\sum_k r_k H_k P/Z_k,\qquad
 \mathcal C=\sum_k r_k^2 U_{R_k} P/Z_k
   +\sum_{\ell<k}r_\ell r_k [R_\ell,R_k]P/(Z_\ell Z_k).
$$

The repeated-mode coefficient is $r_k^2$ because the site block is first summed over modes and then its determinant is taken. In more detail, in the onsite transition at a given parity the unweighted triples are $\sum_k r_k R_k/(B Z_k)$. Multiplication of the first row by $z$ contributes one fugacity factor. The two powers of $1/B$ in the determinant are reduced to one by summing over all $B$ copies of each retained site. The resulting norm-weighted onsite sum is $z\mathcal C/B$. In contrast, the trace of the kinetic part is already a sum in the orthogonal mode basis.

All monomial coefficients below degree 113 are retained in products, with the higher ones discarded only where no further operation can lower their degrees. Let $P_m=[z^m]P>0$. The energy per site is

$$
 e=\frac{[z^m]\mathcal K+8mP_m-(8/B)[z^{m-1}]\mathcal C}{V P_m}.
$$

Positive block scales cancel exactly. The only irrational coefficients are
$c_1=\sqrt{2+\sqrt2}, c_2=\sqrt2,c_3=\sqrt{2-\sqrt2}$. The code brackets $\sqrt2$ by successive integers scaled by $2^{-192}$, applies the two outer square roots with the correct monotonicities, and rounds the outer endpoints outwards by integer square roots. The sign of each kinetic coefficient is taken into account. The final width must be below $10^{-50}$.

## 5. Relative phase of the leading Schmidt component

In the corrected state, let $F$ have columns $(A_J,0)$ and $(0,B_{1K})$ in the two halves in each mode. Projection to $N_a=m$ retains its determinant since the total selected count is $m$. Every other nonzero projected term involves an equal positive number of replacements in each species. The replacement orbitals are orthogonal to the selected span in that species. Thus each such term is orthogonal to the selected determinant in both factors of the fixed-count product Hilbert space. This suffices for a Schmidt split without any orthogonality assumption among the replacement orbitals. Changing the relative phase cannot change a one-body expectation. Spin-preserving terms act on just one factor, and spin-flipping terms leave the fixed-count sector.

Set $\mathcal G=\prod_k g_k^{r_k}$. The selected norm squared is $\mathcal G$, and the corrected projected norm squared is $P_m/\mathcal G^2$. Thus
$p=\mathcal G^3/P_m$. The check $p>0.97$ proves it is the unique largest weight.

In each mode the transition from the selected bra to the corrected ket is computed without number projection since the bra already selects the sector. Its one-body matrix is $W'(F^TW')^{-1}F^T$, with $F^TW'=\operatorname{diag}(G_a,G_b)$. Relative to the selected determinant the diagonal blocks agree. The off-diagonal blocks have site diagonals

$$
 X_k=\operatorname{diag}\big((I-P_a) A_K G_b^{-1} B_{1K}^T\big),
 \quad
 Y_k^\star=\operatorname{diag}\big((I-P_b) B_{1J} G_a^{-1} A_J^T\big).
$$

Here the projectors act on just the indicated species. The code evaluates $g_k X_k,g_k Y_k^\star$ exactly using adjugates. Let $x_s=\mathcal G\sum_k r_k X_{ks}$ and $y_s=\mathcal G\sum_k r_k Y^\star_{ks}$. The onsite determinant in the transition loses $x_s y_s/(B\mathcal G)^2$ compared with the selected determinant. Its coefficient in the energy is $-8$. Changing the relative phase from $0$ to $\theta$ changes the interference of the two real components by a factor $\cos\theta-1$. Consequently the exact slope of the energy per site with respect to $1-\cos\theta$ is

$$
 d=-\frac{16\mathcal G}{N B^2 P_m}\sum_s x_s y_s.
$$

The sign tests enclose $(e_S-e_C)/d$ by division of endpoint rationals. The change is evaluated on the mathematically corrected trial state after the optimization has ended.

## 6. From the certified arrays to the saved binary64 orbitals

There is a separate estimate for the 12 states defined by the exact real values of [the stored orbital arrays](../h9gaussian/main/), before the extra dyadic rounding and the small change at $C_{60}$. It uses both calculations in this directory. To verify the transfer with freshly generated data, use

~~~console
python -IB exact.py > replay.txt
python -B checkpoint.py replay.txt
~~~

The second command imports only the local integer helpers and the Python standard library. Its argument specifies the first command's output. This log is an interface for the outward integer endpoints. Reading a log alone does not reprove them. The comparison concerns the files as exact data. No assumption about rounding during the optimizer is required, and the argument does not certify an exact-arithmetic gradient trajectory.

Write $W$ for a stored orbital matrix interpreted as exact binary rationals, $Q$ for the integer freeze divided by $2^{53}$ before the optional orthogonalization, and $Q'$ for the actual candidate after that change. We can compare the blocks before the common orthogonal row transform. The [comparison script](checkpoint.py) reconstructs all entries as integers over a common power of two and checks

$$
 \|WW^T-QQ^T\|_F,\quad
 \|W^TW-I\|_F,\quad
 \|Q^TQ-I\|_F < h,\qquad h=10^{-13}.
$$

All matrices have full column rank by the Gram bounds. For the orthogonal projector $\Pi_X$ onto the columns of a full-rank matrix, $\|\Pi_X-XX^T\|_F=\|I-X^TX\|_F$ follows from the singular value decomposition. Thus $\|\Pi_W-\Pi_Q\|_F<3h$.

At $C_{60}$ the additional test on the uncorrected dyadic columns is
$\|A_J^T A_K\|_F^2+\|B_{1K}^T B_{1J}\|_F^2<h^2$. The two selected Grams are bounded below by $(3/5-\epsilon)I$, where $\epsilon=2^{-45}$ follows from the row bound tested by the script. The projection formula therefore gives $\|Q-Q'\|_F<h/\sqrt{3/5-\epsilon}$. Full rank of $Q'$ follows also from its two orthogonal groups with the selected components unchanged. The trace identity for equal-rank projectors gives

$$
 \|\Pi_Q-\Pi_{Q'}\|_F
 =\sqrt2\|(I-\Pi_{Q'}) Q(Q^TQ)^{-1/2}\|_F
 \le \sqrt{\frac{2}{1-\epsilon}}\|Q-Q'\|_F<2h .
$$

For two normalized Slater determinants the absolute overlap is the product of the cosines $c_i$ of their principal angles. Indeed, in orthonormal column coordinates these are the singular values of the overlap matrix. After choosing the overall sign, their distance squared is $2(1-\prod_i c_i)\le 2\sum_i(1-c_i^2)=\|\Pi_1-\Pi_2\|_F^2$. We may choose signs relative to the normalized determinant of $Q$ for both comparisons.

We also need a lower bound on the norm remaining after number projection of that determinant. For this auxiliary bound only, use $p_i=\|A_i\|^2$, $r_i=\|B_{1i}\|^2$ for columns of $Q$. Integer multiplication gives $[z^m]\prod_i (zp_i+r_i)>1/20$. On the unit circle the difference between $Q^TD_z Q$ and that diagonal approximation has norm at most $\epsilon$, by the summed absolute off-diagonal entries. The two norms are at most $1+\epsilon$. Telescoping their top exterior powers bounds the determinant error by $V\epsilon(1+\epsilon)^{V-1}$, and Fourier coefficient extraction preserves this bound. Dividing by $\det(Q^TQ)\le(1+\epsilon)^V$ gives a projected squared norm above $1/25$.

For nonzero projected vectors $u,v$,
$\|u/\|u\|-v/\|v\|\|\le 2\|u-v\|/\|u\|$. Use the projected $Q$ as $u$ twice. Both comparison vectors are nonzero by the previous distances. After normalization, the saved and certified states thus have distance below $10(3h+2h)=\delta=5\cdot10^{-12}$. On the fixed sector $\|H\|/V\le (4\cdot224+8\cdot112)/256=7$. Each energy per site moves by less than $14\delta<8\cdot10^{-11}$.

### Phase stability in the saved state

Let $\rho,\rho'$ be the reduced density matrices for the up species of the certified and saved projected states. Their operator norm difference is at most $2\delta$, by testing any one-dimensional projector. The top eigenvalue $p>0.97$ of $\rho$ is simple. Its other eigenvalues are at most $1-p$. By the variational characterization the largest eigenvalue of $\rho'$ is at least $p-2\delta$ and is simple too. Write $P,P'$ for the leading rank-one projectors. Project the eigenvector equation for the leading unit vector of $\rho'$ onto the orthogonal complement of $P$. Inverting there gives

$$
 \|P-P'\|\le\frac{2\delta}{2p-1-2\delta}<3\delta ,
$$

since the rank-one projector distance equals the sine of the angle. The phase operation on the first species is $I+(e^{i\theta}-1)P$ or the corresponding unitary with $P'$. Acting on the two states increases their distance to at most $\delta+2(3\delta)=7\delta$. This transfers the entire energy curve relative to the saved stripe with a uniform error below $14\cdot7\delta+8\cdot10^{-11}<6\cdot10^{-10}$. The saved state has real coefficients and a simple real leading Schmidt vector. Its changed energy is still affine in $1-\cos\theta$ and its full physical one-body matrix is still exactly unchanged, by the same Schmidt orthogonality argument. The endpoint tests with that error bound locate its unique crossing as a function of $1-\cos\theta$.

## 7. Review of the first certificate

The separate proof in [CERTIFICATE.md](../h9gaussian/CERTIFICATE.md) uses smaller integers. I checked the following details in addition to the full-matrix recalculation.

* With $\|W'-W\|<2\epsilon$, the unweighted outer factors have norms at most $1+3\epsilon$. The triangle inequality for the two Gram differences on $|z|=1$ gives less than $6\epsilon$ including the off-diagonal part of the original Gram. The complementary-minor identity is the transpose of the complementary exterior power up to signed basis permutations. Transposition preserves the Euclidean operator norm also for complex matrices. The bound $(1+10\epsilon)^{260}<1+10^{-9}$ leaves slack in both the $7V\epsilon$ minor bound and $20V\epsilon$ total allowance. No inverse estimate on the circle is needed.
* For the diagonal recurrence the two-site cross coefficient comes from $(a_i b_j-a_j b_i)^2$. The single factor $z$ and the division by $B$ in the interaction are essential. The sign of the hole kinetic energy is reversed. The original recurrence and the independent folded calculation agree on these conventions.
* A fixed-point update floors signed integers only after combining the terms. The error in the inner square root for the vertical coefficient is below $u=2^{-106}$. For either nontrivial outer square root both radicands exceed $0.58$, so the input perturbation changes the result by less than $u$, followed by less than $u$ of floor error. The looser $3u$ bound suffices. The largest quoted accumulation bound is $2V[8\cdot2V(4V+1)+1]u<3\cdot10^{-23}$ at $V=256$, leaving ample margin in the $10^{-19}$ allowance.
* The leading split needs orthogonality across the two selected spans separately in the two species. Purely identifying large column norms would not establish the vanishing of one-body cross terms. The correction in that certificate supplies the required orthogonality. In the exact transition determinant the off-diagonal product is subtracted. Combined with the negative particle-hole interaction this gives the negative sign in the slope formula of Section 5.

These checks concern finite-state matrix elements. The orbital angles in a floating-point optimizer and claims comparing unrestricted low-energy phases are outside the resulting arithmetic bounds.
