# PC-1375 · Full-chain support is necessary even for arbitrary invariant completions

**Result and scope.** I give a connected open nearest-neighbor qubit model with a simple, exactly nonthermal rainbow eigenstate at the middle energy density. For every proper invariant subspace $S$ containing this vector, the support intersection in the question strictly contains $S$ even at range $L-1$. Thus the required interval length is exactly $L$, with **no bound on the rank of the completion**. The assertion holds simultaneously for all even sizes at generic bounded couplings specified below. Thermalization of the background eigenstates is not proved. I claim the reconstruction theorem, leaving any demand for a rigorous ETH background open.

The Bell construction is inspired by [Langlett et al.](https://arxiv.org/abs/2107.03416). For their different spin model [#3197](https://github.com/OpenRSI-Foundation/physics-commons/issues/3197) excludes ranges through half the system, and [#5206](https://github.com/OpenRSI-Foundation/physics-commons/issues/5206) obtains a near-full lower bound at polynomial rank. Here the endpoint generates a Krylov space whose two longest proper interval supports are already full. This mechanism permits a single connected chain, with a nondegenerate distinguished eigenvalue. See also [the parent-Hamiltonian question](https://arxiv.org/abs/2011.09486).

## 1. Model

Let $L=2N$, $C=Z+X$ in Pauli units. On a half ordered from the middle toward the exterior put
$$
 A_N=\sum_{j=1}^N a_j Z_j+\sum_{j=1}^{N-1}b_j C_jC_{j+1}.
$$
Use the same order on the reflected half. In these tensor coordinates take
$$
 H=A_N\otimes I-I\otimes A_N^T+c\,Q,\qquad
 Q=I-|\Phi\rangle\langle\Phi|,\quad
 \Phi=(|00\rangle+|11\rangle)/\sqrt2
$$
where $Q$ acts on the two middle qubits only. The physical order runs from the exterior of the first half to its center and back out on the other half. One choice is any sequence $a_j,b_j,c$ in $(1,2)$ algebraically independent over the rationals. Equivalently the conclusions hold almost surely for independent uniform choices in that interval, with the same sequence used for every size. All couplings remain bounded above and away from zero. The polynomial existence argument below also gives a rational search for each finite $L$.

The product $B$ of $\Phi$ on mirror pairs is the vectorized normalized identity, so $HB=0$. Its middle $Q$ expectation is zero instead of $3/4$. The normalized trace of $H^2$ is $O(N)$ by Pauli orthogonality and locality. The window $|E|\le N^{3/4}$ therefore contains a fraction tending to one of all levels counted with multiplicity, so the microcanonical expectation of $Q$ tends to $3/4$. This proves local nonthermality without a chaoticity assumption.

## 2. Spectral lemma on a half

For generic parameters, $A_N$ has simple eigenvalues, all ordered nonzero energy gaps distinct, and in its eigenbasis $C_N$ has every off-diagonal element nonzero and pairwise distinct diagonal entries. For use in the polynomial argument, existence of one choice at each size suffices.

Start with a nonzero field on one spin. Given a good half, append a spin with Hamiltonian
$$
 A\otimes I+a I\otimes Z+t C_{\rm end}\otimes C .
$$
Choose $a$ outside a finite exceptional set, so the product levels $E_i+as$ are simple, $s=\pm1$, and equality of ordered gaps requires equality of both the old gap and the signed spin difference. Let $B_{ij}$ denote the old endpoint matrix. The first derivative of a level in $t$ is $sB_{ii}$. Among nonzero gaps the remaining coincidences are copies of an old nonzero gap on the two spin branches, or pure spin flips over different old levels. Both split to first order by the distinct diagonal hypothesis.

The new endpoint has diagonal
$s+t\,sB_{ii}/a+O(t^2)$, giving distinct entries. The matrix element between opposite spins on the same old level starts at one. For $i\ne j$ write $D=E_i-E_j$. Between the states evolving from $(i,s),(j,v)$ the first derivative of the new endpoint entry is
$$
 B_{ij}\sum_{u=\pm1} C_{su}C_{uv}
 \left(\frac1{D+a(s-u)}+\frac1{-D+a(v-u)}\right).
$$
For $v=s$ the multiplier of $B_{ij}$ is $4as/(4a^2-D^2)$. For $v=-s$ it is $2s(1/D-1/(D+2as))$. Neither vanishes. These formulas follow from the first-order corrections to the bra and ket under a simple Hermitian perturbation. A sufficiently small nonzero $t$ proves the induction. The spectral conditions can also be expressed by nonzero polynomial tests, clearing denominators in spectral projectors and symmetrizing over the simple roots. Below we use only explicit rank minors, avoiding any need to control the size of the splitting.

## 3. Why every proper interval misses a constraint

Let $K_R(S)$ denote the intersection in the question. It contains $S$. Suppose $K_{L-1}(S)=S$. Every proper interval omits at least one of the two ends. For the rainbow vector alone the outermost Bell pair therefore contributes a free external qubit on any such interval containing one end. Replacing it by an arbitrary two-qubit vector preserves every required support, since the reduced support on $B$ lies inside the reduced support on $S$. In particular $v=(C_N\otimes I)B$ belongs to $S$. By invariance so do $H^k v$, $0\le k<4^N$.

I claim that the span of these latter vectors has full reduced support on **each** interval of length $L-1$. To prove the claim first turn off $c$ and choose the half from Section 2. Under vectorization $H$ then acts by commutation with $A_N$. Every off-diagonal eigenmatrix $|i\rangle\langle j|$ belongs to the span by polynomial interpolation in the gap, since its coefficient in $v$ is nonzero. The orthogonal complement of the span thus consists only of diagonal eigenmatrices. If the support after tracing out one end were deficient, that complement would contain a nonzero vector with its entire two-dimensional free end factor. In matrix terms some nonzero diagonal matrix $M$ in the complement would remain diagonal upon multiplication by **every** end operator, on the left or right according to which end was traced out. A nonzero diagonal entry would force the corresponding eigenvector to span a line invariant under the full single-qubit algebra at that end. This is impossible, for example by anticommutation of $X$ and $Z$.

For each end the rank test consists of flattening the vectors $H^k v$ against the two end basis states and stacking the resulting rows. After removing a common normalization, entries are polynomials with rational coefficients in the parameters. The nonzero maximal minors just exhibited stay nonzero for algebraically independent parameters, in particular with $c$ of order one. This proves the claim. Full support descends to every smaller interval by partial trace. Our supposition therefore forces $S$ to be the full space. By monotonicity in $R$ this excludes all $R<L$ for every proper invariant $S$. At $R=L$ equality is automatic.

## 4. Simplicity and finite checks

At $c=0$ the zero subspace consists of matrices commuting with $A_N$ if its spectrum is simple. Compression of the positive operator $Q$ to it has a one-dimensional kernel. Indeed $Q M=0$ in vector notation means $M$ is identity on the innermost qubit tensored with a matrix on the rest. In $[A_N,M]=0$, comparing the $C_1$ coefficient and the identity coefficient then forces commutation with $C_2$ and with the remaining Hamiltonian. Commuting with both also gives commutation with $[Z_2,C_2]$ since $a_2\ne0$. The two axes generate the full algebra, hence the second factor is identity as well. Iterate toward the exterior. For this argument choose the half couplings in the spectral lemma nonzero. First-order splitting under small positive $c$ thus leaves only the exact zero vector $B$ up to scale. A nonzero rank-$(4^N-1)$ minor of $H$ transfers simplicity to the stated parameters. This last argument is separate from the support proof.

Run `python -IB check.py` with NumPy. It uses different concrete integer examples, verifies that the rainbow vector is killed, and checks both support ranks and simplicity by elimination modulo a prime. A full minor modulo the prime is a nonzero integer minor. This is a finite illustration of the polynomial tests. No numerical ETH assumption is used.
