# The full two-particle density matrix

The energy test extends beyond plane waves and bounded-range pair functions. Index the $2V$ spin orbitals by $i$. On unordered pairs $i<j$ take the Gram matrix $\Gamma$ of $c_i c_j\psi$ (or its density-matrix average). The trace is $N(N-1)/2$. Set
$$
 B_F=V^{-1/2}\sum_{i<j} F_{ij} c_i c_j,\qquad
 \sum_{i<j}|F_{ij}|^2=1,\qquad F_{ji}=-F_{ij},\quad F_{ii}=0.
$$
Then $\max_F \langle B_F^\dagger B_F\rangle=\lambda_{\max}(\Gamma)/V$. Neither spatial localization nor a symmetry of the maximizing orbital is required beyond fermionic antisymmetry.

The results of [RESPONSE](RESPONSE.md) hold for $B=B_F$ uniformly in $F$ with the following substitutions.
* Use $1/V$ in place of $1/(2V)$ for the commutator and $1/(2V)$ in place of $1/(4V)$ in (7) and (8).
* Use $C_\nu^{\rm all}=12+|4-\nu|$ and $D_\nu^{\rm all}=128 z^2 M^4$, where $z=82$, $M=8(10+|4-\nu|)^2$. In (10) use $C_\mu^{\rm all}/(8p)$ without the final numerical comparison.

Thus a corner at $\rho$ forces **$\lambda_{\max}(\Gamma)=O(L)$**, versus the volume scale $L^2$ for macroscopic pair order. Any positive subsequential limit $p$ of $\lambda_{\max}(\Gamma)/V$ forces a unique slope and the pointwise quadratic bound, including when the maximizing pair orbitals vary arbitrarily with size. In particular a divergence of the tangent quotient on one side is enough to exclude all macroscopic pair eigenvalues. The spectral estimate (6) also holds for arbitrary pair orbitals. The last section extends [the linked spectral windows](TOWERS.md) to the same class of orbitals.

## Norm and first commutator

By antisymmetry one may sum over all ordered indices with a factor $1/2$. The CAR give $\|\sum_j F_{ij}c_j\|\le\|F_{i,\cdot}\|_2$, hence $\|B_F\|\le\sqrt{2V}\sqrt{2}/(2\sqrt V)=1$. Expanding the CAR gives
$$
 V[B_F,B_F^\dagger]=1-\sum_{i,k}(F^\dagger F)_{ik}c_i^\dagger c_k .
$$
The positive coefficient matrix has trace 2, so the number term has spectrum in $[0,2]$.

## A uniform bound on the second commutator

Let $X=(B_F+B_F^\dagger)/2$ and use the $4V$ Majoranas $\gamma_{i1}=c_i+c_i^\dagger$, $\gamma_{i2}=-i(c_i-c_i^\dagger)$. They anticommute for distinct indices and square to one. Under $e^{-itX}(\cdot)e^{itX}$ their column rotates by $e^{tR}$ with $R$ real skew-symmetric. Indeed differentiating $c_i$ gives a linear combination of creators with coefficients of magnitude $|F_{ij}|/(2\sqrt V)$ by the CAR. Passing from the doubled column $(c,c^\dagger)$ to Majoranas is unitary up to a common scalar, so
$$
 \|R\|_{\rm F}^2=2\sum_{ij}|F_{ij}|^2/(4V)=1/V .
$$
Here $\|\cdot\|_{\rm F}$ denotes the Frobenius norm. We bound the second derivative of the rotated $K_\nu$ at zero, up to sign $[X,[K_\nu,X]]$.

The one-body term, including the linear recentering by $4-\nu$, has form $(i/4)\gamma^t A\gamma$ up to a constant with $\|A\|\le4+|4-\nu|$. This follows by diagonalizing the one-body matrix and using $c_i^\dagger c_i=(1+i\gamma_{i1}\gamma_{i2})/2$ in its eigenmodes. The second derivative matrix is $R^2 A-2 R A R+A R^2$. Its trace norm is bounded by $4\|A\|\|R\|_{\rm F}^2$ by the Hilbert-Schmidt inequality. For any real matrix $T$, $\|\gamma^t T\gamma\|\le\|T\|_1$ (trace norm), by a real singular value decomposition and the fact that a unit real linear combination of Majoranas has norm one.

The interaction is $2\sum_x P_x$ after recentering. Each parity is a signed product of the four local Majoranas. Write $r_a$ for the Euclidean row norms of $R$ with $a$ ranging over all Majoranas. For two distinct differentiated slots on a site, sum the ordered products $r_a r_b$ over those slots and sites. This is at most $3\sum_a r_a^2=3/V$. To handle twice-differentiated slots one must account for overlaps of the replacements with the other three factors.

For a single site the product of the four rotated Majoranas equals its fully antisymmetrized product by orthogonality. Differentiate this alternating expression. For terms with two first derivatives the same product bound holds by averaging permutations. For terms with one second derivative the result is the fully antisymmetrized product with one slot replaced by $(R^2\gamma)_a$. Moving this slot to the front in the alternating product introduces only the permutation sign. The other three, with the sign of the original parity and the move, have product $Q_a=\gamma_a P_{x(a)}$. The alternating product is
$$
 \tfrac12\big((R^2\gamma)_a Q_a-Q_a(R^2\gamma)_a\big).
$$
Indeed it vanishes for a repeated Majorana and equals the ordinary product for a distinct one. The $Q_a$ are anti-Hermitian, square to $-1$, and anticommute in distinct slots, including on the same site. Hence each of the two summed products has norm at most $\|R^2\|_1\le 1/V$ by the real singular value argument. This proves the interaction cost $2(3+1)/V$ and the stated $C_\nu^{\rm all}$.

## Uniform bound for the higher commutator

Put $c_i^{(r)}=\operatorname{ad}_{K_\nu}^r c_i$ and allow adjoints. For $0\le r\le2$ each such family consists of odd operators supported within distance 2 of its index, of norm at most $M$. Distances in this paragraph are nearest-neighbor graph distances on the torus. This follows from the incidence bound in [CONSTANTS](CONSTANTS.md), starting with a single site, with mass factors at most $2h$ and $4h$ and $h=10+|4-\nu|$. Each distance-4 ball contains at most $z=2(1+2\cdot4\cdot5)$ spin orbitals. For any such family $A_i$,
$$
 \|\sum_i u_i A_i\|\le \sqrt{2z}\,M\|u\|_2
$$
by bounding its anticommutator with its adjoint, using disjoint-support anticommutation and $2|u_i u_k|\le |u_i|^2+|u_k|^2$.

Consider two sums $\sum_{ij}T_{ij}A_i B_j$ and $\sum_{kl}S_{kl}C_k D_l$ over these families, with $\|T\|_{\rm F},\|S\|_{\rm F}\le V^{-1/2}$. Use
$$
 [AB,CD]=A\{B,C\}D-\{A,C\}BD+CA\{B,D\}-C\{A,D\}B.
$$
In each term the anticommutator forces its two indices within distance 4 and costs at most $2M^2$. At fixed such indices, the other sums are two linear combinations controlled by the corresponding row or column norms. The sum of products of these row or column norms over nearby pairs is at most $z\|T\|_{\rm F}\|S\|_{\rm F}$ by Cauchy-Schwarz. Each term therefore costs at most $4z^2 M^4/V$, giving $16z^2M^4/V$ for the commutator. For $X$ the sum of coefficient weights of such bilinears is at most one, using triangular $F$ and its adjoint. By the product rule the corresponding sums for $J=i[K_\nu,X]$ and $[K_\nu,J]$ are at most 2 and 4. This proves the stated $D_\nu^{\rm all}$.

Finally the same linear-combination bound and a sum over rows give $\|[K_\nu,Y]\|=O_\nu(1)$, where $Y=(B_F-B_F^\dagger)/(2i)$. The two-sum estimate gives $\|[J,Y]\|=O_\nu(1/V)$. These are precisely the extra bounds used in the phase-selection step.

## Linked spectral windows for arbitrary orbitals

In [TOWERS](TOWERS.md) replace the pair field by $B_F$ with arbitrary $F=F_L$ as above, keeping the total-count labels only. For a pure canonical ground vector with weight at least a fixed $p>0$, **all three statements and the transition lower bound $\sqrt p/3$ still hold**. Two distinct choices of basis are useful in the proof.

First reduce $F$ by unitary congruence. The antilinear map $A u=F\bar u$ satisfies $A^2=-FF^\dagger$ and $u^\dagger A w=-w^\dagger A u$. For a unit eigenvector $u$ of $FF^\dagger$ with eigenvalue $\sigma^2>0$, $v=Au/\sigma$ is orthogonal to $u$ and has norm one since $\|Au\|^2=-u^\dagger A^2u$. Also $Av=-\sigma u$ and the orthogonal complement of the pair is invariant. Iteration gives a unitary $U$ with $U^\dagger F\bar U$ in skew two-dimensional blocks and a possible zero block. In the orbitals $d=U^t c$,
$$
 B_F=\sum_a b_a d_{2a-1}d_{2a},\qquad
 \sum |b_a|^2=1/V,\quad \sum|b_a|\le1 .
$$
Delete terms with $|b_a|>\tau/V$ for $\tau=1000/\sqrt p$. The deleted mass is at most $(V/\tau)\sum |b_a|^2=1/\tau$. The retained operator $\widetilde B$ thus has source weight at least $\widetilde p=(999/1000)^2p$.

For fixed-order regularity, return to the **original lattice**. The retained skew matrix has upper-triangular squared norm at most one, by invariance of the full Frobenius norm. The preceding odd-operator argument works for every fixed number of commutations with $H$ and $K_\nu$. The support radius is at most the number of commutations on each individual odd factor. Replace $M,z$ by constants for that radius, using the same incidence induction and the size of the doubled-radius ball. Each derivative of the bilinear is a bounded finite sum of two-family expressions of the stated type. Its norm is bounded by the linear-combination and row bounds, and commutators between any two such derivatives are $O(1/V)$. Products and smooth functions then follow as in TOWERS.

For the **growing-order** estimate in the two-sided shift, work instead in the $d$ orbitals, counting one orbital as a site. No Hamiltonian enters this estimate. The retained mass is at most one, its incidence at most $\tau/V$, and the incidence of $\widetilde B^\dagger\widetilde B$ at most $2\tau/V$. Thus all mass estimates in that step hold with $V$ replaced there by $V/\tau$ and $p$ by $\widetilde p$. Since $\tau$ is fixed, the exponentially small leakage persists up to $c_p V$ steps. The projection argument gives transition moduli at least $(0.48/\sqrt2)\sqrt{\widetilde p}$ on every link, including all those incident to the two modified levels $j=\pm1$. The Rayleigh construction has the larger asymptotic bound $\sqrt{\widetilde p}/2$. Returning to $B_F$ costs at most $\sqrt p/1000$ per link, leaving more than $\sqrt p/3$. The actual Hamiltonian, its spectral projections and the prescribed source vector are unchanged.
