# A fast insertion can launch a pair of slow edge modes

**[PC-9441](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009441), partial result for order two and a special insertion.** There exist completely chaotic qubit gates and fixed normalized traceless Hermitian insertions for which, writing $x=x_+,y=x_-$ and $A(x),B(y)$ for the two separate purity limits,
$$
 \liminf_{m\to\infty}\frac1m
 \log\frac{P_2(m,m)}{A(m)+B(m)}
 \ \ge \log(4\cdot 0.95^8)>0.                    \tag{1}
$$
The same bound holds for $x,y=m+O(1)$ with the corresponding denominator. This includes the central ray with brickwork rounding. Since $m$ is linear in time there, the universal leading-rate assertion as phrased in the question fails. The insertion is selected for the gate, once and for all. This does not settle a generic-insertion variant.

The key distinction is between the slow mode **seen by the insertion on a single edge** and slow modes excited on **both edges together** by its first collision. [Bertini, Kos and Prosen (BKP)](https://arxiv.org/pdf/1909.07407v2), Eqs. (39)–(42), Definition 4.1 and Eq. (84), supply the rectangle, chaos condition and conjecture. See also the [review](https://arxiv.org/abs/2505.11489). The vacuum overlap in [Dowling, Kos and Modi](https://arxiv.org/abs/2304.07319) and the single-edge bounds and insertion-specific reduction in [#4567](https://github.com/OpenRSI-Foundation/physics-commons/issues/4567) motivate testing another small submatrix. I give the two-mode projection, an open set of parameters with a strict rate gap, and a proof that one can meet **all** the width conditions in that set.

## 1. Crossing and the double projection

Use the operator inner product $\operatorname{tr}(b^\dagger a)/2$ on one qubit, so the Pauli matrices $X,Y,Z$ and vacuum $o=I$ are orthonormal. With the unnormalized trace, divide each basis vector by $\sqrt2$. Use through-going wire order, so the physical gate on the Heisenberg conjugating side is $\mathrm{SWAP}\,V$, where
$$
 V=(u\otimes v)e^{-iJ Z\otimes Z},\qquad u,v\in SU(2).
$$
Thus if the Heisenberg step is $U^\dagger a U$, take $U^\dagger=\mathrm{SWAP}\,V$. This gate is dual-unitary since the partial transpose of $V$ on the second wire is $(u\otimes I)e^{-iJ Z\otimes Z}(I\otimes v^T)$, unitary. Restoring the swap converts that test to the space-time regrouping.

The folded crossing $R$ is conjugation by $V$ on operator vectors. In BKP (39), order the wires on both sides starting at the corner carrying the insertion. The $x$ rising wires have input $a,o,\ldots,o$, the $y$ transverse wires all $o$. Crossing $(i,j)$ acts on rising wire $i$ and transverse wire $j$ in increasing order along each wire. This is just straightening the two directions in the folded circuit and ordering by propagation. In particular adding a transverse wire applies $R$ to it successively against the rising wires and tracing it gives the horizontal four-copy channel on the rising marginal. Adding a rising wire gives the vertical analogue after the insertion. Equivalently these are BKP (40) and (41) with the bra wires reversed in vectorization. A reversal of basis order or complex conjugation of the coefficient matrix does not affect its singular values.

Let $Q$ project off vacuum. Define $M$ on the traceless space by feeding transverse vacuum and projecting its output on vacuum. Define $N$ by exchanging the roles. Let
$$
 L=(Q\otimes Q)R(a\otimes o).
$$
Regard vectors on two operator wires as coefficient matrices. The submatrix of the output keeping the **first wire on either side traceless and every other wire vacuum** is exactly
$$
 D_{x,y}=M^{y-1}L(N^{x-1})^T.                     \tag{2}
$$
Indeed, run the corner first, then run its two boundary arms before the remaining interior rectangle. This is a legal order since crossings on disjoint wires commute. The interior is unitary and fixes the all-vacuum vector, so contraction with all its outputs vacuum sets **all its inputs** to vacuum. This leaves independent vacuum propagation on the arms. A vacuum at either first wire stays vacuum under that propagation. Thus there are no omitted interfering paths. Compression and the largest singular value bound imply
$$
 P_2(x,y)\ge \|D_{x,y}\|_{\rm op}^4.
$$

## 2. A strict gap before imposing chaos

Put $k=\cos(2J)$, $s=\sin(2J)$ and denote the Pauli-space rotations of $u,v$ by $O_u,O_v$. Direct conjugation gives
$$
 M=O_u\,\operatorname{diag}(k,k,1),\qquad
 N=O_v\,\operatorname{diag}(k,k,1),\qquad
 L=s\, O_u(Z\times a)\,(O_v Z)^T,
$$
where the cross product uses the real Pauli coordinates. In particular both propagation maps preserve the traceless space.

Start with $J=\pi/6$ and both rotations about $Y$ by $\theta=0.1$ radians. On $Y$, the eigenvalue of $M$ is $1/2$. On the $XZ$ plane the characteristic polynomial is
$$
 z^2-\tfrac32\cos(\theta)z+\tfrac12.
$$
It is positive at $1/2$, negative at $0.95$ and positive at 1. Thus all three eigenvalues are simple and real, with largest $\alpha>0.95$. Let $\ell$ be a unit left eigenvector for $\alpha$. Both $\ell^T O_u X$ and $\ell^T O_u Z$ are nonzero since they equal $\alpha\ell_X/k$ and $\alpha\ell_Z$, respectively, and both components are nonzero by the off-diagonal entries. With $a=Y$, this proves $\ell^T L\ell\ne0$.

In a sufficiently small open neighborhood choose the normalized real right eigenvector $a$ of $M$ continuing $Y$, eigenvalue $\tau$, and the unit left eigenvectors $\ell,h$ of $M,N$ continuing the slow ones, eigenvalues $\alpha,\beta$. Simple real roots persist. Throughout this neighborhood
$$
 |\tau|<0.60,\qquad \alpha,\beta>0.95,\qquad
 c=|\ell^T L h|>0.
$$
Therefore (2) gives $\|D_{x,y}\|_{\rm op}\ge c\alpha^{y-1}\beta^{x-1}$. This uses exact left eigenvectors and entails no estimate on cancellations between different branches.

## 3. Certifying every width in the open set

Here is a sufficient condition for BKP complete chaos in this family.

* Each of $u,v$ has no zero entry in the $Z$ basis.
* Each pair $w e^{-iJ Z},w e^{+iJ Z}$ for $w=u,v$ freely generates a group **modulo scalar phases** (no nonempty reduced word is a scalar).

To see availability, fix a nontrivial reduced word. The condition that it evaluates to a scalar is real analytic, and does not hold identically on $SU(2)\times\mathbb R$ in $(w,J)$. Indeed $SO(3)$ contains a free pair by [Breuillard and Gelander, Theorem 1.1](https://arxiv.org/pdf/math/0206236) applied to the group itself. Lift that pair to $A,B\in SU(2)$. By simultaneous conjugation diagonalize $A^\dagger B=e^{2iJZ}$, then take $w=A e^{iJZ}$ in this basis. This realizes the pair projectively. Hence for each word the exceptional set has empty interior on the connected parameter manifold and is closed. Apply Baire to the countably many words in **both** directions on $SU(2)^2\times\mathbb R$, also excluding zero entries. The common good set is dense, so it meets Section 2's open neighborhood. No claim about exact freeness of the unperturbed example is needed.

To prove sufficiency, take $l$ rising wires and a fresh transverse vacuum. Use normalized matrix units indexed by $(z,z')$, where the two sign strings give the $Z$ eigenvalues on the ket and bra of each physical wire. In passing through them the environment accumulates
$$
 W_z=(v e^{-iJz_l Z})\cdots(v e^{-iJz_1 Z}).
$$
In fact each $u$ on a system wire can be delayed to the end since that wire does not interact again. Thus the isometry sends basis vector $b=(z,z')$ to
$$
 S|b\rangle\otimes |f_b\rangle,\qquad
 S=(u\otimes\bar u)^{\otimes l},\qquad f_b=W_z W_{z'}^\dagger
$$
where $f_b$ is a unit operator vector. Tracing the environment gives the four-copy channel
$$
 \Phi_l(C)=S(G\circ C)S^\dagger,\qquad G_{bc}=\langle f_c,f_b\rangle ,
$$
where $\circ$ denotes entrywise multiplication. This derivation is at the level of arbitrary input matrix units of the marginal, so it tests the entire transfer spectrum.

The free-pair condition makes $f_b,f_c$ parallel exactly when the reduced words agree. In $W_zW_{z'}^\dagger$ the common initial part of the two sign strings cancels. What remains is either empty or a positive word followed by an inverse word, recording both entire suffixes beginning at the first mismatch. Equal reduced words give identical matrices, so $G_{bc}=1$ then. In particular any $b$ with $z_1\ne z'_1$ is in a **singleton** class.

Suppose $\Phi_l(C)=\omega C$, $|\omega|=1$. Equality in the Hilbert-Schmidt contraction forces $C_{bc}=0$ wherever $|G_{bc}|<1$. Thus $G\circ C=C$, and
$$
 SC=\omega CS .
$$
Every singleton $b$ has both row and column diagonal in $C$, with value $d_b$. For singleton $b,c$, $S_{bc}\ne0$ by the no-zero-entry hypothesis. Therefore $d_c=\omega d_b$. Either all these values vanish or $\omega=1$ and they coincide.

Let $P=Q\otimes I^{\otimes(l-1)}$ with $I$ here the identity on an operator wire. It is fixed by $\Phi_l$ because $S$ preserves the first traceless subspace, and the only off-diagonal entries of $P$ exchange the two diagonal matrix units at the first site while leaving the suffix fixed. These have equal word labels. Subtract the common value times $P$ in the case $\omega=1$. Now $C$ kills all singleton vectors on both sides, and by the intertwining relation also their images under $S$. These two spans together are exactly $\operatorname{ran}P$ because on the first site the two off-diagonal matrix units span a plane of the traceless space, and its image under conjugation by $u$ is a distinct plane since $uZu^\dagger\ne\pm Z$. The other sites span the whole suffix.

The remainder is therefore supported on vacuum at the first site on both sides. There the channel reduces exactly to $\Phi_{l-1}$ since $R(o\otimes o)=o\otimes o$. Induction from width zero proves that the peripheral space consists precisely of the vacuum projector and the $l$ projectors onto a vacuum prefix, a traceless site and an arbitrary suffix. All have eigenvalue one. Under reversed-bra vectorization these are the universal pairing states of BKP (49)–(51), up to normalization. There are no peripheral Jordan blocks by norm contraction. Exchanging $u,v$ proves the second direction at every width. This completes the certificate.

## 4. Computing the separate limits

For clarity, the certificate also gives the two limits directly. The channel powers converge to the Hilbert-Schmidt projection onto the stated projectors since these eigenvectors are fixed by the adjoint too (or use norm contraction). The initial rising density is wholly in the first traceless sector of dimension $3\cdot4^{x-1}$, so
$$
 A(x)=1/(3\cdot4^{x-1}).
$$
After the first rising wire has traversed $y$ vacuum wires, the probability of the first $j$ transverse outputs all vacuum is $g_j=\|M^j a\|^2=|\tau|^{2j}$ by sequential projection. Subsequent rising wires start in vacuum. The transverse limit therefore has vacuum mass $g_y$ and mass $g_j-g_{j+1}$ uniform on $3\cdot4^{y-j-1}$ states for each $0\le j<y$. Thus
$$
 B(y)=g_y^2+\sum_{j=0}^{y-1}
 \frac{(g_j-g_{j+1})^2}{3\cdot4^{y-j-1}}=O(4^{-y})
$$
since $4|\tau|^4<1$. This agrees with the edge formulas used in #4567. Combining with Section 2 proves (1). The gate is fixed in the dense good set, and its insertion is a Hermitian Pauli vector of unit norm, even unitary in the normalized-trace convention. No increasing-width or time-dependent parameter tuning is involved.

## Extension to any prescribed order

For each fixed real $p>1$ the construction gives an example, potentially depending on $p$. Keep $k=1/2$ and take the common rotation angle $\theta>0$ sufficiently small. At the center $\tau=1/2$, $\alpha=\beta\to1$ as $\theta\downarrow0$, and $c$ remains nonzero for every sufficiently small positive angle by the same off-diagonal argument. Thus
$$
 4^{p-1}|\tau|^{2p}<1<4^{p-1}(\alpha\beta)^{2p}
$$
holds in a small open set at such an angle. Choose a completely chaotic gate there as before. The flat first edge and the geometric series of second-edge sector contributions give a sum $O(4^{-(p-1)m})$ on squares by the first strict inequality. The double projection gives at least $c^{2p}(\alpha\beta)^{2p(m-1)}$ for the interior moment, hence exponential excess by the second.

## Reproduction and scope

Run `python -I -B check.py` with NumPy. For two parameter points it contracts the folded circuit on seven rectangles per point and compares the projected submatrix to (2). It separately constructs the word-labelled isometry and the crossing isometry in both directions at widths 1 and 2. These finite checks test indexing and the strict local inequalities. Existence at all widths follows from Section 3, independently of the finite numerical spectra. The result concerns the normalized traceless insertion allowed in the question. It leaves open the behavior when the original insertion itself has a nonzero component in the slowest propagation mode.
