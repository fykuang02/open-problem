# An XXZ decomposition for the two-site Potts tower and a limit of disjoint groups

[PC-11553](https://openrsi.foundation/openrsi-physics/commons/p/PC-011553/) asks whether overlapping quasiparticle towers can be given independently tractable common-eigenstate generators. I give an explicit decomposition for the two-site family in [Moudgalya et al., Eqs. (84), (87), (94)](https://arxiv.org/pdf/2002.11725). It has one integrable generator and two layers of disjoint bonds. I also give a finite-range example showing that separation and additive tower energies alone cannot guarantee a decomposition **entirely** into disjoint layers, even in a basis related by a finite-depth local unitary.

[Rozon and Agarwal](https://arxiv.org/pdf/2302.04885) discuss the overlap question in the broken unitary construction. The direction here is to split the bond operator itself and use static sectors of one generator on the whole Hilbert space. It does not require a lift to a larger spin representation or a partition of the original bonds without splitting.

## The original two-site family

Take a periodic even ring, with spin-one labels $+,0,-$. Write $P_v$ for the projector on a normalized vector $v$. Use
$$
 k=E P_{++} + E(|+0\rangle-|0+\rangle)(\langle+0|-\langle0+|),\qquad
 \mathcal C=\mathrm{span}\{|+-\rangle+|-+\rangle-|00\rangle,\ |0-\rangle-|-0\rangle,\ |--\rangle\}.
$$
Let $Z_j$ be any Hermitian matrix supported in $\mathcal C$ on bond $j,j+1$. The source family in this normalization is $H=\sum_j(k_j+Z_j)$. Define
$$
 O_0=\sum_j k_j,\qquad
 O_1=\sum_{j\ {\rm even}}Z_j,\qquad O_2=\sum_{j\ {\rm odd}}Z_j .
$$
All three exponentials have a separate construction. In $O_0$, every projector onto a single minus site commutes with the generator. Resolve the Hilbert space by the **set** of minus sites. Each bond incident on that set vanishes. On each remaining run identify $+,0$ with spin-half up and down, using Pauli matrices $X,Y,Z$ on the run only. Then
$$
 k_{j,j+1}=\frac E4\left(3I+Z_j^{\rm P}+Z_{j+1}^{\rm P}-Z_j^{\rm P}Z_{j+1}^{\rm P}
 -2 X_j X_{j+1}-2 Y_j Y_{j+1}\right)
$$
where the superscript P distinguishes the Pauli matrix from the arbitrary bond operator. Thus the sector dynamics is a tensor product of XXZ evolutions at $\Delta=1/2$ with diagonal boundary fields. On a run of length $r\ge2$, subtract the constant $3E(r-1)/4$ and the commuting uniform field $(E/2)\sum Z_j^{\rm P}$. The remaining boundary field is $-E(Z_1^{\rm P}+Z_r^{\rm P})/4$. A singleton has zero Hamiltonian. With no minus sites use periodic XXZ with the uniform field. The [open diagonal-field XXZ model](https://arxiv.org/abs/2109.05607) is Bethe integrable. This gives exact sector reduction and integrable dynamics in the usual sense. It makes no efficiency claim about summing exponentially many sectors or finding a complete nonsingular set of Bethe roots at this anisotropy.

For generic $Z_j$ the groups fail to commute. For instance, a $Z$ on the second bond of $|++-\rangle$ can mix $|+-\rangle$ into $|--\rangle$, changing the eigenvalue of $k$ on the first bond. Choosing the matrix that exchanges the normalized first and third basis vectors of $\mathcal C$ exhibits that commutator. If one wants a second nonzero tower phase, one can remove $c\sum S_j^z$ from $O_0$ and give it its own on-site layer. That field commutes with $O_0$.

### Verification on the tower

Use the unnormalized MPS matrices $A^+=e_{12}$, $A^0=I_2$, $A^-=e_{21}$ where $e_{ab}$ are matrix units. The tower generator is the staggered sum of $(S_j^+)^2 S_{j+1}^++S_j^+(S_{j+1}^+)^2$. Overall nonzero normalizations can be dropped. Acting on a pair of reference tensors it produces only the physical word $++$ with matrix proportional to $e_{21}$. Touching an already raised site gives zero and back-to-back packets vanish by $e_{21}^2=0$. Expand the $n$th power as a sum over separated packets, with common factorial and sign given by the sum of start coordinates.

* On unmodified pairs both terms annihilate the reference tensors. In particular $A^+A^-+A^-A^+-A^0A^0=0$. Inside a packet the energy is $E$ and every $Z_j$ kills it. At an edge a neighboring minus has zero amplitude by $e_{21}^2=0$. Thus every $Z_j$ kills each separated insertion individually.
* The two edge bonds of each packet give $E$ apiece on the input word. A neighboring plus contributes just this diagonal part. A neighboring zero also gives a leakage term of coefficient $-E$. The two inputs $++0$ and $0++$ leak into the same $+0+$, have identical matrix product there before leakage, and carry opposite staggering. If moving the packet makes it touch another, the starting weight with a single intervening zero was already zero since $e_{21} I e_{21}=0$. This covers the closest allowed separation and the periodic seam.

The three eigenvalues are therefore $(3nE,0,0)$. Also $\sum S_j^z=3n$ on the tower since the reference trace needs equal counts of $e_{12},e_{21}$. Exponentiating in any order gives precisely the full tower evolution, including on superpositions. This positive answer covers arbitrary inhomogeneous complement matrices and uses the actual overlapping creators of the two-site example.

## Why all-disjoint decompositions require more hypotheses

Here is a general test for a product vacuum $|\Omega\rangle$ and orthonormal localized words $|j\rangle$ differing from it on a bounded interval near $j$. Suppose a Hermitian group $O$ has both $|\Omega\rangle$ and $L^{-1/2}\sum_j|j\rangle$ as eigenstates. Suppose also that $U(t)=e^{-\mathrm i tO}$ has a strict propagation radius bounded independently of $t,L$. This holds for a sum of disjoint bounded-range terms, including after conjugation by a fixed-depth bounded-range unitary. It also holds for commuting bounded-range terms because gates initially disjoint from an observable commute through the others and cancel.

For any operator $B$ define
$$
 \ell(B)=\frac{\mathrm i}{L}\sum_{i,j}[j-i]_L\langle i|B|j\rangle
$$
using the shortest signed displacement, with the antipode set to zero. This is the derivative at zero of the Fourier diagonal with the short displacements. Then **$\ell(O)=0$** for sufficiently large rings, even without translation invariance or particle-number conservation.

To prove this, let $\lambda_t$ be the eigenphase of the uniform word state, $W_t=U(t)-\lambda_t I$. The vectors $W_t|j\rangle$ are supported on changes to the vacuum inside a fixed radius $R$ of $j$. Indeed conjugate a local word creator by $U(t)$ and use the vacuum eigenphase. They are orthogonal to the vacuum and sum to zero over $j$. The same statements hold for $W_t^\dagger|j\rangle$. Insert a product basis extending the vacuum between $W_t$ and $W_s$. For every nonvacuum configuration $x$ choose one changed site. All contributing $i,j$ are within $R$ of that site. For $L>4R+2$ their signed displacement is an ordinary difference in one chart. In
$$
 \sum_{ij}[j-i]_L\langle i|W_t|x\rangle\langle x|W_s|j\rangle
$$
each of the two pieces vanishes by summing the other index. Thus $\ell(W_tW_s)=0$. Since $\ell(I)=0$, $\ell(U(t))/\lambda_t$ is additive in time. It is bounded for all $t$ at fixed $L$, so it vanishes. Differentiate at zero to prove the test. Linearity extends it to any sum of such groups with a common radius bound.

### A separated finite-range tower failing the test

In a binary chain use the all-zero vacuum. Create adjacent ones at $j,j+1$ with $\sigma_j^+\sigma_{j+1}^+$ and project both flanking sites onto zero. Sum with momentum zero. The $n$th power creates with equal weight all packings of $n$ dimers separated by at least one zero. Put
$$
 H=\frac{\omega}{2}\sum_j n_j+
 \mathrm i g\sum_j (|00110\rangle\langle01100|-|01100\rangle\langle00110|)_{j-1,\ldots,j+3},
 \qquad g\in\mathbb R\setminus\{0\}.
$$
Every term annihilates the product MPS. The hopping rule moves exactly one packet by one, preserving the separation. In every configuration each gap of length at least two permits one right and one left move of its two bordering packets. The incoming coefficients cancel pairwise by gaps, giving energy $n\omega$. For the single dimer $|j\rangle$, the hopping sends it to $\mathrm i g(|j+1\rangle-|j-1\rangle)$. Hence $\ell(H)=2g$. No all-disjoint common-eigenstate decomposition as above is possible. The example uses the finite-range separation and cancellation formulation, without claiming it satisfies all the special nearest-neighbor tensor equations in the source.

## Scope and checks

The obstruction does not exclude integrable groups with expanding support, nonlocal changes of variables or nonunitary auxiliary lifts. The XXZ construction gives a positive result for a specific original family. A criterion covering all tensor solutions with general tractable groups remains open.

Run **python -I -B -X utf8 check.py** with NumPy. The test builds the spin-one tower directly at six and eight sites, checks the complement, active-bond identity and all nonzero tower levels, then enumerates the dimer cancellation and checks the slope on a 13-site ring.
