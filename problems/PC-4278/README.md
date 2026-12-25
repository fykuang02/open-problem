# Mobile vacancies in a Type II matrix product ground state

[PC-4278](https://openrsi.foundation/openrsi-physics/commons/p/PC-004278/) asks about closing the gap while retaining a genuinely Type II ground state. Here is a construction for a class of injective tensors, including an explicit one of bond dimension two on four letters. It uses one locally unused letter. The mobile vacancy transports the original spins, so the example does not require an independent chain on a tensor factor.

## Claims

For a single fixed tensor and within one nontrivial Type II class modulo Hermitian local annihilators, there are gapped parents and gapless parents with the following properties for all sufficiently large rings of length $L$. The couplings of each realization are independent of $L$.

* For any integer $p\ge1$ there is a realization with two ground states and gap above their span of order $L^{-2p}$.
* For fixed irrational $\theta/(2\pi)$ there is a realization with unique ground state and **exact** gap
$$
 \Delta_L=\left[2-2\cos\left(\frac{\operatorname{dist}(L\theta,2\pi\mathbb Z)}{L}\right)\right]^p.
$$
It goes to zero at least as fast as $L^{-2p}$, with subsequences of order $L^{-2p}$. For a Liouville choice there are also subsequences faster than any prescribed inverse power.

The gapless examples retain the full original tensor on the occupied letters. No conclusion is drawn about tensors of full one-site rank or a uniform bound on the range across all $p$.

## 1. A seed and its obstruction

A sufficient seed on the original alphabet is a translation-invariant gapped Type II Hamiltonian
$$
 G_N=\sum_i W_{i,i+1}+\sum_i F_i
$$
with bounded Hermitian interactions, unique zero ground state equal to the periodic injective MPS, and gap at least $\gamma>0$ for all $N\ge N_0$. We require the Type II obstruction against arbitrary bounded ranges, and a bounded local non-Hermitian decomposition annihilating the state.

For clarity take the spin-one AKLT interaction $W=P_{S=2}$ and $F=\mu S^z$, where $\mu$ is a sufficiently small nonzero real constant. We use [Szehr and Wolf, Theorem 2 and Corollary 3 including the AKLT application](https://arxiv.org/pdf/1402.4175) for uniform gap stability and uniqueness on large periodic rings under small local perturbations. The AKLT singlet remains an exact zero eigenstate along the field interval and cannot leave the ground space without a crossing. We do not need a numerical field threshold.

In the Cartesian basis take $A^s=\sigma_s/\sqrt3$ for the three Pauli matrices and $(S^a)_{st}=-i\epsilon_{ast}$. Products of length two span the virtual algebra. The bond projector kills the tensor product on the two sites because $\sigma_s\sigma_t$ has only scalar and antisymmetric physical parts. The identity
$$
 \sum_t(S^a)_{st} A^t=[A^s,\sigma_a/2]
$$
makes the spin sum vanish by telescoping. To obtain a local decomposition, choose a two-site operator $B_i$ whose action on the tensor inserts $\sigma_z/2$ on virtual bond $i$. Such an operator exists by expanding each $A^s(\sigma_z/2) A^t$ in the length-two products. Then $S^z_i-B_i+B_{i-1}$ annihilates the state. This operator need not be Hermitian.

To see that no Hermitian local decomposition exists, let $\psi$ denote the normalized periodic state. For any such decomposition into annihilators, $\langle\psi|S_i^x G_N S_j^y|\psi\rangle$ must vanish at separations larger than the term diameter. Each term could be commuted through one of the two insertions to kill the bra or ket. Instead for $d=j-i$ and both ring distances greater than one, the bond projectors give zero, while the field gives
$$
 -i\mu\langle S_i^x S_j^x\rangle
 =-\frac{4i\mu}{3}\frac{g^d+g^{N-d}}{1+3g^N},\qquad g=-1/3.
$$
This is nonzero. Indeed the transfer channel $M\mapsto\sum_s A^s M A^{s\dagger}$ has eigenvalues $1,g,g,g$ on the identity and Pauli matrices. Insertion of $S^x$ exchanges the identity and $\sigma_x$ with coefficients of opposite signs and magnitudes $2/3$ and kills the other two Pauli matrices. Taking the periodic trace gives the expression above. The test also excludes terms having the state as an eigenvector with nonzero eigenvalues, since one can subtract the scalars.

## 2. Extension by a mobile vacancy

Add a letter $\circ$ with MPS matrix zero. The extended tensor remains injective after the same blocking. For each vacancy configuration with $m$ vacancies let $N=L-m$. Identify the other letters in cyclic order with $N$ spins, numbered from a fixed cut for matrix computations. Use the following local operator $B$ diagonal in the vacancy pattern.

* Place $F$ at each occupied site. Put $W$ between consecutive occupied sites if their clockwise spacing is one or two physical lattice steps. For spacing two, the intervening site must be a vacancy.
* Add $b> \|W\|$ for each neighboring vacancy pair.

If $N\ge N_0$ (increase $N_0$ to at least three), this yields $B\ge G_N+(b-\|W\|)D$, where $D$ is the adjacent vacancy pair count. Every missing bond in the ordered chain is charged to a distinct adjacent vacancy pair. For $N<N_0$, the crude lower bound $b(L-2N)-N(\|F\|+\|W\|)$ is positive on sufficiently large rings. Thus $B\ge0$. For zero or one vacancy it is exactly the periodic seed in the ordered coordinates.

The non-Hermitian seed annihilators extend by zero on intervals containing vacancies. To check the sum, write the seed density $W+F$ as the local annihilators plus any divergences used in that decomposition. For the explicit example only $B_i-B_{i-1}$ in Section 1 is needed. Extend **each bond insertion operator** by zero off its occupied pair and add the same telescoping difference at each site to the physical terms with the sign in Section 1. This annihilates the vacancy-free target term by term. All extra hops, vacancy penalties and bridges over vacancies individually annihilate it. More generally, for a seed given as a sum of local non-Hermitian annihilators, take the difference of this sum and its adjoint on the original ring. A zero sum of local densities on the fully occupied chain need not remain zero upon restricting each term separately. One can instead use the following construction: decompose the anti-Hermitian parts in a product operator basis with the identity separated. For a fixed nonidentity string (including its position), the coefficients from all occurrences sum to zero. Extend each such string by zero on vacancies on its minimal support, using the same extension for every occurrence. Extend the identity as the identity. These anti-Hermitian additions therefore still sum to zero. On the fully occupied subspace they have the original actions. The Hermitian parts can be handled by the same linear extension of strings, and differences between the extended total density and the desired $B$ are sums of local Hermitian operators vanishing on filled inputs, obtained by comparing each $W$ and $F$ with its string extension.

Conversely, compression of a Hermitian annihilator decomposition to the fully occupied subspace would give one for $G_L$. The extension therefore retains a Type II obstruction. Changing just the vacancy terms adds only Hermitian local annihilators. Adding a strictly positive chemical potential per vacancy to the model below gives a gapped realization in this same class.

## 3. Finite-range kinetics

For $p$ fixed and $L>2p$, add the following operator $K$. Count each vacancy with coefficient $\binom{2p}{p}$. For each $1\le r\le p$ hop a vacancy clockwise from $j$ to an occupied site $j+r$ with amplitude
$$
 (-1)^{r+h}\binom{2p}{p+r}e^{ir\theta},
$$
where $h$ counts vacancies strictly between. Add each adjoint. During a hop keep the order of the spin letters within the clockwise interval, using the new occupied slots. This is a local partial permutation with phase on $r+1$ sites.

Here is the full spectral reduction of $K$. Hops not crossing the chosen cut act identically on ordered spin coordinates. A hop crossing the cut acts by a one-place cyclic rotation taking the first spin to the end. This follows by counting the occupied slots before the cut on the arc, which increase by one. Resolve the rotation into eigenvalues $e^{i\chi}$. In each such sector and at fixed $m$, the hopping matrix is the $m$-particle exterior power **generator** (sum of one-body operators) of a twisted circulant. Indeed the determinant sign for an interior hop is $(-1)^h$. For a crossing hop it is $(-1)^{m-1-h}$, so the twist on a clockwise crossing is $e^{i\chi}(-1)^{m-1}$. Thus the eigenvalues are sums of $m$ distinct momentum slots with one-particle energies
$$
 f(k)=[2-2\cos(k-\theta)]^p,\qquad
 k=\frac{2\pi l-\chi-\pi(m-1)}{L},\quad 0\le l<L.
$$
The coefficients follow from the binomial expansion of $(1-e^{ix})^p(1-e^{-ix})^p$. With no spins the kinetic term is just the diagonal count, also obtained by filling all slots. In particular $K\ge0$. This reduction only concerns $K$. Commutation with $B$ for general vacancy patterns is unnecessary.

## 4. The full gap

Set $H=B+K$. In the vacancy-free sector the gap above the sole zero vector up to scale is at least $\gamma$. In the one-vacancy sector $B$ is independent of position in the ordered coordinates, and commutes with the cyclic rotation. The unique spin ground state is translation invariant by its trace form. Consequently the low branch has exactly $f(2\pi l/L)$ and all other levels are at least $\gamma$. For $m\ge2$ at most one momentum slot can lie strictly within circular distance $\pi/L$ of $\theta$. Every such sector thus has $H\ge[2-2\cos(\pi/L)]^p$ even before exploiting the neighboring vacancy penalty.

For an irrational twist the one-vacancy minimum is positive and at most this last bound. It is below $\gamma$ eventually and proves the claimed formula. Density of irrational rotations gives the subsequence of ordinary scale. For a Liouville angle divided by $2\pi$, approximations by rationals of denominator $L$ give the arbitrarily fast subsequences. For $\theta=0$ exactly one additional state is at zero. The first positive one-vacancy energy $[2-2\cos(2\pi/L)]^p$ gives the upper bound, and the multisector estimate gives the matching order above the **full** two-dimensional kernel.

## Relation to the problem

The distinction between Hermitian and telescoping annihilation follows [the parent-Hamiltonian classification](https://arxiv.org/abs/2510.24713) and [the MPS construction problem](https://arxiv.org/abs/2611.00203). Gapless Hermitian frustration-free alternatives are studied in [Fernández-González et al.](https://arxiv.org/abs/1210.6613). Here compression preserves the nontrivial obstruction while the ordered vacancy motion determines the soft modes. The tensor and the Type II class alone do not fix their scaling.

Run `python -I -B check.py` with NumPy and SymPy. The [checks](output.txt) test the seed transfer identities and compare the explicit hopping matrices to the exterior-power spectra including every cyclic spin character for the listed finite rings. The gap-stability theorem is an external input.
