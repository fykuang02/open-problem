# Persistent local revivals with exponentially small weight on every perturbed energy

**PC-13957 · partial result with a static weak-ETH background.** Fixed local tower mixing does not force persistent signals to concentrate on a small replacement tower. In this example an order-one local oscillation persists exactly, while every perturbed energy projector has exponentially small compression to the *entire* old tower. In particular no subexponential number of perturbed energy levels can account for an order-one part of the preparation, even allowing all degeneracies. The price is an exponentially large invariant subspace carrying a common frequency. I prove a static central-shell typicality statement, not dynamical thermalization of the background in every charge sector.

Compare [the statement challenge #2977](https://github.com/OpenRSI-Foundation/physics-commons/issues/2977) and [Titov #4283](https://github.com/OpenRSI-Foundation/physics-commons/issues/4283). I use the local commutator test and distinguish the same weak background hypothesis. The additional requirement addressed here is delocalization of the old tower over perturbed **energies**, not just leakage out of its original span.

## 1. A fixed interaction

Use $L$ periodic cells with three qubits $s_j,a_j,b_j$ each. Write $Z|0\rangle=|0\rangle$ and let $P_j$ be the singlet projector on $s_j,s_{j+1}$. Set
$$
 H_0=\sum_j\left(Z_{s_j}-Z_{a_j}+Z_{b_j}
           +18P_j Z_{s_{j+2}} X_{a_j} X_{b_j}\right),\qquad
 V=-\sum_j X_{a_j}X_{a_{j+1}},\qquad H=H_0+gV .
$$
Take any fixed transcendental $0<g<1/2$, e.g. $1/(100\pi)$. The Hamiltonian is connected by overlapping noncommuting terms. Full spin rotations of the $s$ qubits do not commute with the interaction because of $Z_{s_{j+2}}$.

Let $\mathcal S$ be the symmetric $s$ subspace, and $\mathcal T$ be $\mathcal S$ times the all-zero $a,b$ state. Every $P_j$ kills $\mathcal S$, so on $\mathcal T$ the old levels are $L-2k$, $0\le k\le L$, with Dicke vectors and at most logarithmic interval entropy. The whole ladder lies in the spectral interior for large $L$. For example use $\lfloor L/3\rfloor$ disjoint triples, a singlet on the first pair and $Z_s=\pm1$ on the third spin. Set the two auxiliary spins at each selected start to $X=+1$ and elsewhere to $Z=+1$. Only the selected interaction terms have nonzero expectation, giving $\pm18\lfloor L/3\rfloor$ in addition to a field term of magnitude at most $L$.

At any selected observation cell the local term of $gV$ sends every old Dicke level to an orthogonal eigenstate of $H_0$ at energy four higher, with amplitude $-g$. These vectors at different cells are orthogonal for $L\ge3$. In fact if $P$ is the old tower projection then
$$
                  P H(1-P)H P=g^2 L P .
$$
There is no invariant old subspace, and no size dependence in the local mixing. These particular target vectors are outside the old tower and still within $\mathcal S$ on the spin track. They are not claimed to be thermal.

Prepare $|+\rangle_s^{\otimes L}|0\rangle_{a,b}^{\otimes 2L}$ with $X|+\rangle=|+\rangle$. Use $O=i[H_0,Y_{s_0}]/2=i[H,Y_{s_0}]/2$. It is bounded and local, and every stationary state gives zero, also for any stationary equilibrium with matched conserved quantities. The invariant subspace $\mathcal S$ times arbitrary auxiliaries has restricted Hamiltonian $\sum Z_s+H_a+\sum Z_b$, where
$$
              H_a=-\sum_j Z_{a_j}-g\sum_j X_{a_j}X_{a_{j+1}} .
$$
Hence $\langle O(t)\rangle=\tfrac12\partial_t\langle Y_{s_0}(t)\rangle=\cos(2t)$ for every $L$. The initial energy density is zero and its energy variance is $O(L)$. No equilibrium existence statement beyond the stationary comparison is needed for this identity.

## 2. Exponential delocalization over energies

For **every** energy $E$ of $H$, write $\Pi_E$ for the full spectral projector. I claim for large $L$
$$
                  \|P\Pi_E P\|\le (1-g^2/18)^{L/4}.                 \tag{1}
$$
Indeed the restriction above reduces the compression in the spin Dicke basis to diagonal entries given by probabilities of individual $H_a$ energies in its all-zero preparation. Degeneracies with the orthogonal complement make no difference because the displayed subspace reduces the Hamiltonian. Different spin levels are orthogonal, also when their total energies coincide.

Use the standard [Ising quench reduction](https://arxiv.org/abs/1104.0154). For clarity the Jordan–Wigner fermions annihilate the all-zero state, $Z_j=1-2c_j^\dagger c_j$, and on interior bonds $X_jX_{j+1}=(c_j^\dagger-c_j)(c_{j+1}^\dagger+c_{j+1})$. The even-parity boundary condition is antiperiodic. Fourier transformation gives momenta $(2l+1)\pi/L$. In each pair $0<k<\pi$, on vacuum and pair occupation the Hamiltonian up to scalars and a phase of the second basis vector is
$$
 2\begin{pmatrix}-(1-g\cos k)&g\sin k\\
                  g\sin k&1-g\cos k\end{pmatrix}.
$$
Here the hopping supplies $-2g\cos k$ per particle and antisymmetrizing the creation terms gives magnitude $2g\sin k$. An unpaired $\pi$ mode for odd $L$ has fixed occupation. The two eigenvalues in a pair are $\pm2R_k$ where $R_k=\sqrt{1-2g\cos k+g^2}$. The independent upper-level probabilities are
$$
 q_k=\frac12(1-(1-g\cos k)/R_k)
     =\frac{g^2\sin^2 k}{2R_k(R_k+1-g\cos k)} .
$$
They are at most $1/2$. For $\pi/4\le k\le3\pi/4$, $q_k\ge g^2/18$ since $R_k\le3/2$. There are $L/4+O(1)$ such pairs. To avoid any rounding assumption one can include all $k$ and use $q_k\ge g^2\sin^2 k/9$. The sum of $\sin^2 k$ over positive pairs is exactly $L/4$ for $L>2$ by roots of unity. Since $\log(1-cx)$ is concave, it is the **upper** bound $\log(1-cx)\le-cx$ that is useful here. Consequently
$$
 \prod_k(1-q_k)\le e^{-g^2 L/36}\le(1-g^2/18)^{L/4}.
$$
The last inequality uses $-\log(1-y)\le2y$ for $y=g^2/18$.

It remains essential to rule out collisions of sums. For distinct positive pairs the quadratics $1-2z\cos k+z^2$ have disjoint simple roots $e^{\pm ik}$. No nonzero signed sum of the $R_k(z)$ vanishes identically: analytic continuation around one selected root flips only that radical. For a proposed collision multiply the nonzero linear combination over all independent sign flips of its participating radicals. Every factor is a nonzero analytic germ at zero, and the product is a nonzero polynomial in $z$ with algebraic coefficients, since the cosines are algebraic. Such a polynomial cannot vanish at the chosen transcendental $g$. This holds simultaneously for every finite length. Thus the largest individual energy probability is at most the product just bounded, proving (1). In particular for any old-tower preparation the inverse sum of squared energy probabilities grows exponentially. A selected set of $e^{o(L)}$ energies has exponentially small total probability, and the terms of a bounded signal involving that set have uniformly vanishing amplitude by Cauchy–Schwarz.

## 3. Precise extent of the background statement

For either Hamiltonian, in any simultaneous energy and translation basis almost every vector of the zero-density shell $|E|\le L^{2/3}$ has the infinite-temperature marginal on a prescribed fixed block up to errors tending to zero in probability. The same holds within momentum zero. Indeed the normalized full trace of $H^2$ is $O(L)$ by locality and zero trace of each summand. The spatial mean $\bar A$ of any traceless fixed-block operator has normalized squared Hilbert–Schmidt norm $O(1/L)$ for the same reason. Translation eigenvectors see its diagonal in place of that of $A$. Cauchy–Schwarz and the energy tail bound give the claim, applying the estimates to a finite local operator basis. In momentum zero insert $L^{-1}\sum_{j=0}^{L-1}\tau^j$ with $\tau$ the translation unitary. For $j\ne0$, normalized traces with any product of two fixed-support terms are $O(8^{-L/2})$ up to a support-dependent constant: expand into cell matrix units and close the $\gcd(j,L)\le L/2$ permutation cycles. The polynomial number of terms does not affect the limits. The sector has dimension asymptotic to $8^L/L$. The old Dicke levels retain zero singlet probability, and the initial spin energy has the same $O(L)$ variance scale.

Static typicality alone would also hold in many integrable systems. The mechanism here is a common precession frequency repeated across exponentially many auxiliary energies. It does not show that a generic perturbation has this structure, or that every surrounding eigenstate thermalizes. For context see [scar algebras](https://arxiv.org/abs/2007.16207), [perturbed-scar dynamics](https://arxiv.org/abs/1910.07669), [thermalization bounds](https://arxiv.org/abs/2602.21962) and [effective dimension](https://arxiv.org/abs/2006.03099).

Run `python -I -B check.py` with NumPy. The checks compare the paired characteristic function with exact auxiliary diagonalization at both length parities and test the leakage and local derivative. Transcendence is used only in the proof.
