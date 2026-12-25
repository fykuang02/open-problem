# A time-reversal-even transport pairing with an extensive resonant obstruction

**PC-12895, partial result.** I construct two linear perturbations of three identical Heisenberg legs. Both are translation invariant by a single rung, invariant under time reversal and global spin rotations, and supported on adjacent rungs. At every time, the infinite-temperature spin profiles are identical after the substitution $g=\sqrt{1+\lambda^2}-1$. Furthermore a particular conserved leg spin admits a first-order dressing along one line but has a volume-extensive, unremovable commutator at second order. On the other line it already has that obstruction at first order.

[Qian and Yu #5116](https://github.com/OpenRSI-Foundation/physics-commons/issues/5116) proved an exact exponent-doubling relation by marked exchanges in a single chain. I build on [that argument](https://github.com/QingyunQian/OpenProblemHunter/blob/04dbdb2b546cf202c519fff6b15539e5bbd72130/problems/PC-012895-quadratic-transport-reparametrization/README.md). The additions are the symmetry-preserving three-cycle construction and a resonant test ruling out further dressing of the specified charge. This is a conditional constraint on crossover exponents. Integrability breaking in the sense of loss of an extensive hierarchy, and late diffusion of either line, remain unproved.

## 1. A single harmonic from a discrete symmetry

Take $L\ge3$ periodic rungs of three spin-$1/2$ sites. Let $P$ denote a spin exchange and set
$$
 h_j=\sum_{\ell=1}^3(I-P_{(j,\ell),(j+1,\ell)}),\qquad H_0=\sum_j h_j.
$$
This integrable reference is three uncoupled isotropic chains, up to normalization, constant and choice of sign. The designated $G$ is the diagonal $SU(2)$ as in a spin ladder. The reference has extra independent leg rotations, not required of the perturbations.

Let $R_j$ cycle the three spins of rung $j$ and define
$$
 D_j=(R_j-R_j^\dagger)/(i\sqrt3),\qquad
 U_\theta=\prod_j e^{i\theta D_j/3}.
$$
On the three possible eigenspaces of $R_j$, the eigenvalues of $D_j$ are $0,1,-1$, with $R_j=e^{2\pi iD_j/3}$. The rotation fixes the three components of the rung spin $q_j=\sum_\ell S_{j,\ell}$ separately. Physical time reversal commutes with exchanges and sends $D_j$ to $-D_j$, so it commutes with $U_\theta$ by antiunitarity.

For the bond $j$ let $T_j=D_j+D_{j+1}$. Since $h_j$ commutes with $R_jR_{j+1}$, a nonzero matrix block between two $T_j$ eigenvalues requires their difference to be divisible by three. The absolute difference is at most four. Thus only $0,\pm3$ occur. Define $a_j$ as the $T_j$-block diagonal of $h_j$, $b_j=h_j-a_j$ and $c_j=i[T_j,h_j]/3$. In particular
$$
 U_\theta h_j U_\theta^\dagger=a_j+b_j\cos\theta+c_j\sin\theta .
$$
Write $A,B,C$ for the sums. All three are Hermitian and preserve the stated symmetries, including longitudinal reflection. The two Hamiltonians
$$
 H_C(\lambda)=H_0+\lambda C,\qquad H_B(g)=H_0+gB
$$
obey
$$
 H_C(\lambda)=U_{\arctan\lambda} H_B(\sqrt{1+\lambda^2}-1)U_{\arctan\lambda}^\dagger .       \tag{1}
$$
This is an equality with no rescaling of the time unit. The two perturbations need not have the same parity under a reflection *permuting* the legs. The construction does not require two-body interactions between individual spins.

## 2. An extensive obstruction at a definite order

Let $\Pi$ project onto the kernel of $H_0$. Since each exchange penalty is positive, this is the tensor product of the three symmetric leg subspaces. Put $Q=\sum_j S^x_{j,1}$, so $[H_0,Q]=[\Pi,Q]=0$. For every $L$,
$$
 \|\Pi i[B,Q]\Pi\|\ \ge\ \frac{16L}{27\pi}.                         \tag{2}
$$
To see this let $f$ have all spins up and $w$ have precisely leg one down. They are in $\Pi$ and connected up to phase by $e^{i\pi Q}$. The expectation of $B$ in $f$ is zero. To evaluate it in $w$, note that $2B=H_0-U_\pi H_0U_\pi^\dagger$. Under $U_\pi^\dagger$ each one-down rung becomes a linear combination of the three one-down basis vectors. The three probabilities are $4/9,4/9,1/9$ in some order: the amplitudes are the three numbers $(1+2\cos(\pi/3+2\pi r/3))/3$ up to permutation. For probabilities $p_\ell$ the one-leg marginal has eigenvalues $p_\ell,1-p_\ell$. The rungs are independent, and the expectation of an exchange between two copies of a marginal is its purity. Therefore the transformed energy per bond is
$$
 2\sum_\ell p_\ell(1-p_\ell)=32/27,\qquad \langle w|B|w\rangle=-16L/27.
$$
Integrate the derivative along the $Q$ rotation inside $\Pi$ to prove (2).

For any first-order trial correction $Q+gQ_1$ on the $B$ line, the coefficient of its commutator with the Hamiltonian has compression $\Pi[B,Q]\Pi$, since $\Pi[H_0,Q_1]\Pi=0$. This is independent of locality or size of the correction. For the $C$ line, the explicit charge $U_{\arctan\lambda} Q U_{\arctan\lambda}^\dagger$ has commutator of norm $O(L\lambda^2)$ by (1) and finite range. Now take *any* twice differentiable candidate at fixed $L$ starting at $Q$. In the rotated frame write it as $Q+\lambda X+\lambda^2 Y+o(\lambda^2)$. The transformed Hamiltonian is $H_0+\lambda^2 B/2+O_L(\lambda^4)$. Even if $[H_0,X]=0$, the second-order coefficient has compression $\Pi[B,Q]\Pi/2$. If the original commutator vanishes to first order, conjugation cannot affect its second-order coefficient. Thus its norm is at least $8L/(27\pi)$ at that order. This shows an actual difference in the first obstructed order of a broken symmetry. The witness uses a spectral edge and gives no lower bound on an infinite-temperature scattering rate.

## 3. Consequence for the transport question

At infinite temperature with zero imposed polarization, every dynamical correlation of rung-spin components agrees between the paired parameters, by (1) and invariance of each $q_j$. This holds at all finite sizes, then in the thermodynamic limit at fixed times by locality. At zero perturbation the profile is the sum of the three independent chain profiles, so it inherits the stated superdiffusive input if each leg has it. At paired nonzero parameters an ordinary diffusive profile on one line entails it on the other. A crossover defined by the same functional of the profile therefore satisfies
$$
 t_C^*(\lambda)=t_B^*(\sqrt{1+\lambda^2}-1).
$$
A $g^{-p}$ law up to constant factors for small positive $g$ implies a $|\lambda|^{-2p}$ law up to constant factors. Thus if one line belongs to the diffusive, integrability-breaking class, so does the other under a definition invariant under on-rung conjugation. They cannot then both obey a sixth-power law. Translation by one rung and time reversal alone cannot distinguish the two mechanisms. A general law would need further hypotheses or an exclusion of such pairs from that class.

For transport context see [the spin ladder crossover](https://arxiv.org/abs/2501.08866), [weak integrability breaking](https://arxiv.org/abs/2302.12804), [spin tubes and chirality](https://arxiv.org/abs/1109.0063), [Hubbard scaling](https://arxiv.org/abs/2606.09106) and [long-range chains](https://arxiv.org/abs/2602.15933).

Run `python -I -B check.py` with NumPy to verify the local selection rule, rotation, symmetry and energy splitting.
