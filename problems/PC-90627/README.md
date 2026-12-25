# PC-90627. Uniform local bounds on the two orders of the Néel quench

**Partial result.** At large anisotropy there is a common expansion for *all* fixed local observables through first order, and through second order for ones changing the Ising energy. This applies simultaneously to all cluster points in either order, including finite exact dephasing. In particular, for **both** orders the nearest-neighbour Pauli correlators satisfy
$$
 \langle Z_1 Z_2\rangle=-1+2\Delta^{-2}+O(\Delta^{-3}),
 \qquad \langle X_1 X_2\rangle=\langle Y_1 Y_2\rangle
 =-\Delta^{-1}+O(\Delta^{-2}). \tag{1}
$$
The errors are uniform in size above a fixed local cutoff and in the choice of a limiting state. No Bethe-state replacement is used. These estimates do not establish equality at a given fixed anisotropy.

## A priori estimate, including time dependence

Use the Hamiltonian and the symmetric Néel cat in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5023), and write $\epsilon=1/\Delta$,
$$
 H_L+\Delta L/4=\Delta D+V,\quad
 D=\tfrac12\sum_j F_j,\quad F_j=(1+Z_jZ_{j+1})/2,\quad
 V=\sum_j V_j,\quad V_j=(X_jX_{j+1}+Y_jY_{j+1})/4.
$$
Here $X,Y,Z$ are Pauli matrices. The initial energy after shifting is zero for even $L\ge6$. Translation, spin flip and energy conservation give for every time or time mixture
$$
 d=\omega(F_j)=-2\epsilon\,\omega(V_j).
$$
On four sites take $P$ projecting onto the two alternating configurations. Then $PV_jP=0$ for the middle bond, $\|V_j\|=1/2$, and $\omega(1-P)\le3d$. Cauchy-Schwarz after splitting $V_j=(1-P)V_j+PV_j(1-P)$ yields $|\omega(V_j)|\le\sqrt{3d}$. Thus
$$
 0\le d\le 12\epsilon^2. \tag{2}
$$
For an interval of $r$ sites, add one site at each end. Its extended alternating projection $P$ has leakage $\delta\le(r+1)d$. On compressing an operator $A$ supported on the original interval, the two exterior spins kill its off-diagonal alternating matrix element. Flip symmetry fixes the relative weights. For $\nu$ the mixture of the two classical alternating states, $\omega(PAP)=(1-\delta)\nu(A)$. Hence
$$
 |\omega(A)-\nu(A)|\le(2\sqrt\delta+\delta)\|A\|. \tag{3}
$$
This proves convergence in trace norm even on intervals $r=o(\Delta^2)$ uniformly at **all times** as $\Delta\to\infty$, for rings large enough to include the buffer. If $[D,A]=0$ the cross terms vanish: $A$ leaves the external spins fixed and cannot create any internal defective bond from $P$ while conserving $D$. The right side then improves to $2\delta\|A\|$.

## Uniform stationary expansion

At each fixed $\Delta$ take a local state cluster point $\omega$ of either ordered procedure, or even along arbitrary $T,L\to\infty$ jointly. These exist by local compactness. Fixed-time thermodynamic evolution follows from the [finite-range propagation bound](https://arxiv.org/abs/math-ph/0603064) and local convergence of the cat to $\nu$. For every local $B$, the time-averaged expectation of $[H_L,B]$ has modulus at most $2\|B\|/T$. It follows that $\omega([D+\epsilon V,B])=0$, with both commutators local. This also holds exactly for the finite dephased states at every sufficiently large even size, retaining all degeneracies.

The spectrum of $D$ on an even ring is integral (the number of unequal bonds is even). Decompose $A=\sum_m A_m$ into Fourier modes of $e^{itD}Ae^{-itD}$, with $[D,A_m]=mA_m$. Define
$$
 \mathcal P A=A_0,\qquad
 \mathcal X A=\sum_{m\ne0} A_m/m,\qquad
 \mathcal B A=[V,\mathcal X A].
$$
All modes live on the interval enlarged by one site on each side because the terms of $D$ commute. The finite sum involves only $|m|\le r+1$. The commutator with $V$ adds at most one further site on each side. In particular these operations stabilize on large rings and their norms are bounded at fixed range. Stationarity gives the exact recursion
$$
 \omega(A)=\omega(\mathcal P A)-\epsilon\omega(\mathcal B A).
$$
By the improved (3), $|\omega(\mathcal P A)-\nu(A)|\le 2(r+3)d\|A\|$. Here $\nu$ is invariant under $D$. Applying (3) to the second term proves
$$
 \omega(A)=\nu(A)-\epsilon\nu(\mathcal B A)+O_r(\epsilon^2\|A\|).
 \tag{4}
$$
When $\mathcal P A=0$ the recursion followed by (4) yields
$$
 \omega(A)=-\epsilon\nu(\mathcal B A)
       +\epsilon^2\nu(\mathcal B^2 A)+O_r(\epsilon^3\|A\|).
 \tag{5}
$$
All coefficients involve finite product-state calculations only. Bounds are uniform over the unit ball of the local algebra. For a finite time average the recursion error is at most $2\epsilon\|\mathcal X A\|/T$, or $O_r(\epsilon^2\|A\|/T)$ by applying (3) at both endpoints to $\mathcal X A$, whose initial local expectation vanishes. No time-uniform perturbative expansion of the state vector is involved.

## Separating the resonant transverse term

Write $A=V_j-\mathcal P V_j$. Interchanging opposite neighbours raises $D$ by one on either alternating background. Its matrix element is $1/2$, and only the same bond can restore the background by one further swap. The two orderings in $\nu([V,\mathcal X V_j])$ thus contribute $1/4$ each with the same sign after subtraction. Therefore $\nu(\mathcal B A)=1/2$. The next coefficient $\nu(\mathcal B^2 A)$ is zero. Conjugation by the product of $Z$ on the even sites fixes $D,\nu$, commutes with the Fourier decomposition and reverses each $V_i$, so that three transverse factors have zero expectation.

For the missing zero mode, a nonzero exchange conserving $D$ has exactly one defective bond among $j-1,j+1$, before and after the exchange. Consequently $|\omega(\mathcal P V_j)|\le d$ by its norm and the probability of this event. From (5) and energy,
$$
 \omega(V_j-\mathcal P V_j)=-\epsilon/2+O(\epsilon^3),\qquad
 |d-\epsilon^2|\le2\epsilon d+O(\epsilon^4).
$$
This proves (1), using $Z$-axis rotation symmetry. More specifically, the limsup of the difference in $d$ between any two such limits, divided by $\epsilon^3$, is at most four as $\epsilon\downarrow0$. On two sites spin flip and axial symmetry make the density matrix a function of $d$ alone. Its diagonal is $(d,1-d,1-d,d)/2$ and its sole off-diagonal pair equals $-d/(2\epsilon)$. Thus at fixed anisotropy the remaining two-site comparison already reduces to that single number. At three and more sites the invariant part of the recursion contains additional data.

## Context and reproducibility

The $2/\Delta^2$ coefficient in (1) is familiar from the [quench-action expansion, Eq. (6.11a)](https://arxiv.org/pdf/1408.5075#page=23). The point here is a uniform statement for actual cluster points under **both** prescriptions. See also the [quench-action review](https://arxiv.org/abs/1603.04689), the [complete GGE construction](https://arxiv.org/abs/1507.02993) and the [relaxation review](https://arxiv.org/abs/1603.06452). The bound leaves the higher coefficients open and cannot discriminate proposals agreeing to this order.

Run `python check.py` (NumPy). The test uses the full zero-magnetization space at small sizes, groups numerically degenerate eigenvalues and projects the initial vector onto each whole group. It checks the local commutator coefficients and the energy identity. The finite-size results illustrate the argument only.
