# From the H13 energy theorem to the H3 trial condition

This proof uses the stated theorems of the public Lean sources at [commit a1992a2](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824). The line numbers below refer to that revision. Section 4 extends the sector formulation by a finite-dimensional argument.

## 1. Identical physical conventions

The declarations in [H3, Hubbard.lean, lines 7–144][d3] and [H13 upper, Hubbard.lean, lines 9–146][d13] agree line for line. In particular, for $m\ge 0$,
$$
L=4(m+1),\qquad V=L^2=16(m+1)^2,\qquad
n=7(m+1)^2,\qquad N=2n=7V/8 .
$$
Here $n$ is the count **per spin** and $N$ is the total count. These sizes exhaust the square tori at exact filling $7/8$. Indeed $7L^2/8\in\mathbb Z$ implies $8\mid L^2$ and hence $4\mid L$. In particular $N$ is even.

Both use the same occupation basis, ordered by site and then spin, and annihilation sign given by the parity of the occupied modes of smaller rank. Both Hamiltonians at $s=1$, $U=8$ are
$$
H=-\sum_{\langle x,y\rangle,\sigma}
(c_{x\sigma}^\dagger c_{y\sigma}+c_{y\sigma}^\dagger c_{x\sigma})
+8\sum_x n_{x\uparrow}n_{x\downarrow}.
$$
The displayed sum counts each undirected nearest-neighbor bond once. In the sources the hopping term sums over ordered sites with one term per direction, with periodic ring steps on either axis. There is no chemical potential term or constant energy shift. Both sources define a normalized real ground state by minimization over real unit vectors in the same sector $N_\uparrow=N_\downarrow=n$.

## 2. Trial implication with a strict energy margin

**Lemma.** For any $a\in\mathbb R$, the H13 proposition $\mathrm{EnergyUpperBound}(8,a)$ implies the H3 proposition $\mathrm{Trial}(e)$ for every $e>-a$.

**Proof.** The [H13 definitions, lines 149–161][e13] give, for every $\epsilon>0$, an $m_0$ such that for every $m\ge m_0$ and every normalized real minimizer $\psi_m$ in the balanced sector,
$$
\frac{\langle\psi_m,H\psi_m\rangle}{V}\le -a+\epsilon .
$$
That quantifier ranges over all sufficiently large sizes, even if a construction inside the proof was first carried out on a subsequence. Take $\epsilon=e+a>0$.

For each of those $m$, at least one such $\psi_m$ exists. The sector contains the configuration occupying the same $n$ sites with both spins because $0\le n\le V$. A real continuous quadratic form achieves its minimum on the nonempty compact unit sphere. This is also [H13, Solution.lean, lines 2869–2914][exist13], including the count bound.

Extend $\psi_m$ by zero to the real Fock space, calling the resulting vector $u_m$. The two count operators act on each occupied basis vector in its support by $n$, so $u_m$ is in $\mathrm{InSec}(n,n)$. Its norm is one. The full inner product with $H$ agrees with the original sector expectation by deleting the zero entries. In the H3 source this is [toV, expectation_eq, inSec_toV and ground_norm, lines 1315–1364][embed3]. Also [Hop at line 521][hop3] is the operator for the matrix used above, and [Vol at lines 827–830][vol3] is the positive real number $V$. Hence
$$
\|u_m\|=1,\qquad
N_\uparrow u_m=N_\downarrow u_m=n u_m,\qquad
\langle u_m,H u_m\rangle\le e V .
$$
This is precisely [HB.An.Le at lines 1714–1715][le3] at the arguments in [HB.Trial at lines 2696–2698][trial3]. The trial vector may vary with $m$ and only its existence is required. This proves the lemma.

The [H13 energy theorem at line 34888][thm13] supplies $a=3606723/5000000$. Choosing the fixed tolerance $3/5000000$ gives
$$
e=-\frac{3606723}{5000000}+\frac{3}{5000000}
=-\frac{11271}{15625}=-0.721344.
$$
This step does not assert the finite-size bound $-0.7213446$ with zero tolerance. The chosen tolerance is independent of any precision requested later in the pair-density estimate.

## 3. Consequence for an upgraded certificate

For the above $e$, [HB.An.analysisE, lines 3625–3644][analysis3] applies to the proved trial proposition. Its [conclusion at lines 2690–2695][trial3] says that failure of $\mathrm{PairCeiling}(8,B)$ with $B\ge0$ would yield $\mu$ and a functional $\omega$ satisfying $\mathrm{St}(8,\mu,\omega)$,
$$
-8\omega(\mathrm{hopWord})+8\omega(\mathrm{docWord})\le e,\qquad
0\le\omega(\mathrm{pairWord}),\qquad B<2\omega(\mathrm{pairWord})^2 .
$$
In particular, if a finite certificate proves $\omega(\mathrm{pairWord})\le t$ for **all** such $\mu,\omega$ with $t\ge0$, then $B=2t^2$ is valid by [HB.Ct.ceiling_ofE, lines 7124–7129][ceiling3]. The finite step must establish its own improved conclusion at this energy. Feeding a stronger energy estimate to the original final theorem alone would leave its old numerical conclusion unchanged.

The resulting [PairCeiling definition, lines 121–124 of H3, Hubbard.lean][d3] is uniform in every normalized real balanced ground state. Its pair-density observable is $O=Q^\dagger Q/(32V^2)$, with $Q$ the ordered-bond d-wave annihilation sum. Indeed $Q=4\sqrt{2}\sum_x\Delta_x$, so $\langle O\rangle=V^{-2}\sum_{x,y}\langle\Delta_x^\dagger\Delta_y\rangle=P_L$. The normalization appears in the same file at lines 86–89 and 106–108.

## 4. Every ground state at fixed total particle number

We show that at each admissible size, the maximum of $\langle O\rangle$ on the complex ground space at fixed total $N$ equals the maximum over the normalized real balanced minimizers used in H3. This treats degeneracies, coherent superpositions and complex coefficients without a spin-singlet assumption on the ground state.

Let $\mathcal G$ be the lowest-energy eigenspace of $H$ at fixed total $N$, and let $\Pi$ be its orthogonal projection there. Define
$$
S^+=\sum_x c^\dagger_{x\uparrow}c_{x\downarrow},\qquad
S^-=(S^+)^\dagger,\qquad S^z=(N_\uparrow-N_\downarrow)/2.
$$
The canonical anticommutation relations give $[S^+,S^-]=2S^z$ and $[S^z,S^\pm]=\pm S^\pm$. The hopping sums over spin and is spin invariant. Explicitly, $[S^+,c_{x\uparrow}]=-c_{x\downarrow}$ and $[S^+,c^\dagger_{x\downarrow}]=c^\dagger_{x\uparrow}$, with the two other single-mode commutators zero, so the hopping contributions cancel. The interaction at a site equals $n_x(n_x-1)/2$ times $8$, with $n_x=n_{x\uparrow}+n_{x\downarrow}$, and commutes with spin. The same commutator rules give
$$
[S^+,c_{x\uparrow}c_{y\downarrow}-c_{x\downarrow}c_{y\uparrow}]=0 .
$$
The lowering commutator vanishes by exchanging spins, and each term has zero $S^z$ charge. Thus $H$ and $O$ commute with $S^\pm,S^z$. The spin generators preserve the total count, and the spectral projection $\Pi$ also commutes with them.

Consider the compression $\Pi O\Pi$ **on** $\mathcal G$. Its largest eigenvalue is the maximum of $\langle O\rangle$ over normalized vectors in $\mathcal G$. Its top eigenspace is invariant under the three spin generators. Choose a nonzero top eigenvector $v$ with definite $S^z=M$, possible since $S^z$ is Hermitian. The even count makes $M$ an integer. If $M>0$, then
$$
\|S^-v\|^2-\|S^+v\|^2=2M\|v\|^2>0 .
$$
Lowering gives a nonzero vector in the same top eigenspace with projection $M-1$. For $M<0$ the reverse inequality permits raising. Iteration reaches $M=0$. This argument uses the compression and does not assume $[H,O]=0$.

In the occupation basis $H,O,S^z$ have real entries. The ground projection is real as a spectral projection of a real symmetric matrix. A nonzero real or imaginary part of the balanced top vector, normalized, is therefore a real balanced vector in $\mathcal G$ attaining the same maximum. Its energy is the global minimum, so it is also a balanced minimizer. Conversely the existence of this vector shows that the sector minimum equals the global minimum, and every balanced minimizer is a global ground state. This proves equality of the maxima. Density matrices supported on $\mathcal G$ obey the same upper bound by convexity.

Consequently the certificate in Section 3 gives
$$
A=2\limsup_{L\to\infty}\sqrt{\sup_{\psi\in\mathcal G,\ \|\psi\|=1}P_L(\psi)}
\le 2\sqrt{B}=2\sqrt{2}\,t .
$$
The limit uses exact filling. The result concerns ground states at fixed total count. A lowest-energy state selected by a separate polarization constraint can have higher energy and is outside this statement unless it also minimizes globally. No argument here establishes nonzero pair order.

[d3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Hubbard.lean#L7-L144
[d13]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-upper/Hubbard.lean#L9-L146
[e13]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-upper/Hubbard.lean#L149-L161
[exist13]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-upper/Solution.lean#L2869-L2914
[embed3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L1315-L1364
[hop3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L521
[vol3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L827-L830
[le3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L1714-L1715
[trial3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L2690-L2698
[thm13]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-upper/Solution.lean#L34888
[analysis3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L3625-L3644
[ceiling3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L7124-L7129
