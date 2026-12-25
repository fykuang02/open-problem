# Infinite low-energy multiplicity visible in mixed clock and spin correlations

For [PC-2076](https://openrsi.foundation/openrsi-physics/commons/p/PC-002076/) I derive a finite-volume obstruction at the natural clock scaling. It rules out a compact heat operator even on the sector needed to reproduce certain mixed correlations. This is stronger than counting eigenvalues of the whole ladder. A theory with noncompact internal degrees of freedom is still possible.

The history representation and the diagonal ETH setting are taken from [Infinite temperature at zero energy](https://arxiv.org/pdf/2509.04410). The point here is that a whole subspace created by experimentally specified products has the same bounded energy form, despite the complicated Floquet action at the seam.

## A compression identity

Use clock labels $0,\dots,L-1$. Put $V_0=I$, $V_t=u_{t-1}\cdots u_0$, and absorb the chosen twist into the last gate. Conjugation by $\sum_t|t\rangle\langle t|\otimes V_t$ (taking its adjoint on the left) makes every forward hop trivial except the last, which carries the twisted Floquet product $W$. A phase gauge can first move a uniformly distributed twist to that link. For $W\psi_L=\psi_L$, the transformed zero-energy state is the constant clock vector times $\psi_L$.

Take $f\in C_c^\infty((a,b))$ nonzero, $0<a<b<c<d<1$. Normalize the lattice samples $f_t=f(t/L)$ by a common factor so $L^{-1}\sum_t |f_t|^2=1$. Let $F_L=\sum_t f_t c_t^\dagger c_t$ in this sector. This diagonal clock window is invariant under the dressing. Take **any** spin polynomial $B$ supported in the arc $(cL,dL)$. In the physical ground state $\Omega_L$, the vector $F_L B\Omega_L$ becomes
$$
 L^{-1/2}\sum_t f_t |t\rangle\otimes B\psi_L
$$
because every prefix on the support of $f$ misses the spin arc. No off-diagonal ETH or averaging over circuits is used.

Let $v_j=F_L B_j\Omega_L$, $G_{ij}=\langle v_i,v_j\rangle$, $T_L=L^2H$. The circle has unit circumference. Directly from the hopping form,
$$
 G_{ij}=\langle\psi_L|B_i^\dagger B_j|\psi_L\rangle,\qquad
 \langle v_i,T_L v_j\rangle=D_L G_{ij},\qquad
 D_L=\frac{L^2}{2L}\sum_t |f_{t+1}-f_t|^2
 \longrightarrow D=\frac{\int |f'|^2}{2\int |f|^2}.
$$
There is no seam term since the window vanishes there. These equations hold even if $B\psi_L$ spreads over the entire Floquet spectrum. The clock alone has energies $L^2(1-\cos(2\pi n/L))\to2\pi^2 n^2$ on the embedded channel, explaining the time scale.

For every $\tau>0$ and cutoff $\Lambda>D_L$, the mixed matrices obey
$$
 C_{ij}(\tau)=\langle v_i,e^{-\tau T_L}v_j\rangle,\quad
 C(\tau)\succeq e^{-\tau D_L}G,\qquad
 [\langle v_i,\mathbf 1_{[0,\Lambda]}(T_L)v_j\rangle]_{ij}
 \succeq(1-D_L/\Lambda)G .
$$
Apply scalar Jensen and the spectral Markov bound to **every linear combination** of the vectors. These are matrix inequalities even without operator convexity. The spin probes can also be centered in $\psi_L$ to remove a possible projection on the selected history.

## How many independent probes survive?

1. Suppose diagonal ETH means convergence to the tracial reduced state on each fixed block in the chosen bulk region, for this sequence of inputs. For fixed $K$, take centered Pauli $Z$s on $K$ consecutive sites there. Then $G\to I_K$. In fact all $4^K-1$ nonidentity Pauli words on the block work at fixed $K$. If the ETH convention controls only a named block, this step needs the window to precede that block with a nonvanishing scaled separation.

2. One can demand vanishing lattice wave numbers. On a block of $w_L$ sites about a bulk position choose spin smears
$$
 B_j=w_L^{-1/2}\sum_{s=1}^{w_L}g_j(s/w_L)
 (Z_s-\langle Z_s\rangle),
$$
where site labels are relative to the block and the $g_j$ are any countable orthonormal sequence of smooth real functions compactly supported in $(0,1)$. For local ETH choose $w_L\to\infty$ slowly with $w_L/L\to0$ such that the trace norm error of the block state is at most $w_L^{-2}$. Indeed for each fixed width $w$ there is a threshold beyond which this holds. Increase the thresholds strictly and take them at least $w^2$. For each fixed pair the uncentered product has operator norm $O(w_L)$, so the Gram error vanishes. Riemann sums give $G\to I_K$ for all fixed $K$. This is a mesoscopic spin test on a macroscopic clock window.

3. For genuinely macroscopic spin tests take a fixed subarc of $(c,d)$ with $w_L$ proportional to $L$. The conclusion holds if the connected diagonal spin covariance on this arc satisfies
$$
 \frac1{w_L}\sum_{r,s}g_i(r/w_L)g_j(s/w_L)
 \big(\langle Z_r Z_s\rangle_c-\delta_{rs}\big)\to0
$$
for each fixed pair. This is a sufficient quantitative thermalization hypothesis. It follows for example from a trace norm error $o(1/w_L)$ on that arc. Local ETH by itself does not justify summing errors over a macroscopic arc.

In any of these regimes suppose a continuum Hilbert space on the circle, with nonnegative scaled Hamiltonian $T$, reproduces the equal-time and positive Euclidean time correlators for the specified tests. The vectors representing them have Gram matrix $I$ and **every** finite span has heat compression bounded below by $e^{-\tau D}I$. If the heat operator were compact, its expectation on this orthonormal sequence would tend to zero. Equivalently, at every cutoff $\Lambda>D$ the spectral subspace of $T$ below or at $\Lambda$ must be infinite dimensional. Otherwise a sufficiently large span contains a unit vector orthogonal to it and the heat expectation would be at most $e^{-\tau\Lambda}$. The same argument applies to any subsequential joint limit. No interchange of a time derivative with the continuum limit is needed. If instead real-time correlations converge including at zero to those of the proposed theory, the associated positive scalar spectral measures converge weakly by their characteristic functions, which also gives the heat test.

## Example and reach

For $L=2d'$ take a nearest-neighbor staircase $U$ restricted to the first half, then its complex conjugate on the second half, with identity crossing gates. The maximally entangled state between corresponding sites of opposite halves is fixed by $U\otimes\overline U$. It has exactly tracial marginal on every contiguous block up to half the ring. Thus the selected state meets even the macroscopic covariance test inside one half. The example serves as a check of the selected-state assumption only. It does not assert ETH for every eigenvector of this specially paired circuit. Run **python -I -B -X utf8 check.py** with NumPy and SciPy. It uses random two-qubit gates at length ten and explicitly evolves all holonomy channels in imaginary time. The fixed finite window there illustrates the compression identity.

The result excludes a joint theory with compact finite-circle resolvent, in particular one with finite thermal trace, whenever it keeps the stated probes. Locality alone does not imply such compactness. The calculation leaves open a description with an extensive zero-cost internal sector, and the case in which one keeps only macroscopic smears while imposing just fixed-support ETH.
