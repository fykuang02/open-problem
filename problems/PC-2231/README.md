# Conserved inputs for two restricted split Lieb–Liniger preparations

For [PC-2231](https://openrsi.foundation/openrsi-physics/commons/p/PC-002231/) consider a balanced coherent split on a ring of length $L$. In units $2m=\hbar=1$ the interaction is $2c\delta$ per pair before the split and $2c'\delta$ for pairs in the same arm after it, $c>0,\ c'=c/2$. We use the quench and correlators of [Kaminishi et al.](https://arxiv.org/abs/1410.5576), (3)–(4), and [Mori et al.](https://arxiv.org/abs/1712.08790), Section 5.9.4:
$$
 C_L(x)=\langle\psi_L^\dagger(x)\psi_L(0)\rangle,\qquad
 C_{LR}(x)=\langle\psi_L^\dagger(x)\psi_R^\dagger(0)
                      \psi_L(0)\psi_R(x)\rangle .
$$

**Partial result.** For $N=2$, five probabilities and one inversion expectation determine both infinite-time correlation curves exactly for density matrices supported on the first three interacting pre-split modes of total momentum zero. For each finite $N\ge3$, we treat only real density matrices on two noninteracting momentum Fock states (all particles at zero momentum, or one each at $\pm2\pi/L$ and the rest at zero), reconstruct the preparation parameters from three conserved inputs and insert them into precomputed full energy blocks. A few-parameter ensemble for more general preparations, including the interacting pre-split ground state for $N\ge3$, remains open.

The two-particle construction interpolates the full spectral populations and keeps the reversal blocks. It includes the two-particle interacting ground state. For larger systems Eq. (4) reconstructs a real two-state preparation and reweights previously computed spectral data. The calculations below distinguish a numerical comparison of both curves for two particles from a calibration check for the larger systems.

## Coherence test and a symmetry input

The split sends each creation operator to the symmetric combination in the two arms. A sector with $M$ particles on the left has weight $w_M=2^{-N}\binom NM$. Conditional on the sector the coordinate wave function is unchanged, with its arguments assigned to the two species. Both observables preserve $M$, so coherences between distinct sectors can be dropped even at exact energy coincidences.

To make the symmetry test variable, also allow a preparation step with unknown probability $(1-s)/2$, $-1\le s\le1$, **independent of the initial spatial state**. In the sector $M=1$ multiply each nonzero left momentum component by the sign of that momentum, leaving the zero component and every other sector unchanged. This unitary phase operation commutes with post-split evolution. Ordinary coherent splitting corresponds to $s=1$. The step changes no diagonal momentum weights. Let $I$ invert all coordinates, $B$ project onto $M=1$ and nonzero left momentum. Our nonlocal conserved input is
$$
 q=\langle B I\rangle/w_1 .
$$
The initial families below are inversion even. On $B$ the sign operation anticommutes with inversion, giving $q=s\,\langle B\rangle/w_1$. If the denominator vanishes, the operation has no effect. No value of $s$ is supplied separately.

## Two particles — rational interpolation of the whole distribution

In the zero-momentum sector write the normalized spatial eigenfunction as $L^{-1/2}\phi(y_1-y_2)$. On even relative functions the half-energy operator is $-\partial_r^2+c\delta(r)$. Let $\lambda_i=k_i^2$, $i=0,1,2$ be its first eigenvalues, with real normalized $\phi_i$ and $b_i=\phi_i(0)$. They are simple. In fact $k_i\tan(k_iL/2)=c/2$ with $2\pi i/L<k_i<(2i+1)\pi/L$, and $\phi_i$ is proportional to $\cos(k_i(r-L/2))$ for $0\le r\le L$.

For either post-split strength $d=0,c'$ use eigenpairs $(t,\chi_t)$ of the corresponding even relative operator. In the free case take the constant and the normalized cosines, $t_n=(2\pi n/L)^2$. Subtracting the two weak eigenvalue equations gives
$$
 \langle\chi_t,\phi_i\rangle
   =(c-d)\chi_t(0)b_i/(\lambda_i-t).
$$
None of the denominators vanishes. If the pre-split density matrix is $R$ in the three-level basis, the conditional population at each such post-split energy is
$$
 p_d(t)=(c-d)^2\chi_t(0)^2
 \frac{A(t)}{\prod_{i=0}^2(\lambda_i-t)^2},\qquad
 A(t)=\sum_{i,j=0}^2 R_{ij} b_i b_j
       \prod_{\ell\ne i}(\lambda_\ell-t)\prod_{\ell\ne j}(\lambda_\ell-t).
 \tag{1}
$$
For the free levels the population refers to the whole reversal pair, unchanged by the optional preparation step. $A$ is a real polynomial of degree at most four. Thus measure just

* the three conditional probabilities of $|p_L|=2\pi n/L$ for $n=0,1,2$ in $M=1$,
* the two lowest zero-momentum interacting level probabilities in $M=2$.

These are expectations of fixed spectral projectors divided by known sector weights. The five arguments in (1) are distinct. Divide out the known factors and interpolate $A$ to recover **all** populations. This works for arbitrary complex coherences and mixtures in the stated subspace. In fact the imaginary antisymmetric part of $R$ is invisible. Exact physical inputs automatically give positive normalized distributions by (1). The interpolation need not be well conditioned for noisy data.

Write $P_j=p_{c'}(t'_j)$ and $Q_n=p_0(t_n)$. The ensemble is the following sector mixture.

* In either same-arm sector use the interacting mixture $P_j$.
* For one particle per arm use the zero pair with weight $Q_0$. For $n>0$ the block on $|(p,-p)\rangle,|(-p,p)\rangle$ with $p=2\pi n/L$ is
$$
 \frac{Q_n}{2}\begin{pmatrix}1&s\\s&1\end{pmatrix},
 \qquad s=\frac{q}{1-Q_0}
 \tag{2}
$$
when $Q_0<1$. The absent blocks need no parameter otherwise.

This is stationary. To compare to the exact $\sum_E P_E\rho_0P_E$, total momentum stays zero. The same-arm relative levels are simple. The even free cosine expands in the two reversal states with equal amplitudes, and the optional sign step gives their odd combination. Energy dephasing leaves these two alternatives intact in their common block, giving exactly (2). This proves equality on all sector-preserving observables without erasing the degenerate coherences.

Let $A_j(x)=\int_0^L\chi_{t'_j}(u+x)\chi_{t'_j}(u)\,du$ with periodic arguments and $p_n=2\pi n/L$. Direct contraction gives
$$
 LC_L(x)=\tfrac12\sum_j P_j A_j(x)+\tfrac12\sum_{n\ge0}Q_n\cos(p_n x),
$$
$$
 L^2 C_{LR}(x)=\tfrac12\left[Q_0+
          \sum_{n>0}Q_n(\cos(2p_n x)+s)\right].
 \tag{3}
$$
In particular erasing only the reversal coherences changes the scaled interference by $q/2$ at **every** separation and leaves the one-body curve unchanged. The symmetry input is operationally distinguishable from the other five.

## Restricted Fock-state calibration for $N\ge3$

For each $N\ge3$ choose the pre-split spatial state in the two-dimensional subspace spanned by the noninteracting momentum Fock states $A$ with all particles at momentum zero and $B_0$ with one each at $\pm2\pi/L$ and the rest at zero. Use any real density matrix
$$
 R=\begin{pmatrix}1-p&r\\r&p\end{pmatrix}.
$$
This restriction specifies a free-particle basis for the initial states. The Hamiltonians still have repulsive interactions. The benchmark does not cover the interacting ground-state quench of [Kaminishi et al.](https://arxiv.org/abs/1410.5576) for $N\ge3$. Use the same balanced splitter, optional sign step, and inversion input $q$. Two other conserved inputs suffice:

1. $u$ is the probability of zero left momentum conditional on $M=1$. The singleton samples the normalized pre-split one-body populations. The number operator is diagonal on Fock states, so $u=1-2p/N$.
2. $e$ is the expectation of the post-split Hamiltonian restricted to $M=N$, divided by $w_N$. With $H_{ij}$ the restriction of its quadratic form to $A,B_0$, one has
$$
 e=(1-p)H_{11}+pH_{22}+2rH_{12},\qquad
 H_{12}=2c'\sqrt{N(N-1)}/L .
$$
The off-diagonal value follows from annihilating two zero modes and creating the opposite pair in the two orders.

Thus $p,r$ are known and $s=q/(1-u)$ when needed. The three operators are fixed independently of the preparation. Constants like $w_N$ can be small. This calibration reconstructs the real preparation parameters and has no claim of compressing a general many-body density matrix.

For an explicit state-independent response calculation, let $V_M$ assign the spatial variables to the two arms in sector $M$, $U$ denote the sign operation, and $P_{ME}$ the **full** energy projection in that sector. Tabulate for each of the two basis states $i$, for $a=0,1$, the vectors $v_{iMEa}=P_{ME}U^aV_M |i\rangle$. Use the stationary ensemble
$$
 \sum_{M,E,a}w_M\frac{1+(-1)^a s}{2}
             \sum_{i,j=1}^2 R_{ij}|v_{iMEa}\rangle\langle v_{jMEa}|.
 \tag{4}
$$
The only variable coefficients are the three conserved-input functions above. Expanding the exact block average sector by sector gives identical coefficients and operators in every block, including accidental degeneracies. This is an analytic zero-error comparison for all $N\ge3$ in this family. It still requires many-body spectral data to evaluate the fixed tables.

For point correlations one may first smear, then remove the smearing. At fixed total momentum zero one-body densities are uniform within each sector. For the two-arm kernel, averaging the common position by translation invariance leaves a trace at a fixed relative coordinate of one cross pair. The squared norm of this trace is bounded by a constant times the norm squared plus kinetic form by one-dimensional Sobolev in the relative coordinate, with other variables as spectators. Off-diagonal traces satisfy Cauchy–Schwarz. The repulsive energy controls that form, so the block sums have summable bounds and continuous representatives at fixed finite $N$.

## Reproduction and errors

Run `python -I -B -X utf8 check.py` with NumPy and SciPy. [The script](check.py) compares (3) against explicit signed-momentum energy blocks for $N=2,L=2\pi$, three couplings, five density matrices including the pre-split ground state and complex preparations, and three symmetry weights. The maximum sampled error across the 45 cases and 91 separations was below $2\times10^{-9}$ for both scaled curves at a common cutoff of 80 levels per family. The largest observed shift from omitting coherence was about $0.407$. See [output](output.txt).

There is a separate analytic cutoff bound. Each conditional mean half-energy is at most $\lambda_2$ by quadratic-form ordering, since reducing the contact strength lowers the form, and the sign step preserves free energy. Thus either omitted probability is at most $\lambda_2/(2\pi\cdot80/L)^2$. The same bound applies to either scaled curve by (3), below $0.001$ here. This bound concerns the exact populations, separate from floating-point interpolation. The script also checks the Fock matrix element and input inversion for $N=3,4,7,11$. These last checks concern the calibration only. Equality of the larger-system curves within this two-state family follows analytically from (4).
