# Methods for the three-start calculation

[Main results](README.md) · [Arithmetic certificate](CERTIFICATE.md) · [Optimizer](h9.py) · [Measurements](observe.py) · [Phase calculation](phase.py)

## Trial states and seeds

Coordinates are integers $x,y=0,\ldots,15$. $T$ is minus the undirected nearest-neighbor adjacency on the periodic square. $D$ has horizontal entries $+1$, vertical entries $-1$ and all others zero. Use the canonical change of variables
$$
 a_i=c_{i\uparrow},\qquad b_i=c_{i\downarrow}^\dagger .
$$
The particle-hole vacuum has all physical down spins filled. Put $V=L^2$, $m=112$. Occupy $V$ orbitals in $2V$ modes, with real orthonormal columns $W$. Project the determinant onto $N_a=m$. Since $N_a+N_b=V$ the resulting state has $m$ particles of each physical spin. The auxiliary one-body Hamiltonian used for the seeds is
$$
 \mathcal H=
 \begin{pmatrix}
 T+C f-M g-\mu I & \Delta D\\
 \Delta D & -T-C f-M g+\mu I
 \end{pmatrix},
 \quad
 f_i=\cos(2\alpha_i),\quad
 g_i=(-1)^{x_i+y_i}\cos\alpha_i,\quad
 \alpha_i=2\pi(x_i+1/2)/16 .
$$
Here $f,g$ in the matrix mean diagonal matrices. $M,C,\Delta$ label the initial fields only. The charge period is 8 and the spin envelope changes sign on a translation by 8 perpendicular to the stripes. The pairing field has $d_{x^2-y^2}$ signs.

| Seed | $M$ | $C$ | $\Delta$ | $\mu$ | $\lvert\rho(q_c)\rvert$ | $\lvert S^z(q_s)\rvert$ | $Q$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Stripe | 3 | −0.6 | 0 | −0.79364445 | 0.10756641 | 0.24543000 | 0 |
| Uniform paired | 0 | 0 | 0.06 | −0.22323551 | $<10^{-15}$ | $<10^{-15}$ | 0.00750360 |
| Coexisting | 3 | −0.6 | 0.25 | −0.80239809 | 0.09963217 | 0.23919016 | 0.00717768 |

The one-point Fourier sums divide by $V$. The wave vectors are $q_c=(\pi/4,0)$ and $q_s=(7\pi/8,\pi)$. These are direct measurements after the projection. For the stripe, $\mu$ bisects the gap above the 112th physical up-spin level. For paired starts we solve for mean $N_a=m$ before projection, using the negative-energy eigenspaces. The code checks the eigenvalue split. The fields were chosen for visible order in the starting states. The two paired seeds use different field strengths and give similar initial values of $Q$. No source fields occur in the physical energy or its gradient.

### Real row transform

Let $b_0=L/2$, $n=2L$. We keep all $x$ and both row parities $s=y\bmod2$ in each block. The normalized basis vector for $(x,s)$ vanishes on other $x$ or other parities. On the indicated parity the row functions, each divided by $\sqrt{b_0}$, are
$$
 1,\quad \sqrt2\cos(2\pi ky/L),\quad \sqrt2\sin(2\pi ky/L)
 \ \ (1\le k<L/4),\quad (-1)^{\lfloor y/2\rfloor}.
$$
Together they give an orthonormal basis on both sublattices. Vertical adjacency is $2\cos(2\pi k/L)$ times the parity swap, with $k=L/4$ for the last function. The spinor blocks then have $2n$ rows and $n$ occupied columns. Equal cosine and sine blocks and decoupled terminal parity sectors are preserved by the seeds and updates in exact arithmetic. The code works in this symmetry-restricted family even at level 2. This permits all physical positions and periodic bonds in the measurement and uses no cluster truncation. It singles out an orientation and a two-row repeat along the stripes. Rotated stripes, diagonal stripes and unrestricted incommensurate states are outside this comparison.

## Number projection and optimization

For $z$ on the unit circle define
$$
 Z_z=\operatorname{diag}(zI,I),\quad
 M_z=W^T Z_zW,\quad
 X_z=Z_zW M_z^{-1},\quad R_z=X_zW^T .
$$
The transition convention is $R_{\alpha\beta}=\langle d_\beta^\dagger d_\alpha\rangle_z$ with $d=(a,b)$. For any observable $O$ commuting with $N_a$ and $N_a+N_b$,
$$
 \langle O\rangle_{m}=\sum_z w_z\langle O\rangle_z,\qquad
 w_z=\frac{z^{-m}\det M_z}{\sum_{z'}(z')^{-m}\det M_{z'}} .
$$
There are 257 uniformly spaced roots of unity. In the unnormalized numerator and denominator each polynomial has degree at most $V=256$. The finite sum therefore extracts the coefficient exactly in exact arithmetic, even for $H^2$. An odd count avoids the only possible singular point on the circle, $z=-1$. The real code adds complex conjugates by taking twice the real part for each nontrivial representative. Locally diagonalizing $W_a^T W_a$ gives the factors $1-p_i+zp_i$ of $\det M_z$. The projection probability is the denominator divided by the number of roots.

Use
$$
 h=\operatorname{diag}(T,-T),\qquad
 H'=d\Gamma(h)-U\sum_i n_{ai}n_{bi}+Um .
$$
The difference between $H'$ and the physical Hamiltonian is $U(m-N_a)$, which vanishes on the projected sector. Since $H$ conserves that sector, the projected second moments agree too. With $R_{ij}$ the site block in the two particle-hole modes,
$$
 E_z=\operatorname{tr}(hR_z)-U\sum_i\det R_{ii}+Um,\quad
 F_z=h-U\bigoplus_i\operatorname{adj}R_{ii},\quad E=\sum_z w_z E_z .
$$
All $E$'s here are total energies. The matrix $F_z$ represents the differential $\mathrm{d}E_z=\operatorname{tr}(F_z\,\mathrm{d}R_z)$.

For a variation in the bra columns, direct differentiation gives $\mathrm{d}R_z=X_z\,\mathrm{d}W^T(I-R_z)$ and $\mathrm{d}\log\det M_z=\operatorname{tr}(\mathrm{d}W^T X_z)$. The real ket contributes the same differential after summation. Thus the tangent half-gradient of the total energy is
$$
 g=(I-WW^T)\sum_z w_z\left[(I-R_z)F_z X_z+(E_z-E)X_z\right].
$$
The full differential is $2\operatorname{tr}(g^T\,\mathrm{d}W)$ in horizontal directions. The code evaluates the same expression after cancelling the constant $Um$.

At level 1 the four real generators are $h$, the coefficient matrices of $M,C,\Delta$ in $\mathcal H$. Form $V_j=(I-WW^T)A_jW$ for these generators and solve
$$
 \sum_j(\langle V_i,V_j\rangle_F+0.001\delta_{ij})c_j=\langle V_i,g\rangle_F .
$$
The update direction is $G=\sum_j c_j V_j$. At level 2 set $G=g$. Replace $W$ by the orthonormal columns from blockwise QR of $W-\eta G$. The two levels differ in allowed directions per step, with a nested update space. Repeated level-1 updates are not assumed to live on a four-parameter manifold. Each step uses one gradient on the same projection grid. Endpoints and measured starts receive the same additional evaluations in each branch. The main run has 12 level-1 updates then 48 level-2 updates with $\eta=0.06$. Control schedules are given in the [main note](README.md).

## Variance

At fixed fugacity, $R^2=R$ though $R$ need not be Hermitian. Write $J=I-R$. Normal ordering relative to the transition determinant gives
$$
 \langle (H')^2\rangle_z=
 E_z^2+\operatorname{tr}(F_z J F_z R)
 +U^2\sum_{ij}\det R_{ij}\det J_{ji}.
$$
A direct way to check the identity is to choose dual occupied and empty bases that diagonalize the idempotent $R$. The normal-ordered scalar is $E_z$. Single substitutions of an occupied orbital give $F_z$, hence the trace. The residual interaction maps occupied pairs to empty pairs through the onsite pair projectors. Contracting a pair between sites $i,j$ antisymmetrizes the two propagators to a determinant, for both occupied and empty pairs. Each unordered onsite pair occurs once, so there is no extra factor of two. Different substitution ranks cannot contract to a scalar. The identity then transforms back by the biorthogonal change of basis. [The small Fock test](check_fock.py) evaluates $\|H\psi-E\psi\|^2$ directly as a separate check.

Finally $v=[\sum_z w_z\langle (H')^2\rangle_z-E^2]/V$. Subtracting the square **after** projection retains the variation of $E_z$ with $z$. For the phase experiment the same calculation is applied to the transition between the selected bra and the unprojected ket. That bra already has exactly $m$ particles of type $a$. [phase.py](phase.py) changes the first and second moments separately before forming the variance.

## Charge, spin and pair measurements

At a node put
$$
 A_{ij}=\langle c_{i\uparrow}^\dagger c_{j\uparrow}\rangle_z,\quad
 B_{ij}=\langle c_{i\downarrow}^\dagger c_{j\downarrow}\rangle_z,\quad
 C_{ij}=\langle c_{i\uparrow}^\dagger c_{j\downarrow}^\dagger\rangle_z,\quad
 F_{ij}=\langle c_{j\downarrow}c_{i\uparrow}\rangle_z .
$$
In block notation these are $R_{aa}^T,I-R_{bb},R_{ba}^T,R_{ab}$, respectively. The $F$ here denotes a pair contraction, separate from the orbital gradient matrix above. For equal spins use $\langle n_i n_j\rangle_z=A_{ii}A_{jj}+A_{ij}(\delta_{ij}-A_{ji})$ and the corresponding down expression. For opposite spins use $\langle n_{i\uparrow}n_{j\downarrow}\rangle_z=A_{ii}B_{jj}+C_{ij}F_{ij}$. For transverse spin,
$$
 \langle S_i^+ S_j^-\rangle_z=A_{ij}(\delta_{ij}-B_{ji})-C_{ij}F_{ji} .
$$
Adding the spin-reversed term with weight $1/2$ for each transverse term and adding the longitudinal term gives $\langle\mathbf S_i\cdot\mathbf S_j\rangle_z$. Charge uses $n_i-7/8$. For any projected site matrix $K$ our structure factor is $V^{-1}\sum_{ij}e^{-iq(r_i-r_j)}K_{ij}$. The CSV momenta $(n_x,n_y)$ are in units of $2\pi/16$. The charge and spin spectra retain the ordered one-point contribution.

The [collection](https://openrsi.foundation/openrsi-physics/hubbard-2d/) uses
$$
 \Delta_i=\frac{1}{4\sqrt2}\sum_jD_{ij}(c_{i\uparrow}c_{j\downarrow}-c_{i\downarrow}c_{j\uparrow}),\qquad
 P=V^{-2}\sum_{ij}\langle\Delta_i^\dagger\Delta_j\rangle .
$$
Use the site-resolved normal subtraction of [Huang #9337](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337). For ordinary matrix multiplication and pointwise product $\circ$ let
$$
 T(A,B)=A\circ(DBD)+(AD)\circ(DB),\quad
 \mathcal N(A,B)=[T(A,B)+T(B,A)]/32,\qquad
 f_i(F)=\sum_jD_{ij}(F_{ij}+F_{ji}).
$$
Then the projected raw paired matrix and the connected one are
$$
 K=\sum_z w_z[\mathcal N(A_z,B_z)+f(C_z)f(F_z)^T/32],
 \qquad K_c=K-\mathcal N\left(\sum_z w_z A_z,\sum_z w_z B_z\right).
$$
The quadratic background uses the **projected** one-body matrices. Translation averaging precedes neither multiplication. We average $K_c$ over all origins and the 159 displacements of minimum-image squared length at least 32 for $Q$. The stored raw and connected pair spectra have the same $1/V$ normalization as charge, so the zero-momentum raw entry equals $VP$.

## Checks and limitations

- [check_fock.py](check_fock.py) expands the state on a periodic $4\times4$ square with $2+2$ particles. Each of the 14,400 coefficients is a Slater minor times the down-hole sign. The code applies the physical hopping and repulsion, computes spin and pair Gram matrices by acting with creation and annihilation operators, and reverses the sign of the selected component in one example. The largest tested absolute disagreement in the two unmodified examples is $7.12\times10^{-12}$ or less, and in the phase-flipped example below $8.0\times10^{-12}$. Directional finite differences agree with the projected gradient to $4\times10^{-9}$. These are numerical spot checks.
- [check_integer.py](check_integer.py) compares the integer polynomial construction to two small physical Fock calculations before the large-state certificate. Energy differences were below $1.2\times10^{-16}$, and the phase-slope check differed by less than $4\times10^{-17}$.
- [audit.py](audit.py) rescales the $a$ rows by a positive number and reorthonormalizes. This changes the unprojected fugacity but multiplies the desired component by a common scalar. Repeating with 263 Fourier roots tests the contour and the accumulation. On all main checkpoints and three sets of final control states the maximum difference over the compared scalar observables and momentum grids was $2.51\times10^{-12}$. The maximum residual of the block symmetry check was below $1.3\times10^{-15}$. The program checks step counts, monotonicity to roundoff, crossing steps, seed order and spectrum completeness. [The audit table](checks.csv) records these tests.
- Each measurement checks $\sum_q S(q)/V=3(\rho-2d)/4$, the longitudinal counterpart $(\rho-2d)/4$, the charge mean $\rho+2d-\rho^2$, zero charge and longitudinal spin at zero momentum, both populations, and $e=k+8d$. Here $d$ is double occupancy per site. These are internal consistency checks and do not enclose the arithmetic error.
- The enclosure in [CERTIFICATE.md](CERTIFICATE.md) is independent of the floating-point quadrature. It applies to the 12 frozen trial states, using a mathematical correction to one orbital set for the exact one-body invariance. No stochastic error bars, thermodynamic extrapolation, energy-variance fit or exact ground-state ordering is inferred.
