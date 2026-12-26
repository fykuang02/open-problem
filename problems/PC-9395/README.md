# PC-9395 · Where cubic dipoles order in unrestricted product theory

**Setting and results.** Use the unit simple cubic lattice, quantization axis $z$, an even periodic real-space box, the spherical zero mode specified below, and a synthetic cycle of $q\ge5$ levels. Keep the neighbor-only synthetic swap of [Dasgupta et al., Eq. (1)](https://arxiv.org/pdf/2307.16269), with full real-space dipoles. Here are results with different scopes.

* For product states with **no imposed cell**, the zero-temperature loss of uniformity occurs continuously at the explicit threshold
$$
 J_c=\frac{g}{q}\cot^2(\pi/q),\qquad
 g=-\min_k C_3 D(k)>0 . \tag{1}
$$
The soft wave vector is $(\pi,\pi,0)$ for $C_3>0$ and $(0,0,\pi)$ for $C_3<0$. The usual cubic bipartition $(\pi,\pi,\pi)$ misses both. The first perturbation can have a combined half-ring and lattice translation symmetry for even $q$. I give the exact product optimum at $J=0$ and a finite-temperature stability test.
* For the **interacting quantum Gibbs state**, a bound on exchange structure weight in negative Fourier modes holds without factorization. It does not prove a Bragg peak. The product threshold is not asserted to be the full quantum phase boundary.

## 1. Dipolar convention and axis selection

For $R\ne0$ put $D_R=(|R|^2-3R_z^2)/|R|^5$. Use its Gaussian Abel Fourier sum $D(k)$, with $D(0)=0$ by cubic symmetry, sampled at torus momenta. Invert this discrete Fourier array for the periodic pair couplings. Its onsite entry vanishes since summing the three axis permutations gives zero pointwise and the momentum grid is cubic. The same symmetry gives $D(\pi,\pi,\pi)=0$. A different demagnetizing convention can change the uniform term. We exclude $C_3=0$.

For completeness the scalar extremum calculation follows. It is related to the classical cubic dipole problem of [Luttinger and Tisza](https://doi.org/10.1103/PhysRev.70.954) and [Giuliani's lattice dipole analysis](https://arxiv.org/abs/0803.3576). Here the dipolar axis is fixed and both signs of the scalar coupling matter. Write $p=(k_x,k_y)$ and $z=k_z$. For $p\ne0$ the layer at nonzero integer height $m$ has transverse transform
$$
 -2\pi\sum_{G\in2\pi\mathbb Z^2}|p+G|e^{-|p+G||m|}.
$$
This follows from $D_R=-\partial_{R_z}^2 |R|^{-1}$ and the two-dimensional Coulomb transform at nonzero height. After summing layers the contribution at each modulus $a>0$ is
$$
 -4\pi a\,\Re\frac{e^{-a+iz}}{1-e^{-a+iz}},
$$
strictly minimized at $z=0$ and maximized at $z=\pi$. At $p=0,\ z\ne0$ take the continuous transverse limit, dropping the zero-modulus term. Do not use this continuation at the origin.

Conversely at any fixed $z$, the longitudinal transform for a nonzero transverse lattice displacement $u$ is
$$
 2\sum_{h\in2\pi\mathbb Z}(z+h)^2 K_0(|z+h||u|),
$$
with a zero term interpreted by continuity. This time the same derivative acts as the squared longitudinal wave number. These formulas agree with the Abel sum away from the origin. One way to see the summation convention is to take Fourier coefficients as distributions on the torus. The nonzero-height layer series defines an integrable function, since the $L^1(dp)$ norm of the layer is $O(|m|^{-3})$ by unfolding. The nonzero transverse columns also have summable $L^1(dz)$ norms $O(|u|^{-3})$ by scaling the Bessel integral. Adding the ordinary self-excluded zero layer or column gives the same Fourier coefficients. The sums are continuous away from zero by the geometric formula, or the periodized column formula interpreted through the same Fourier series. More explicitly, for the column expression at $z=0$ and $p\ne0$, the only potentially nonuniform term as $z\to0$ is $2 z^2\sum_{u\ne0}K_0(|z||u|)e^{ip\cdot u}$. It vanishes by differencing along a direction with nontrivial phase. Its absolute first-difference sum is $O(|z|+z^2|\log|z||)$ by monotonicity along rows and integrability of $K_0$ on the positive line. Gaussian Abel summation therefore gives the stated values.

As a function of $|u|^2$ the column coefficients are positive mixtures of Gaussians, by the integral representation of $K_0$. For each Gaussian the transverse transform, with the zero site subtracted, is the product of two positive Jacobi theta sums minus one. Each factor decreases strictly from momentum 0 to $\pi$ by the Jacobi product, since each phase-dependent factor is $1+2r\cos k+r^2$, $0<r<1$. All comparisons are absolutely summable for fixed $z$, including $z=0$ with the zero term omitted. Thus the transverse minimum is $(\pi,\pi)$ and maximum $(0,0)$. Combining the two comparisons gives the extremal vectors in §1, unique modulo reciprocal vectors. Neither is displaced by the spherical zero mode: the minimum is strictly below $D(\pi,\pi,\pi)=0$ and the maximum strictly above it. The numerical values in the specified units are about $-5.35358$ and $9.68744$.

## 2. Product energy and the zero-hopping state

For a pure onsite spinor $\psi$, use the bond coherence vector $a_\nu=\bar\psi_\nu\psi_{\nu+1}$ with cyclic synthetic index. Extend $a$ linearly to density matrices. The ordered real-space pair sum gives the exchange and its Hermitian conjugate once per unordered pair. With unitary Fourier transform and $M$ real sites, the product energy is
$$
 -2J\sum_{i,\nu}\Re a_{i,\nu} + \sum_k C_3 D(k)\|\widehat a(k)\|^2 . \tag{2}
$$
At $J=0$ every product has energy per site at least $-g/4$. Indeed $\sum |a_\nu|^2\le\sum p_\nu p_{\nu+1}\le1/4$, with $p_\nu$ the occupation. For the last inequality move all mass of two nonadjacent occupied vertices to whichever has greater occupied neighbor sum. This cannot lower the objective and ends on a clique, at most one edge. Take equal amplitudes on two adjacent levels and choose their relative sign at site $i$ to be $\exp(iQ\cdot i)=\pm1$, where $Q$ is the minimizing momentum. This saturates both inequalities. One can equally give half the mass to a center color and split the remaining half between its two neighbors, changing the center sign according to the same pattern. Thus two- and three-level localized products are exact minimizers in this variational class. For the conventional cubic checkerboard any two-sublattice product uses only the two zero eigenvalues, and gains no exchange energy at all.

## 3. A sharp inequality on the synthetic cycle

Let $a^0_\nu=1/q$ and $U=\sum_\nu|\psi_{\nu+1}-\psi_\nu|^2$. For normalized complex spinors,
$$
 \|a-a^0\|^2\le K_q U,\qquad K_q=\frac{\cot^2(\pi/q)}q . \tag{3}
$$
The constant is sharp and only the constant spinor attains equality. At fixed $q$ there is even a $b_q>0$ such that the right side can be reduced by $b_q U^2$.

To prove this, use $x=\sin^2(\pi/q)$, $c=1-2x>0$, $\delta_i=|\psi_i|^2-1/q$, $A=\sum\delta_i^2$, $S=\sum\delta_i\delta_{i+1}$. Direct expansion gives $\|a-a^0\|^2=S+U/q$. Write $u_i=|\psi_i|$, $D_0=\sum(u_{i+1}-u_i)^2\le U$. We need $S\le c D_0/(qx)$.

Split $\delta=l+h$ into the first Fourier harmonics $\pm1$ and the remaining modes, and put $B=\sum h_i^2$, $\Delta=c-\cos(4\pi/q)$. Then
$$
 S\le cA-\Delta B,\qquad
 4\sum F_i^2\le A/x-d_q B,\quad
 d_q=1/x-1/[4x(1-x)],
$$
where $F_i-F_{i-1}=\delta_i$ with zero mean. By summation by parts,
$$
 \begin{aligned}
 A^2&\le D_0\sum_i F_i^2(u_i+u_{i+1})^2\\
 &\le D_0\left[\frac4q\sum_i F_i^2+\frac23\sum_i\delta_i^3-\frac{A^2}{4}\right].
 \end{aligned}
$$
Indeed $\sum F_i^2(\delta_i+\delta_{i+1})=\sum\delta_i^3/3$ by telescoping cubes, and $\sum F_i^2(u_i-u_{i+1})^2\ge A^2/4$ by Cauchy–Schwarz using $\sum(u_i+u_{i+1})^2\le4$.

For $q\ge5$ the cubic moment of $l$ vanishes. The nonconstant part of $l^2$ has norm $\|l\|^2/\sqrt{2q}$ and $\max|l_i|\le2/q$ since the probabilities sum to one. Consequently
$$
 \sum\delta_i^3=3\sum l_i^2 h_i+\sum(\delta_i+2l_i)h_i^2
 \le 3 A\sqrt{B/(2q)}+(q+3)B/q .
$$
Absorbing the first term after multiplication by $2/3$ against $A^2/4$ costs $2B/q$. There is strict slack:
$$
 d_q+\Delta/(xc)-4
 =3/(4x)-1/[4(1-x)]+2/(1-2x)
 >3q^2/(4\pi^2)+3/2>2q/3.
$$
The final inequality follows by arithmetic-geometric means and $\pi^2<10$. Thus a small amount $\kappa_q A^2$ of the square can be retained by continuity in the absorption coefficient, giving
$$
 A^2\le D_0\left[\frac{1}{qx}(A+\Delta B/c)-\kappa_q A^2\right]. \tag{4}
$$
For $A>0$, put $y=\Delta B/c$. Then
$$
 \frac{cD_0}{qx}-S
 \ge c\frac{y^2+qx\kappa_q D_0 A^2}{A+y}.
$$
Since $y=O_q(A)$ and $D_0\le4q A$ by comparison with the constant amplitude, this is at least a positive $q$-dependent multiple of $D_0^2$. For $A=0$ the amplitude is constant. The extra term $c(U-D_0)/(qx)$ controls the phase contribution since $U\le4$. This proves the strengthened (3). The second-order expansion at $p_i=1/q+\epsilon\cos(2\pi i/q)$ with nonnegative amplitudes proves sharpness. Convexity and Jensen extend the strengthened inequality to mixed states, now with $U=2-2\sum\Re a_\nu$.

## 4. Global threshold, continuity and ordering vector

The constant spinor has energy $-2JM$. Since $D(0)=0$, we may replace $a$ by $a-a^0$ in the quadratic term. Equation (3) gives for any product, writing an overbar for the site average,
$$
 (E+2JM)/M\ge(J-g K_q)\overline U+g b_q\overline{U^2}. \tag{5}
$$
For $J\ge J_c$ this proves global minimality and uniqueness of the uniform onsite density matrix (the rank-one constant spinor). For $J<J_c$, take
$$
 \psi_{i,\nu}=\sqrt{1/q+\epsilon e^{iQ\cdot i}\cos(2\pi\nu/q)} .
$$
At quadratic order all varying coherence lies at $Q$ and (3) is sharp. Hence the energy per site relative to uniform is $-(J_c-J)A_q\epsilon^2+O_q((J+g)\epsilon^4)$ with $A_q>0$. The even expansion uses a one-site translation reversing the sign. For even $q$ this pattern is invariant under that translation combined with a half-ring shift, and occupies the whole ring for small amplitude. This is an instability of the extended state, without a supposition that the trial function is the exact minimum below threshold.

Taking $\epsilon^2$ a sufficiently small multiple of $(J_c-J)/g$ and combining with (5) gives a lowering of order $(J_c-J)^2/g$ and $\overline U$ of order $(J_c-J)/g$ for minimizing products close to the threshold. The constants may depend on $q$. The Fourier penalty above the minimum,
$$
 \sum_k(C_3 D(k)+g)\|\widehat{a-a^0}(k)\|^2,
$$
is $O_q(M(J_c-J)^2/g)$ by (5), whereas total squared coherence displacement is of order $M(J_c-J)/g$ by (2) and the energy gain. There is a positive spectral separation outside every fixed neighborhood of $Q$. In particular, near but off the origin, the two monotonicity tests give $D(\pi/2,\pi/2,0)\le D(k)\le D(0,0,\pi/2)$, strictly inside the extreme values. At the origin itself use the prescribed zero. Thus the varying coherence concentrates near $Q$. In particular $J_c/g=q/\pi^2+O(1/q)$, a large-ring result in this specified class.

## 5. Positive temperature and an unfactorized constraint

For product free energy, the uniform reference is the onsite Gibbs state $\rho_0$ of the hopping. The cost relative to this reference is $T\sum_i S(\rho_i\|\rho_0)$ plus the same exchange quadratic form of the differences. By Pinsker in natural logarithms and tracelessness,
$$
 S(\rho_i\|\rho_0)\ge\tfrac12\|\delta\rho_i\|_1^2
 \ge\|\delta\rho_i\|_{\rm HS}^2\ge 2\|\delta a_i\|^2 .
$$
Hence the reference is the unique product minimum for $T>g/2$. There is also an exact **local** test at any $T>0$. Let $w_m$ be the eigenvalues of $\rho_0$ in its eigenbasis and put
$$
 B(X)=\tfrac12\sum_{mn}|X_{mn}|^2\frac{\log w_m-\log w_n}{w_m-w_n}
$$
using $1/w_m$ at equality. The quadratic coefficient of the relative entropy is $B(X)$ by differentiation of the matrix logarithm. On the real space of traceless Hermitian variations let $R=\max_{X\ne0}\|a(X)\|^2/B(X)$. If $T>gR$ the state is locally stable, if $T<gR$ it is unstable at $Q$. This follows by diagonalizing the spatial form in real sine and cosine modes. At $J=0$, $R=1/q$, with a pure neighboring coherence attaining it. The local test does not locate a first-order change.

Finally consider the full periodic Hamiltonian. For $U_{i,\nu}=|\nu\rangle\langle\nu+1|_i$, set
$$
 w(k)=M^{-1}\sum_\nu\langle\widehat U_\nu(k)^\dagger\widehat U_\nu(k)\rangle .
$$
This is a probability law by Parseval. With the zero onsite coefficient in §1, exchange energy per site is exactly $\sum_k C_3D(k)w(k)$. The localized product trial in §2 has hopping energy zero on average. The exact free energy is at most $-g/4$ per site. Entropy per site is at most $\log q$ and the hopping energy is at least $-2J$. Consequently for $0\le u<1$,
$$
 \sum_{k:C_3D(k)<-ug}w(k)\ge
 \frac{1/4-(2J+T\log q)/g-u}{1-u}. \tag{6}
$$
This tests exchange correlations in the strong-coupling quantum system. It is useful when the numerator is positive, but permits diffuse scattering. It leaves the exact ordering transition, other axis orientations, frustrated phases and other sample shapes open.

## Reproduction

The [script](check.py) computes the two extrema by independent rapidly converging series, checks the sharp inequality and staggered trial curvature, and verifies the spectral normalization on a small quantum test. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
