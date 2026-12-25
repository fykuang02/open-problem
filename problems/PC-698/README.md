# PC-698 · Extensive multimode data that never share energy with the upper band

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-000698/)

**Partial result concerning the quantifier on preparations.** For any prescribed $0<\delta<10^{-2}$ one can fix positive pinning and a bounded i.i.d. continuous mass law for the unit-spring chain such that:

* All harmonic modes on the infinite line are almost surely exponentially localized.
* For each sufficiently small **fixed** $g=\beta\varepsilon>0$, almost surely for every sufficiently large length $N$ there are exactly periodic data at energy $N\varepsilon$, with zero initial displacements. Throughout their motion the fraction of harmonic energy above the lowest tenth of the modes is at most $\delta$. Moreover no set of at most $c(g)N$ modes can carry half the harmonic energy, uniformly in time, for a positive $c(g)$.
* At the chosen initial phase all energy is harmonic. Thus the leakage bound also holds as a fraction of the conserved total energy, and initial multimode occupation is extensive in this quantitative sense.

Consequently a finite relaxation-time law based only on $g$ for all multimode preparations fails. The construction uses a dilute set of **locally strong**, phase-correlated oscillations. It has small mean energy, a small nonzero permitted out-of-band fraction and a fixed disorder law with a spectral gap. It gives no typical relaxation time for random phases, strictly band-supported initial data, or uniformly small local nonlinearities. It does not decide a positive thermalization threshold or the continuation of the three measured power laws in those ensembles.

See [the FPUT review](https://arxiv.org/abs/2603.23347) for the scaling problem and [Beletsan, #5427](https://github.com/ikapral/pc-698/blob/55839a5e5def53191297a804053b606bd5607114/RESULT.md) for a finite resonant channel under different parameters. The dynamical method is continuation of multi-site oscillations from the decoupled limit, as in [Pelinovsky and Sakovich](https://pelinovsky.math.mcmaster.ca/PaperBank/KGlattice.pdf). The point here is a uniform construction at prescribed energy density with a quantitative harmonic-band and participation constraint. We give the needed estimates directly.

## Choice of chain

Take masses uniform on $[1,1.01]$ with probability $19/20$ and uniform on $[1.4,1.41]$ otherwise, independently. Call the latter sites heavy. With zero exterior displacements use mass coordinates $Q=M^{1/2}q$,
$$
 L=M^{-1/2}\operatorname{tridiag}(-1,b+2,-1)M^{-1/2},\qquad
 \ddot Q+LQ+\beta M^{-2}Q^{\circ3}=0 .
$$
The energy is the sum of $\|\dot Q\|^2/2$, $Q^TLQ/2$ and $\beta\sum Q_i^4/(4m_i^2)$. The modal energies are the harmonic terms in an eigenbasis of $L$.

The spectrum lies in $[b/1.41,b+4]$. Also $L=bM^{-1}+B$ where $0\le B\le4I$. For large $b$, the lowest cluster therefore has the same dimension as the heavy-site space. Writing $P$ for the cluster projection and $P_H$ for the coordinate projection onto heavy sites, $\|P-P_H\|\le C/b$ with an absolute constant. Indeed apply the resolvent identity on a fixed contour separating the two intervals for $M^{-1}$ to $L/b$ and $M^{-1}$. Almost surely eventually the number of heavy sites is between $.04N$ and $.06N$. In particular all low-cluster modes lie within the first tenth.

### Localization verification

Here are details to ensure this choice meets the infinite-chain condition. For a finite interval let $G(E)=(K-EM)^{-1}$ where $K$ is the tridiagonal stiffness. For any $E$ in the above range, conditioning on all but one mass gives
$$
 \sup_{a\in\mathbb R}\mathbb E|a-E m_i|^{-1/2}\le C/\sqrt b=\rho<1
$$
by bounded density on a bounded interval. Increase $b$ as necessary. By the Schur complement at $i<j$, $G_{ij}$ is $G_{ii}$ times the right minor inverse entry at $(i+1,j)$, and $G_{ii}$ has the displayed conditional form before the absolute half-power. Iteration gives $\mathbb E |G_{ij}|^{1/2}\le\rho^{1+|i-j|}$, also for every subinterval. Determinants vanish only on null sets for fixed $E$.

Write $u_l=M^{1/2}q_l$ for unit eigenvectors at $E_l$. For $i<j$ the ratio $q_l(j)/q_l(i)$ equals the right minor entry at $(i+1,j)$ evaluated at $E_l$ when the denominator is nonzero, almost surely. Simplicity follows from the nonzero off-diagonal Jacobi entries. A zero at an interior site would require a common eigenvalue of two independent minors, of probability zero by conditioning and the determinant polynomial. For the change of variables in $m_i$ one may fix minors having disjoint spectra, which also excludes such zeros for all $m_i$. Differentiation of $Kq_l=E_l M q_l$ yields
$$
 |\partial_{m_i}E_l|=E_l |u_l(i)|^2/m_i .
$$
For fixed $E$ off the minor spectra at most one value of $m_i$ can give that eigenvalue by the scalar Schur equation. Hence conditional substitution in the sum over eigenvalues, with bounded mass ratios and density, gives
$$
 \mathbb E\sum_l |u_l(i)|^2
    |u_l(j)/u_l(i)|^{1/2}
 \le C\int_{b/1.41}^{b+4}\rho^{j-i}\frac{dE}{E}\le C'\rho^{j-i}.
$$
The reversed estimate follows from the left minor. Adding bounds the expectation of $\sum_l|u_l(i)u_l(j)|$ by the same exponential up to constants, since on ratios at most one the half-power dominates the first power.

Along finite intervals exhausting the line the kernels of $e^{-itL}$ converge for fixed $i,j,t$ by polynomial approximation on the common bounded spectrum. Fatou over rational times and continuity give $\mathbb E\sup_t|(e^{-itL})_{ij}|\le C\rho^{|i-j|}$. For each basis vector the time-uniform amplitudes thus have almost surely finite exponentially weighted absolute sum at any exponent below $-\log\rho$. Its orbit is precompact. To see pure pointedness directly, a continuous spectral component would still have a precompact orbit by projection, whereas time averages of squared amplitudes on every finite coordinate set vanish for that component by the spectral theorem and dominated convergence off the diagonal of an atomless product measure. Uniform finite-coordinate approximation then forces that component to vanish. Finally the eigenprojections are time Fourier averages and inherit the exponential bound on each column. Whole-line eigenvalues are simple since the Jacobi Wronskian of two square-summable solutions is constant and vanishes at infinity. This proves the asserted mode localization.

## Uniform periodic continuation

Set $Q(t)=\Omega v(\Omega t)/\sqrt\beta$, $\lambda=\Omega^{-2}$. We need
$$
 v''+M^{-2}v^{\circ3}+\lambda L v=0 .
$$
Let $f$ be the odd solution of $f''+f^3=0$ scaled to period $2\pi$ with $f'(0)>0$. Such scaling follows from the finite period integral and $a f(a t)$ invariance. It is positive on $(0,\pi)$ and antiperiodic at $\pi$. For any nonempty heavy subset $S$ and signs $\sigma_i$ take $w_i=1_{i\in S}\sigma_i m_i$. At $\lambda=0$ use $v=w f$.

On odd $\pi$-antiperiodic functions the two scalar linearizations $\partial^2$ and $\partial^2+3f^2$ have inverses from continuous functions to $C^2$ with bounded norms. Equivalently solve on $[0,\pi/2]$ with Dirichlet condition at zero and Neumann at $\pi/2$, then reflect. For the second equation the unique homogeneous solution up to scaling vanishing at zero is $f+t f'$ by scaling, and its derivative at $\pi/2$ is $(\pi/2) f''(\pi/2)\ne0$. The first equation is immediate.

Use site norms $\ell^\infty(C^2)$ and $\ell^2(C^2)$ and write $v=wf+u$. Apply the diagonal inverse to the negative of
$$
 \lambda L(wf+u)+M^{-2}(3wf u^{\circ2}+u^{\circ3})
$$
with products sitewise. The row and column absolute sums of $L$ are at most $C b$. Thus on an infinity ball of radius $C_0\lambda b$ the map sends the ball into itself and contracts by at least a factor two for $C_0$ large and $\lambda b$ sufficiently small, uniformly in all choices. The same Lipschitz bound holds in the square-sum norm there by the row and column test and the infinity bound on factors. Iterating from zero gives continuous dependence on $\lambda$ and
$$
 \|u\|_{\ell^2(C^2)}\le C\lambda b\sqrt{|S|}.
$$
Moreover at every phase $\tau$,
$$
 \|u(\tau)\|_2\le C\lambda b\sqrt{|S|}|f(\tau)|,\qquad
 \|u'(\tau)\|_2\le C\lambda b\sqrt{|S|}|f'(\tau)|.
$$
Indeed the value and derivative respectively vanish at the zeros of $f,f'$ by the imposed symmetries, and those zeros are simple.

## Fixing the density and enforcing multimode occupation

Choose $b$ first sufficiently large, then a fixed $\Omega_0$ sufficiently large compared to $\sqrt b$, so $C(1/b+b/\Omega_0^2)$ is as small as needed below. For $\Omega_0\le\Omega\le2\Omega_0$ the turning-point issue is handled by the two separate phase bounds. For either vector $Q,\dot Q$, the norm outside $P$ is at most $C(1/b+b/\Omega_0^2)$ times its norm. This follows by approximation by a scalar multiple of $w$ and $\|(1-P)w\|\le C\|w\|/b$. Zero vectors cause no exception. Since the condition number of $L$ is bounded by 2 for large $b$, the energy fraction outside $P$ is at most $C(1/b+b/\Omega_0^2)^2$, which can be made at most $\delta$.

Write $A=f'(0)^2/2$. Initially $Q=0$, so
$$
 \beta H=\Omega^4 A\sum_{i\in S} m_i^2(1+O(b/\Omega_0^2))
$$
with uniform relative error. Take $|S|=\lfloor gN/(4A\Omega_0^4)\rfloor$, which is extensive and available eventually for every sufficiently small fixed $g$. Even with relative error $1/10$ the energies at the two endpoints of the frequency interval straddle $gN$, using $1.4\le m_i\le1.41$ on $S$. Choose signs first, then apply continuity to achieve the prescribed energy exactly.

To choose the signs average over independent fair signs. The fourth-moment identity gives
$$
 \mathbb E_\sigma\sum_l|(u_l,w)|^4
 \le 3\sum_l\left(\sum_{i\in S} m_i^2|u_l(i)|^2\right)^2\le C |S|,
$$
where $u_l$ here denotes the harmonic eigenvectors. Fix a choice no worse than this mean. The squared projection of $w$ on any $k$ modes is then at most $C\sqrt{k|S|}$ by Cauchy–Schwarz. The two separate phase estimates imply that the fraction of harmonic energy on those modes is at most $C(\sqrt{k/|S|}+(b/\Omega_0^2)^2)$. Taking $k\le c(g)N$ with $c(g)>0$ sufficiently small proves the extensive participation statement. The number of repeated periods is unrestricted.

Run `python check.py` with NumPy for checks of the harmonic cluster separation, generalized eigenvalue derivative and fourth-moment estimate. The nonlinear construction is proved by contraction, independently of these diagnostics.
