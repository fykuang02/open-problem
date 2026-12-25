# PC-1568 · Finite-time moment propagation for periodic focusing NLS

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001568/) · [Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/5648#issuecomment-8011523332) · [Revision notes](revision.md)

**Partial result with reduced scope.** I use a generic polynomial moment propagation method on a spatial discretization of $i q_t+q_{xx}+2|q|^2 q=0$. On a fixed periodic domain, it gives the intensity law in the weak sense, the intensity and field correlations and the two corresponding Fourier spectra at any fixed finite time. For a random single-mode perturbation of a plane wave, the normalized fourth moment at $t=1/4$ lies in $[1.0588511873,1.0588511876]$. See the [calculation with separate numerical and spatial error bounds](ensemble.md).

**What the spectral argument achieves.** The joint law of the entire transfer matrix at one fixed base point provides an optional way to supply the initial data. A second optional representation closes the finite lattice equation in Laurent coefficients. Neither representation makes the time evolution linear. The direct computation can use only lattice field coordinates. This leaves open the requested method exploiting explicit time evolution of scattering data, and also the infinite-line and uniform-in-period questions. No finite moment closure, universal stationary limit or efficiency bound is asserted.

**Inputs and quantifiers.** Fix a computable period $P>0$ and a finite horizon. Take a homogeneous Borel law on periodic $H^1$ supported on a given ball. For a numerical procedure, require refinable joint mixed moments of initial point samples at computable positions, or the spectral input in [Appendix I](inverse.md). For an unbounded law assume $\mathbb E(1+\|q_0\|_{H^1})^8<\infty$ and access to the corresponding unnormalized restricted moments including the mass at each growing cutoff. The explicit tail estimates use a bound on that eighth moment. A finite list of low-order correlations alone does not supply these inputs.

**Context and credit.** [Congy et al.](https://arxiv.org/abs/2307.08884) and [Congy and El](https://arxiv.org/abs/2605.06306) study statistics via soliton gases. [Wahls and Poor](https://arxiv.org/abs/1402.1605) concern numerical nonlinear Fourier transforms. [Challenge #2917](https://github.com/OpenRSI-Foundation/physics-commons/issues/2917) distinguishes the field spectrum from the intensity spectrum. [Submission #5259](https://github.com/OpenRSI-Foundation/physics-commons/issues/5259) includes short-time Gaussian and special-ensemble results. The translated cosine ensemble here is non-Gaussian. The comparison with its own short-time expansion is derived separately.

## 1. Direct algorithm

Start with $v_j(0)=q_0(jh)$ for $h=P/N$, using cyclic indices, and use
$$
 \dot v_j=i\{\Delta_h v_j+|v_j|^2(v_{j+1}+v_{j-1})\},\qquad
 \Delta_h v_j=(v_{j+1}-2v_j+v_{j-1})/h^2 .
$$
In the real and imaginary parts this is a polynomial of degree at most three. The convergence theorem and all bounds below use the focusing Ablowitz–Ladik spatial approximation. The algebra for time stepping also works with any cubic polynomial field with a known trajectory bound.

For an observable polynomial $f$ in the grid field coordinates $X$, use the derivation $\mathcal D=\sum_l F_l\partial_{X_l}$, where $F$ is the polynomial field. The order-$n$ approximation to the backward transport by a single positive time step $\tau$ is
$$
 \sum_{j=0}^{n-1}\frac{\tau^j}{j!}\mathcal D^j f .
$$
Fix $R\ge1$ bounding every coordinate for all admissible trajectories. For $h\le1$ take a common upper bound using (M7) of [Appendix M](mesh.md). Set $\|f\|_R=\sum_a |f_a|R^{|a|}$, $d=\deg f$ and $\Lambda\ge\max_l \|F_l\|_R/R$. Differentiation of each monomial gives $\|\mathcal D f\|_R\le d\Lambda\|f\|_R$ and raises degree by at most two. The chain rule and Taylor's theorem with integral remainder along the exact solution bound the error by
$$
 \|f\|_R\frac{(\Lambda|\tau|)^n}{n!}\prod_{k=0}^{n-1}(d+2k).
$$
For constants the step is exact. Otherwise the ratio of successive bounds tends to $2\Lambda|\tau|$. Divide the requested horizon into $J$ steps making this strictly below one. Work backwards from the terminal observable. Recompute the current polynomial's degree and coefficient norm at each step and increase that step's order until its error is below the budget divided by $J$. Along any exact trajectory, the difference between each successive pair of approximate observable values on the matching time slices is bounded by that step's tolerance. Telescoping adds the errors. No assertion about convergence of a single Taylor series for long times is required.

Only the resulting initial polynomial needs to be averaged. For a polynomial with coefficient sum $L$, errors at most $\eta/(1+L)$ on each required moment induce error at most $\eta$. Mixed moments supply real-coordinate moments by expansion. One can use strict rational upper bounds for all constants and rational enclosure arithmetic for computable coefficients. On a fixed ball the finite polynomial can be approximated to any prescribed coefficient-norm tolerance. The special example instead computes the same Taylor jets on field coordinates as polynomials in an initial random phase, with a separate residual certificate that covers projection and arithmetic.

## 2. Optional spectral encodings

Use the Zakharov–Shabat system with diagonal entries $-i\lambda,i\lambda$ and off-diagonal entries $q,-\bar q$. [Appendix I](inverse.md) proves injectivity, joint law determination and effective static inverse approximation from all the based matrix moments on a dense real set. The full matrix retains a basis. Its trace alone would lose information, for example under spatial translation. The appendix also proves that uniform Lipschitz stability of point recovery can fail.

### The lattice encoding

Put $h=P/N$, $N\ge3$. At time zero let $u_j=h q(jh,0)$ and $r_j=-\bar u_j$. Indices are cyclic. Use the transfer matrix and its based product
$$
 U_j(z)=\begin{pmatrix}z&u_j\\r_j&z^{-1}\end{pmatrix},\qquad
 M_j(z)=U_{j+N-1}(z)\cdots U_j(z).
$$
These polynomials in $z,z^{-1}$ have degrees between $-N$ and $N$. At $z=e^{-i\lambda h}$ the product converges to the continuum transfer based at $jh$, uniformly on compact $\lambda$ sets, by the first-order product integral and the uniform modulus of continuity of the $H^1$ ball. In particular $\det M_j=\prod_l(1+|u_l|^2)\to1$. Joint moments of their coefficients are directly polynomials in initial joint sample moments. Thus one can either use the continuum spectral law and static inverse above or compute the required refining spectral laws during the direct step.

There are four exact inverse identities:
$$
 [z^{N-1}]\,(M_j)_{12}=u_j,\quad
 [z^{1-N}]\,(M_j)_{12}=u_{j-1},\quad
 [z^{N-1}]\,(M_j)_{21}=r_{j-1},\quad
 [z^{1-N}]\,(M_j)_{21}=r_j .
$$
For instance the highest 12 term must switch to the first component immediately and stay there. More switches decrease the possible absolute degree.

Define
$$
 B_j(z)=\begin{pmatrix}
 z^2-1-u_jr_{j-1}& z u_j-z^{-1}u_{j-1}\\
 z r_{j-1}-z^{-1}r_j&1-z^{-2}+u_{j-1}r_j
 \end{pmatrix}.
$$
For the integrable Ablowitz–Ladik approximation
$$
 i\dot u_j+h^{-2}\big[(1+|u_j|^2)(u_{j+1}+u_{j-1})-2u_j\big]=0
$$
direct multiplication gives
$\dot U_j=(i/h^2)(B_{j+1}U_j-U_j B_j)$ and telescoping yields
$$
 \dot M_j=(i/h^2)[B_j,M_j].                                                 \tag{1}
$$
Thus the trace and determinant are conserved. Each based matrix evolves by itself, because its extreme coefficients supply all four quantities in $B_j$. Retain coefficients of the commutator through degrees $\pm N$. Higher coefficients vanish on admissible data. This gives a polynomial vector field of degree at most three in the real and imaginary parts of the coefficients. For a two-point function only the joint law of two bases is needed. Their evolutions use the same autonomous vector field and their initial dependence is retained. No assumption of independent spectral phases is made.


For $|z|=1$, $U_j^*U_j=(1+|u_j|^2)I$. Each matrix coefficient is bounded by $\prod_l(1+|u_l|^2)^{1/2}$ by Fourier inversion. This product is constant by the determinant identity and bounded at fixed mesh on each initial ball. Thus the same polynomial transport proof applies to these coordinates, with the observable expressed by the inverse identities. Trace invariance alone cannot compute the time-dependent moments.

## 3. Continuum outputs and unbounded data

[Appendix M](mesh.md) proves an explicit spatial sup error of order $h^{1/4}$ on every bounded initial ball, uniformly through each fixed finite horizon, in (M9). It gives the resulting polynomial observable errors, bounded-test approximation and the cutoff estimates (M10). In particular the energy argument controls the full $H^1$ norm cubically in $1+\|q_0\|_{H^1}$ and point values quadratically. This corrects the earlier growth statement.

Use nearest grid sites in $I=|q(x,t)|^2$, $C_I(r)=\mathbb E[I(x+r,t)I(x,t)]$ and $C_q(r)=\mathbb E[q(x+r,t)\bar q(x,t)]$. The wave-action spectrum is
$$
 n(k_m,t)=\mathbb E|\widehat q_m(t)|^2
 =P^{-1}\int_0^P C_q(r)e^{-2\pi i m r/P}\,dr
$$
by expanding the squared Fourier coefficient as a double integral and using homogeneity. Replacing $C_q$ by $C_I$ gives the intensity spectrum. The appendix justifies passage from grid quadrature to each coefficient. For the law of $I$, use bounded continuous tests, including a Poisson kernel at fixed smoothing width. Send the mesh, time and arithmetic errors to zero on each fixed ball before removing the cutoff. Only then let the smoothing width vanish. One obtains the probability measure including possible atoms and the density at Lebesgue points in the absolutely continuous case.

## 4. A concrete prediction

For $P=2\pi$, $q_0(x)=3/4+\cos(x+\theta)/8$ with uniform $\theta$, [the calculation](ensemble.md) produces the above enclosure. Its initial normalized fourth moment is $11235/10658$. The proof controls the Fourier and time truncation, arithmetic and mesh contributions. An independent split-step comparison agrees. Neither this example nor the theorem assumes late-time convergence.


## 5. Recurrence instead of a universal stationary endpoint

For an explicit obstruction see also the doubly periodic solutions studied in [arXiv:1912.03924](https://arxiv.org/abs/1912.03924). Here is a direct construction. Choose $d(0)=0$, $d'(0)>0$ and
$$
 d''=-4d-48d^5,\quad a=-6d^2,\quad C=1+3d^4,\quad \theta'=a+2d^2.
$$
The oscillator $d$ is periodic. At time zero take the real periodic oscillation between the two simple real roots of
$Q_x^2=-Q^4+2d'(0)Q+1$.
Evolve $Q_t=d(a-2Q^2)$. The identity
$$
 Q_x^2=-Q^4+aQ^2+2d'Q+C
$$
persists since the difference of the two sides has time derivative $-8dQ$ times itself by substitution. In particular $Q$ stays bounded and $Q_{xx}=-2Q^3+aQ+d'$ by continuity across turning points. The real scalar flow preserves distinct values. Since $d$ reverses sign under reflection about its half-period zero and $a$ is unchanged, the second half retraces the first. Finally $q=e^{i\theta}(Q+i d)$ solves NLS by direct substitution. Randomize the spatial origin uniformly over its period and multiply by an independent uniform phase. This smooth homogeneous law has recurrent, nonconstant intensity statistics: the minimum intensity is zero initially and strictly positive when $d\ne0$. Thus the ensemble algorithm cannot in general be replaced by a stationary final law.

## Reproduction

Run `python -I -B -X utf8 check.py` for the algebraic checks from v1. Run `python -I -B -X utf8 ensemble.py` for the certified interval and `python -I -B -X utf8 reference.py` for the numerical comparison. The first and third commands use NumPy, the second uses only Python. See the [research log](log.md) and [recorded outputs](ensemble_output.txt).
