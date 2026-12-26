# PC-3748 · The slope-energy memory test for a coherence maximum on a driven ring

I find a specific finite-size mechanism and a numerical crossover curve. The time integral of the slope energy, which drives the mean phase, produces a correction to the linewidth proportional at first to the **seventh power** of the length relative to the single-mode linewidth. This is fast enough to reverse the slope of the coherence time. Transfer out of the lowest harmonic then decreases its integrated noise. At the same order of the phase cumulant expansion I prove a monotonicity result for matched KPZ on a ring. Thus an intermediate renormalization-group fixed point is not necessary to explain the reversal.

The exact results below concern Fourier truncations with zero winding. The numerical positions, sizes and optical estimates carry discretization and sampling uncertainties. A proof of the full stochastic PDE crossover at a fixed nonzero physical phase scale is still lacking.

## 1. Extracting the observable

Use the units of [Amelio, Chiocchetta and Carusotto, Eqs. (2)–(4) and Fig. 1](https://arxiv.org/pdf/2303.03275). Write $L$ for the dimensionless circumference, measured in $\ell_*$, and $B$ for the space-time white noise **variance**. We use $B=1$. The complex field noise in Eq. (1) there has a factor $\sqrt{2D}$, which cancels the variance factor $1/2$ of its real component after squaring. This reproduces the uniform-mode variance rate $D/(n_0 L_{\rm phys})$ in Eqs. (9)–(10) before nondimensionalization. At zero Kerr interaction the phase equation is
$$
 \partial_t\phi=-\partial_x^4\phi-(\partial_x\phi)^2+\sqrt B\,\xi
$$
with unit covariance for $\xi$. The optical field uses $\exp(i\phi_*\phi)$, where $\phi_*$ is the phase unit in Eq. (3) of that paper. Write $k=2\pi/L$, $s=k^4t$, and use Fourier series without any prefactor in synthesis. For $0<|j|\le N$ put
$$
 u_j=ij k^2\sqrt{L/B}\,\phi_j,\quad X=k^2\sqrt{L/B}\,\phi_0,\qquad
 g=\sqrt{B/L}\,k^{-4}.
$$
Here $u_{-j}=\overline{u_j}$. With ordinary Galerkin projection and the zero slope mode excluded, the equations are
$$
 du_j=\left[-j^4u_j-igj\sum_{a+b=j}u_a u_b\right]ds+ij\,dW_j,\qquad
 dX=dW_0-g A\,ds,\qquad A=2\sum_{j=1}^N|u_j|^2 . \tag{1}
$$
Positive-noise modes are independent circular Brownian motions normalized to $\mathbb E|dW_j|^2=ds$. The real $W_0$ is independent. The normalized phase at the observation point is $X+Y$ where $Y=2\sum_{j>0}\Im u_j/j$.

Let $\pi_g$ be the stationary slope law and define
$$
 S_N(g)=2\int_0^\infty \operatorname{Cov}_{\pi_g}(A(0),A(s))\,ds,\quad
 D_N=1+g^2 S_N(g),\quad \mathcal T_N(L)=L/D_N. \tag{2}
$$
The variance rate of the physical phase is exactly $\phi_*^2 B D_N/L$ in the original dimensionless time. Indeed the difference of two stationary $Y$ values has bounded variance and the independent Brownian contribution separates. The coherence time from the variance convention, divided by the single-mode time $2/(\phi_*^2 B)$ at length one, is $\mathcal T_N$. To normalize by the actual variance time at length one, multiply by $D_N(1)$ with length as argument. There $g^2=B/(2\pi)^8$ is about $4.12\times10^{-7}$.

The exact optical modulus in stationary slopes at this site is
$$
 e^{-\mu^2 s/2}\left|\mathbb E_{\pi_g}
 e^{i\mu[Y(s)-Y(0)-g\int_0^s A(v)\,dv]}\right|,\qquad
 \mu=\phi_*\sqrt{B/L}\,k^{-2}.                                        \tag{3}
$$
This gives a separate check without Gaussian re-exponentiation. It also explains why a unique curve for the optical observable at arbitrary noise strength need not be a function of $L$ alone.

Here are details supporting use of (2). The nonlinearity conserves $A$ by periodic integration of the derivative of the cube of the real slope. For fixed $N$, linear damping and elliptic additive noise give a Lyapunov estimate
$\mathcal L_g e^{a A}\le (C-c A)e^{a A}$
at small positive $a$, uniformly on compact $g$ sets. Compact sets have uniform minorization, for example by the killed elliptic heat kernel on a larger ball with smooth bounded coefficients there. The [Harris theorem](https://hairer.org/notes/Convergence.pdf) then gives exponential convergence on such weighted supremum spaces, hence integrable covariances of polynomials. This proof gives no uniform truncation bound. At fixed $N,L$, (2) also gives the leading optical decay rate for small $\mu$. In fact the one-time-unit kernel with factor $\exp(-i\mu g\int A)$ is analytic for small complex $\mu$ in the same space. The Lyapunov inequality with the positive potential $|\mu g|A$ gives the exponential moment bound for its power series. The eigenvalue issuing from one is simple and isolated. Its log has second derivative $-g^2 S_N$ by differentiation of the stationary characteristic function at integer times and division by time. The bounded-duration remainder and the two endpoint factors in (3) change only the prefactor, nonzero near zero by continuity (use a smaller exponential weight for the endpoint functions). Together with the independent Brownian term this gives decay rate $\mu^2D_N/2+O(\mu^4)$ per unit $s$. Nothing here makes the cumulant approximation exact for fixed $\mu$.

## 2. When the curve can turn

Write $z=g^2=B L^7/(2\pi)^8$. At a differentiability point the sign of the length derivative of $\mathcal T_N$ is the sign of
$$
 1-6z S_N-7z^2\,\partial_z S_N .                                        \tag{4}
$$
The additive phase noise alone gives the initial increase. With just the first pair of harmonics the projected nonlinearity in the slope equation vanishes but its mean-phase contribution persists. The exact covariance of $A$ is $e^{-2s}$, so $S_1=1$. Consequently the maximum of this truncation is at $L=((2\pi)^8/(6B))^{1/7}$. The model with one pair never recovers a positive slope beyond it.

**Optical control at one pair.** For $N=1$ the exact optical decay rate in (3), without the cumulant approximation, is
$
 \mu^2/2+\Re\sqrt{1+2i\mu g}-1 .
$
Indeed $u_1=x+iy$ has generator $\Delta/4-x\partial_x-y\partial_y$. Include the potential $-2i\mu g|u_1|^2$ and final factor $\exp(2i\mu y)$. The exponential ansatz $\exp(-a(s)|u_1|^2+b(s)y+d(s))$ gives
$
 a'=-a^2-2a+2i\mu g,\qquad b'=-(1+a)b,\qquad d'=-a+b^2/4 .
$
The initial values are $0,2i\mu,0$. For $z_*=\sqrt{1+2i\mu g}$ with positive real part set $q(s)=\cosh(z_*s)+\sinh(z_*s)/z_*$. Then $1+a=q'/q$, $b=2i\mu/q$ and $d=s-\log q-\mu^2\int_0^s q(v)^{-2}dv$. The coefficient ratio of the decaying to growing exponential in $q$ has modulus less than one. Also $\Re a\ge0$ from the differential equation. The formula follows by the backward equation, or Itô's formula stopped on large balls and then Gaussian tail control on bounded times. Integrating the initial factor $\exp(-2i\mu y)$ against the Gaussian stationary density times the remaining ansatz contributes a factor tending to a nonzero constant. This proves the rate. In particular for a fixed nonzero phase unit, $\mu g$ grows as $L^5$ while $\mu^2$ grows as $L^3$. The one-pair **optical** time eventually increases again. The failure to recover an increasing branch in the one-pair model above refers specifically to the **variance** time.

For any fixed $N$ the first correction to $D_N$ is $z\sum_{j=1}^N j^{-8}$ because at $g=0$ the independent modes have variance $1/(2j^2)$ and squared amplitude correlation rate $2j^4$. Over 99.59 percent of that coefficient comes from the lowest pair even as $N$ increases. A nonlinear correction has the opposite sign. For example,
$$
 D_2=1+(1+2^{-8})z-\frac{1811}{2048}z^2+O(z^3) .
$$
The $z^2$ coefficient from eight positive modes is about $-0.92415$. These expansions diagnose the first feedback. They cannot be extrapolated to the minimum.

For an exact calculation of the coefficients let $\mathcal L_g=\mathcal L_0-ig B_1$ in signed complex monomials. $B_1$ replaces each occurrence of $u_j$ by $j\sum_{a+b=j}u_a u_b$. Let $R$ invert $-\mathcal L_0$ modulo constants, with $R1=0$. For a nonconstant monomial $u^I$ use
$$
 R u^I=\frac{u^I+\sum_{(a,b)} a^2 R u^{I\setminus(a,b)}}{\sum_{j\in I}j^4},
$$
summing unordered occurrences of opposite pairs $(a,b)$ with $a+b=0$. The formula follows by Itô contraction. Put $U=B_1R$. Stationarity gives the exact recursion $\pi_g f=\pi_0 f-ig\pi_g U f$. For the integrated covariance use the approximate Poisson solution $\sum_{j=0}^r(-ig)^j R U^j A$. Its residual after centering is $(-ig)^{r+1}$ times the centered polynomial $U^{r+1} A$ up to sign. The mixing estimate makes the resulting covariance remainder $O_N(|g|^{r+1})$. Apply the stationary recursion to both terms of the centered covariance and take $r=3$. Odd coefficients vanish by $u\mapsto-u$. The script uses rational arithmetic for these polynomials.

## 3. A monotonicity obstruction for KPZ

For the second-order equation with fixed viscosity $\nu>0$, fixed noise and nonlinear coefficient $-1$, use $s=\nu k^2t$ and normalize the modes by $u_j=ij k\sqrt{\nu L/B}\,\phi_j$. This changes $j^4$ to $j^2$ in (1) and gives $z=g^2=B/(\nu^3 L k^2)$, proportional to $L$. Use $X=k\sqrt{\nu L/B}\,\phi_0$. The stationary law of the slopes is now a product of circular Gaussians with variance $1/2$ independent of $g$. The conservative drift has zero divergence (a term differentiating $u_j$ with respect to itself would require a zero mode), so it is skew for that Gaussian. This invariance is essential. The fourth-order linear equilibrium does not share it.

On centered Gaussian $L^2$, let $S$ be the positive free generator with the sign reversed and $\mathcal B$ the real nonlinear generator without its coefficient. Put $f=S^{-1/2}(A-\pi A)$ and $K=S^{-1/2}\mathcal B S^{-1/2}$. Then
$$
 D_N^{\rm KPZ}=1+2z\langle f,(1+zK^*K)^{-1}f\rangle
              =1+2\int_0^\infty\frac z{1+z a}\,d\rho_f(a).              \tag{5}
$$
The measure is positive and independent of $L$. Thus $D_N^{\rm KPZ}/L$ is strictly decreasing for every truncation. Any pointwise continuum limit at fixed coefficients inherits a nondecreasing variance time. No fixed positive viscosity chosen by matching long waves can give the downward segment in this observable. This argument does not require KPZ to have its large-size power law at every length. The comparison keeps the same retained mode count as length varies. It gives no local monotonicity through changes of that count or at a finite optical tilt.

For precision, the identity uses finite Fourier dimension but unbounded Gaussian coordinates. On Hermite polynomials the nonlinear part maps chaos $m$ to $m\pm1$ only. The potential lowering by three vanishes by skew symmetry since raising by three is impossible. Its norm there is bounded by $C_N(1+m)^{3/2}$ from two multiplications and one derivative. On chaos $m\ge1$ one has $S\ge m$. Consequently $K$ has neighboring blocks of norm $O_N(\sqrt{1+m})$. Finite polynomials are analytic vectors by iteration, giving essential skew-adjointness by the analytic vector theorem. In particular the finite-chaos approximations converge on this core. The stationary covariance resolvent satisfies the weak equation $(S-g\mathcal B)h=A-\pi A$. One justification uses the semigroup integrated in time. The Gaussian Poincaré inequality and skew symmetry give exponential $L^2$ decay and $\int_0^\infty\|S^{1/2}P_t(A-\pi A)\|\,dt<\infty$ by summing the energy inequality on unit intervals. Integration by parts can first use smooth radial cutoffs since the nonlinear drift is tangent to spheres and the tails are Gaussian. Equivalently, first cut off the nonlinear drift by a smooth radial function, which preserves skew symmetry and the same bounds. Remove the cutoff by pathwise agreement until exit, stationarity and weak lower semicontinuity of the energy bound. Testing on polynomials gives the weak equation. Hence $S^{1/2}h=(1-gK)^{-1} f$ by the core property, proving (5) by its real part. For background on the Gaussian chaos representation see [Gubinelli and Perkowski](https://arxiv.org/abs/1810.12014).

## 4. Numerical crossover and what changes sign

I integrated (1) from zero slope with exact Ornstein–Uhlenbeck increments and a predictor-corrector that integrates a linearly interpolated nonlinear force against the damping exponential. The force uses the retained triads only. After discarding 24 units of $s$, accumulate nonoverlapping integrals of $A$ over windows of length 3. Within each of 32 batches estimate $S$ as the variance of these integrals plus twice the lag-one covariance, divided by duration. This counts pairs at lags shorter than one window with asymptotically full weight, then tapers linearly to zero at two windows. Adjacent windows are also merged for a check. Within each run all lengths see the same noises. The three runs use independent seeds. Errors in the output are batch standard errors, allowing for paired differences across lengths. They do not bound the discretization, finite-window or truncation errors.

| $L$ | $N=5$, step .008 | $N=8$, step .004 | $N=10$, step .002 |
|---:|---:|---:|---:|
| 4.50 | 4.433 | 4.429 | 4.434 |
| 5.50 | 5.192 | 5.174 | 5.197 |
| 6.25 | 5.508 | 5.468 | 5.517 |
| 6.75 | 5.564 | 5.505 | 5.576 |
| 7.25 | 5.514 | 5.435 | 5.528 |
| 8.00 | 5.329 | 5.227 | 5.342 |
| 9.00 | 5.083 | 4.963 | 5.093 |
| 10.00 | 4.965 | 4.844 | 4.977 |
| 10.75 | 4.959 | 4.848 | 4.979 |
| 11.75 | 5.017 | 4.936 | 5.066 |
| 12.75 | 5.112 | 5.080 | 5.219 |

On this grid the variance time peaks near 6.75 at about 5.55 and falls by 0.60 to 0.66 (about 11–12 percent) to a broad minimum near 10–10.75. The paired differences between 6.75 and 10 have standard errors of 0.022, 0.031 and 0.046. The increase from 10 to 12.75 is smaller and more sensitive to the analysis window. There is no basis for distinguishing minima at 10 and 10.75 here. The larger-ring asymptotic power is not measured by this short scan.

In the eight-pair calculation the integrated noise of the **first pair within the nonlinear process**, computed using $2|u_1|^2$ alone, is 0.849, 0.240 and 0.058 at lengths 6.75, 10 and 12.75. For the whole sum these values are 0.861, 0.259 and 0.067. The first pair therefore reproduces most of the variation, although its covariance with other modes precludes a partition into positive fractions. From 6.75 to 10 the noise drops too slowly to offset growth of $g^2$ relative to length. From 10 to 12.75 it drops fast enough. Omitting all other harmonics from the **dynamics** would keep this noise at one and remove the variance-time recovery entirely. This test distinguishes the source of the broadening from the dynamics governing its saturation. It does not single out an RG fixed point. In particular [the functional RG study](https://arxiv.org/abs/2607.15784) also considers a negative microscopic viscosity, which is absent here.

I separately evaluated (3) for $2m=20$, $D/n_0=10^{-4}$, $\Gamma=0.05$, giving $\phi_*=(20(10^{-4})^2/0.05)^{1/7}$. I integrated the independent Brownian term analytically and used the secant slope of the log modulus from $s=12$ to 24. For lengths 6.75, 10, 10.75 and 12.75 the eight-pair optical time estimates are 5.47, 4.83, 4.85 and 5.11. At ten pairs they are 5.60, 5.07, 5.08 and 5.42. The sign and approximate magnitude of the drop survive this test. This is a finite-lag diagnostic. It neither bounds the remaining bias of a late-time fit nor proves a turning point for the optical time of the continuum equation. Jointly changing the timestep and cutoff checks robustness but cannot separate their biases.

[Reproduction script](check.py) · [Results including window and optical checks](check_output.txt). Use Python with NumPy and Numba. The coefficient computations use only integer and rational operations before display.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numba 0.67.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
