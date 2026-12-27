# PC-1862 · A pair of static shear statistics that identifies every rate in a reversible-base flow model

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001862/) · [Amorphous-flow review](https://arxiv.org/abs/1708.09194) · [Geometry and local yield thresholds](https://arxiv.org/abs/2002.05133) · [Pressure-controlled emulsion rheology](https://arxiv.org/abs/2611.33526)

**Partial answer.** For an overdamped interacting model with known energy, mobility, noise and shear geometry I give two static tests that cannot both lose sensitivity at any finite signed rate, except for a specified unidentifiable symmetry. A spatial covariance condition yields a one-image error bound. For a disordered graph of coupled harmonic coordinates the estimator from a single image is unbiased with exact mean-square error
$$
 \frac{4\operatorname{tr}(K^2)/N+g^2}{N-2},
$$
where $K$ is the positive relaxation matrix and $g$ the shear rate. No fixed osmotic pressure or timed images are required. This is a model-based result. It does not validate the required drift, forces or noise from a particular dense emulsion experiment.

## 1. The two observables

Let the imaged coordinates $q$ describe all degrees of freedom entering the overdamped generator
$$
 L_g=L_0+gA,\qquad L_0 f=T\pi^{-1}\nabla\cdot(\pi M\nabla f),
 \quad \pi\propto e^{-U/T},\qquad A f=V(q)\cdot\nabla f .
$$
Here $T>0$, the known mobility $M$ is symmetric positive definite, and the known unit-rate drive $V$ is divergence free. Assume connected configuration space, a smooth positive stationary law $p_g$ at each rate considered, and enough regularity, integrability and boundary conditions for the stationarity and integration-by-parts identities below. For example take smooth periodic coordinates with a periodic shear profile, or sufficiently confining potentials on Euclidean space with vanishing flux terms at infinity. A reflecting wall requires checking the test-function boundary terms. Write $\langle\cdot\rangle_g$ for stationary expectation.

With a fixed energy calibration and dimensionless strain, form
$$
 f_1=U,\quad f_2=AU,\qquad
 b_j=\langle A f_j\rangle_g/N,\qquad
 c_j=-\langle L_0 f_j\rangle_g/N .
$$
$N$ is the number of observed constituents. Stationarity gives $c=gb$. Every entry is static, for example
$$
 -L_0 f=\nabla U\cdot M\nabla f-T\nabla\cdot(M\nabla f).
$$
For planar shear $V_i=(y_i,0)$ and central pair interactions $U=\sum_{i<j}v(r_{ij})$ the contribution to $AU$ per pair is $x_{ij}y_{ij}v'(r_{ij})/r_{ij}$, a force-weighted contact anisotropy. In $A^2U$ it becomes
$$
 y_{ij}^2\left[\frac{v'(r_{ij})}{r_{ij}}+
 \frac{x_{ij}^2}{r_{ij}^2}\left(v''(r_{ij})-\frac{v'(r_{ij})}{r_{ij}}\right)\right].
$$
Use positions and forces consistent with the chosen boundary convention. For a non-affine specified velocity profile the differences of flow velocities at unit rate replace the $y_{ij}$ factors for shear in the $x$ direction. Force and curvature calibration is part of the protocol.

## 2. Why identification does not fail at zero stress

Assume $AU$ is not identically zero. Put $R=p_g/\pi$. Applying stationarity to $\log R$ gives
$$
 g\langle AU\rangle_g
 =T^2\left\langle(\nabla\log R)^T M(\nabla\log R)\right\rangle_g .
$$
Indeed the $L_0$ term integrates to minus $T$ times the displayed quadratic mean, while $\int p_g A\log p_g=0$ by incompressibility and the boundary conditions. At nonzero $g$ equality to zero would force $R$ constant and therefore $p_g=\pi$. Testing stationarity of $\pi$ against all smooth compactly supported functions would then give $A\pi=0$, contradicting $AU\not\equiv0$. Thus $b_1$ is strictly of the sign of $g$ for $g\ne0$.

At $g=0$ the same identity gives $p_0=\pi$. Integrating by parts gives $b_1=0$ but
$$
 b_2=\langle A^2U\rangle_0/N
 =\langle(AU)^2\rangle_0/(NT)>0.
$$
Consequently $g=b\cdot c/\|b\|^2$ wherever the hypotheses hold, including zero. Conversely, if $AU\equiv0$, the equilibrium law is stationary at every rate and no static inference from that law can distinguish rates. An unknown overall mobility factor also leaves a time-scale ambiguity.

## 3. One image

Replace the four means by their normalized instantaneous sums, obtaining $\widehat b,\widehat c$. Estimate $g$ by $\widehat b\cdot\widehat c/\|\widehat b\|^2$ when the denominator is separated from zero. Suppose each entry is an average of $N$ terms $Y_i$ and that the sum, over the four entries, of $\sum_{i,j}|\operatorname{Cov}_g(Y_i,Y_j)|$ is at most $NV_*$. This condition allows dependence and excludes unrestricted system-wide coherent fluctuations. With probability at least $1-\xi$, both vector errors are at most $e=\sqrt{V_*/(N\xi)}$ by Markov on their summed squares. On this event,
$$
 |\widehat g-g|\le\frac{(1+|g|)e}{\|\widehat b\|}.
$$
If $\|\widehat b\|>e$ an observable upper bound is $(1+|\widehat g|)e/(\|\widehat b\|-e)$. Allow known systematic measurement error by adding its vector bounds to $e$. An uncalibrated $V_*$ or a vanishing signal prevents interpreting this as a numerical confidence guarantee.

## 4. A disordered example with an exact error

Use $N$ interacting pairs of coordinates $(x_i,y_i)$ and unit mobility with
$$
 U=(x^TKx+y^TKy)/2,\qquad
 A=y\cdot\nabla_x,\qquad K=K^T>0 .
$$
One realization uses disordered pinning plus springs on an irregular graph. These can describe small internal distortions in fixed local frames. This is a linear elastic example without plastic rearrangements. The second test alone gives the instantaneous estimator
$$
 \widehat g=\frac{2x^T K^2y}{y^TKy}.
$$
In an orthonormal eigenbasis each mode with relaxation rate $\lambda$ obeys independent-noise equations with drifts $-\lambda y$ and $-\lambda x+gy$ and diffusion coefficient $T$. Solving the stationary quadratic equations gives
$$
 \operatorname{Var}(y)=T/\lambda,\qquad
 \mathbb E[x\mid y]=g y/(2\lambda),\qquad
 \operatorname{Var}(x\mid y)=\frac{T}{\lambda}\left(1+\frac{g^2}{4\lambda^2}\right).
$$
Use independent Gaussian modes. With $z_i=\sqrt{\lambda_i/T}\,y_i$ independent standard normals, the conditional mean of the estimator is $g$ and its conditional variance is
$$
 \frac{\sum_i(4\lambda_i^2+g^2) z_i^2}{(\sum_i z_i^2)^2}.
$$
The direction of $z$ is uniform independently of its squared radius, whose reciprocal has mean $1/(N-2)$ for $N>2$. This proves the stated risk. In particular the precision scales as $N^{-1/2}$ for bounded mean squared relaxation rate and fixed $g$, even with very soft nonzero modes.

Run `python -I -B -X utf8 check.py` for the shear derivatives, covariance equation and a synthetic one-image error check. Independent simulated images are used only to check the risk formula.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
