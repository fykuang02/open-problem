# PC-10510 · A quantitative memory obstruction for finite-cutoff fluctuating hydrodynamics

[Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-010510/) · [Bandak et al.](https://doi.org/10.1103/PhysRevE.105.065113) · [Harhoff et al.](https://arxiv.org/abs/2610.23442)

**Partial result.** Work on the mean-zero three-torus of side $2\pi$ with normalized volume. Compare spherical Fourier cutoffs $3R$ and $R$, $R$ a positive integer. For the stationary equilibrium projection of the larger process onto the smaller set of modes, the path relative entropy to **any** same-coordinate Markov diffusion with the same noise covariance and square-integrable drift satisfies
$$
 \liminf_{T\downarrow0} T^{-2}\inf_Q D(P_{[0,T]}\Vert Q_{[0,T]})
 \ \ge\ \frac{\theta^2 R^6}{144\nu^2}.
 \tag{1}
$$
Here $\theta$ is the equilibrium variance of each real orthonormal transverse coordinate and $\nu>0$ the fine viscosity. The order of limits matters. This is a short-time coefficient at each fixed cutoff, with no claim of a uniform time window. It measures the cost of eliminating the shell in the full retained path law. For ordinary Galerkin viscosity tuning even **one fixed lowest spatial mode** detects a discrepancy.

## The exact reference-dependent rule and its memory

Use the incompressible Galerkin equation in real orthonormal coordinates
$$
 dX=(F-\nu AX+B(X))\,dt+\sqrt{2\nu\theta A}\,dU ,
 \quad A=-\Delta,\qquad B=-\mathcal P_{3R}(u\cdot\nabla u),
$$
where $\mathcal P$ includes the Leray projection. Take bounded deterministic low-mode forcing $F$, an initial law with finite fourth moments and a standard Brownian motion $U$. The quadratic drift conserves energy by periodic integration by parts. Localization in the energy equation gives global existence and finite fourth moments on finite intervals. In these coordinates the inviscid drift is divergence free in phase space. Indeed the diagonal derivative for a real sine or cosine basis vector $v$ is the sum of $-\langle v,u\cdot\nabla v\rangle=0$ and $\langle v\cdot\nabla v,u\rangle=0$, since the polarization is transverse. For $F=0$ the Gaussian $N(0,\theta I)$ is invariant and the equilibrium adjoint generator reverses only $B$. Equivalently integrate by parts in the Gaussian weight. The reversed dynamics is also nonexplosive by the same energy estimate.

Write $Y$ for the retained vector, $b_Y$ for its full drift, $a_Y$ for its constant covariance per unit time. Given the observed history $\mathcal F^Y_t$, use
$$
 \gamma_t=\mathbb E[b_Y(X_t,t)\mid\mathcal F^Y_t],\qquad
 dY_t=\gamma_t\,dt+a_Y^{1/2}\,dU^Y_t .
 \tag{2}
$$
Use a predictable version up to time-Lebesgue null sets. Subtracting the projected integral gives a martingale by conditioning its increments, and its quadratic covariation is unchanged. Whitening therefore gives a Brownian innovation. One exact, generally expensive specification for any imposed driving is to start from the conditional hidden-mode law given the initial observation. Propagate each such hidden law with the *full* transition kernel, marginalize to predict the next observation, and disintegrate the same joint output to update the hidden law given that observation. Induction gives all sampled joint laws on every partition. Refining nested observation times to the full past recovers (2) by conditional expectation convergence and path continuity. For nested cutoffs the history projections compose by the tower property. Thus this rule needs the chosen fine model and preparation. It is not a bare coefficient prescription independent of them.

## Entropy loss on dropping the past

Let $k=(1,0,0)$ and set
$$
 W=\sqrt{2}\operatorname{Re}\widehat u_{k,z}/\sqrt{2\nu\theta}.
$$
Its noise has variance rate one. Denote its full drift by $d$, the scalar component in (2) by $g_t$, and its current-state projection by $\bar d_t(Y_t)=\mathbb E[d(X_t,t)\mid Y_t]$. This last operation is related to [Legoll and Lelièvre's conditional-expectation dynamics](https://arxiv.org/abs/0906.4865). Retaining the past is essential here.

For a Markov competitor let $q(t,Y_t)$ be its drift for $W$, square integrable under $P$ on the interval. The relative entropy is bounded below by
$$
 \frac12\int_0^T\mathbb E_P(g_t-q(t,Y_t))^2\,dt
 \ \ge\ \frac12\int_0^T\mathbb E_P(g_t-\bar d_t(Y_t))^2\,dt .
 \tag{3}
$$
Indeed, in the entropy variational inequality use the log of the exponential martingale under $Q$ given by
$\int h(dW-q\,dt)-\frac12\int h^2\,dt$
for bounded simple predictable tests on observed paths. Under $P$ its expectation is $\int\mathbb E_P[h(g-q)-h^2/2]\,dt$. Optimize by density in predictable $L^2$. Initial distributions can differ. This proof does not require an exponential moment for the true drift. In particular (3) and a regression against **any** observed past statistic give a test also for forced ensembles. Changing the constant covariance produces mutually singular continuous path laws by quadratic variation. That includes a change of bare viscosity with unmodified fluctuation-dissipation relation at fixed $\theta$.

Now use equilibrium. Drop the time subscript from $\bar d$ and put $r=d-\bar d$, $V=\mathbb E r^2$. With $L$ the generator and $L^\ast$ its equilibrium adjoint,
$$
 \begin{aligned}
 \mathbb E[(g_t-\bar d(Y_t))(W_0-W_t)]
 &=\mathbb E[r(X_t)(W_0-W_t)]\\
 &=t\langle W,Lr\rangle+o(t)
 =t\langle L^\ast W,r\rangle+o(t)
 =-tV+o(t).
 \end{aligned}
$$
Here $r$ is a quadratic polynomial by Gaussian independence, so the generator expansion follows from Itô's formula, stationarity and moment continuity. The viscous drift is observed and the unobserved inviscid drift reverses sign. Also $\mathbb E(W_0-W_t)^2=t+o(t)$ from the unit noise and finite drift variance. Cauchy–Schwarz now gives $\mathbb E(g_t-\bar d(Y_t))^2\ge tV^2+o(t)$. Integrating proves a lower bound $V^2/4$ in (1), uniformly over the competitors.

## A shell count with polarizations

For one member of each conjugate pair of wavevectors the transverse complex coordinates are independent circular Gaussians of variance $\theta$ (real and imaginary parts have variance $\theta/2$). At $k$ the Euler contribution before extracting the real coordinate is
$$
 -i\sum_{p+q=k}(k\cdot\widehat u_p)\widehat u_{q,z}.
$$
Take $p=(a,m,c)$ with $0\le a,c<R$, $R<m\le2R$, and $q=k-p$. Both norms exceed $R$ and are at most $3R$. At $p$ choose the polarization of the normalized projection of $k$ onto $p^\perp$, at $q$ use $(0,-c,m)/\sqrt{m^2+c^2}$. Call the complex amplitudes $A_p,A_q$. The second polarization kills the exchanged derivative. The squared coefficient for the product, including both orders, is $m^2/|p|^2\ge1/3$.

Each $\sqrt{2}\operatorname{Re}(-i A_p A_q)$ has variance $\theta^2$ and is orthogonal to functions of $Y$. These test variables are pairwise orthogonal. A nonzero Gaussian pairing needs identical unordered wavevectors or their simultaneous negatives, and the negatives would sum to $-k$. Within one pair one can complete the displayed directions to orthonormal bases to compute its projection coefficient. No common choice of polarizations across different tests is required. The same pairing argument excludes all omitted triads from these coefficients. Hence
$$
 V\ \ge\ \frac{\theta^2}{2\nu\theta}
 \sum_{a,m,c}\frac{m^2}{a^2+m^2+c^2}
 \ \ge\ \frac{\theta R^3}{6\nu}.
$$
This proves (1).

## What a single long wavelength detects

In unwhitened units $Z=\sqrt{2}\operatorname{Re}\widehat u_{k,z}$ has equilibrium covariance $C(t)=\mathbb E[Z_0Z_t]$. The right derivatives satisfy
$$
 C'(0)=-\nu\theta,\qquad
 C''(0)=\langle L^\ast Z,LZ\rangle=\nu^2\theta-\mathbb E B_Z^2 .
$$
These again follow by polynomial Itô expansions. Conditional averaging of $B_Z$ given $Y$ gives precisely the ordinary cutoff-$R$ Euler term. Mixed products average out, as do hidden pairs since $k\ne0$. Matching the first derivative fixes $\nu$ in a viscosity-only equilibrium model. The finer second derivative is then more negative by $2\nu\theta V\ge\theta^2 R^3/3$. This scalar comparison does not require observing the whole retained band.

The result concerns dynamical predictions allowing short lags. It leaves open time-smoothed matching, stationary turbulent spectra alone, extra dynamical variables and a predictive non-equilibrium coefficient flow for different regulators. Equation (2) reproduces driven statistics by construction given a reference, without solving that last problem.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
