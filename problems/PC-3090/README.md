# PC-3090 · Separating static broadening from the nonlinear edge linewidth

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003090/). **Partial result.** I obtain an exact disorder factor in the finite lattice and a fixed-sample linewidth expansion in a finite Fourier KPZ phase model. With additive static forcing and fixed transport and noise coefficients, the leading nonlinear excess above the sample's own linearized linewidth is **independent of the detuning profile**. Its profile-dependent linearized correction is nonnegative. Thus a frozen phase force alone does not explain improved coherence in this perturbative regime.

The motivation is [Theory of the coherence of topological lasers, Sec. IV B](https://arxiv.org/abs/1911.10437). I take time to infinity first. I do not identify effective parameters from the full laser at $J=5\gamma$, or locate the observed maximum.

## Full lattice

Let $N_s$ count all independently detuned sites. For fixed detunings write $G_\delta(t)$ for the noise-averaged equal-position complex coherence, normalized at zero. Under the convention $\langle\bar\psi(0)\psi(t)\rangle$ and drift $-iH\psi$ a common shift gives
$$
 G_{\delta+c{\bf1}}(t)=e^{-ict}G_\delta(t).
$$
Rotate the entire solution by $e^{-ict}$. Hopping commutes with this rotation, saturable gain and loss are equivariant and circular white noise retains its law. Use the phase-invariant stationary preparation or the same covariant preparation at time zero. This also allows site-dependent noise powers. For iid Gaussian detunings of variance $W^2$, their sample mean is independent of the residual $\delta^\perp$. Hence
$$
 \mathbb E_\delta G_\delta(t)=e^{-W^2t^2/(2N_s)}
 \mathbb E_{\delta^\perp}G_{\delta^\perp}(t).
$$
A complex ensemble average before taking the modulus therefore has at least Gaussian suppression for $W>0$, by stationary Cauchy-Schwarz. This factor disappears from the modulus per sample. Its exponent for the $128\times12$ stripe is $-W^2t^2/3072$. Other frequency shifts can remain after centering.

## Specified chiral phase model

On a ring of length $\ell$ take an unwrapped periodic phase without winding or slips, with finite Fourier cutoff. Denote its mean by $\theta$ and slope by $u$. Use real sine-cosine pairs orthonormal for spatial averaging. Write $P$ for projection on the retained nonzero modes. Consider
$$
 du=(Lu+\partial_x V+\epsilon P\partial_x(u^2)/2)\,dt+\Sigma\,dB,\qquad
 d\theta=(\bar V+\epsilon |u|^2/2)\,dt+\sqrt{2D_0}\,dB_0 .
$$
Here $|u|^2$ is the mean-square slope, $V$ a fixed retained detuning profile, $L=\nu\partial_{xx}-c\partial_x$, $\nu>0$ and $B_0$ independent. The coupling $\epsilon$ measures phase nonlinearity. On pair $j$ write $k_j=2\pi j/\ell$, $\alpha_j=\nu k_j^2$, $\omega_j=c k_j$, $\Sigma_j=\sqrt{2\alpha_j S_j}\,I$ with $S_j>0$. Thus $L_j=-\alpha_j I+\omega_j J$ for a skew quarter rotation $J$. Let $m=-L^{-1}\partial_x V$. The phase at a fixed point is $\theta+l\cdot u$ for a fixed real vector $l$ from the zero-mean antiderivative.

With stationary slopes define $\Gamma$ as minus the limiting log modulus of local phase coherence divided by elapsed time. For each fixed profile and cutoff and sufficiently small $|\epsilon|$ it exists and
$$
\begin{aligned}
 \Gamma_{\rm lin}
 &=D_0+\epsilon^2\sum_j\frac{S_j\alpha_j |m_j|^2}{\alpha_j^2+\omega_j^2}+O(\epsilon^3),\\
 \Gamma-\Gamma_{\rm lin}
 &=\epsilon^2\sum_j\frac{S_j^2}{2\alpha_j}+o(\epsilon^2),\qquad
 |m_j|^2=\frac{k_j^2|V_j|^2}{\alpha_j^2+\omega_j^2}.
\end{aligned}
$$
These are field decay rates. For $V=W V_1$ the displayed disorder increment scales as $W^2$. One can average the coefficient by replacing $|V_j|^2$ with its expectation. I make no claim of a uniform remainder over unbounded samples.

For the linearized edge linewidth, the implicit function theorem gives a stationary deterministic slope $m_\epsilon=m+O(\epsilon)$ and stable slope drift $L+O(\epsilon)$. The mean phase couples to fluctuations by row $\epsilon m_\epsilon^\top$. A stationary Gaussian integral gives the extra decay rate as the integral over positive time of the covariance of this row applied to the fluctuation. The local antiderivative at both endpoints contributes only bounded variance and bounded covariance with the integral by exponential mixing. Expanding the stable covariance integral at zero coupling gives the first formula.

## Long-time justification

Write $b(u)=P\partial_x(u^2)/2$, $f(u)=|u|^2/2$ and $\mathcal L_\epsilon=\mathcal L_0+\epsilon b\cdot\nabla$ for the slope generator. Use
$$
 K_\epsilon(t)h(u)=\mathbb E_u\left[e^{i\epsilon\int_0^t f(u_s)ds}h(u_t)\right].
$$
The spatial integral of $u\partial_x(u^2)$ vanishes. Hence for small $a>0$ the weight $V_a(u)=e^{a|u|^2}$ satisfies
$$
 \mathcal L_\epsilon V_a\le(C_a-c_a|u|^2)V_a
$$
uniformly in $\epsilon$ for fixed forcing. This yields nonexplosion and stationary laws $\pi_\epsilon$ with uniformly bounded small exponential moment by localization, time averaging and the drift bound $C'-V_a$. As $\epsilon\to0$ such laws converge to the unique Gaussian $\pi_0$ by tightness and finite-time convergence on compact sets.

Use the space of continuous functions with $h/V_a$ vanishing at infinity and norm $\sup |h|/V_a$, taking $a$ small enough for the estimates also at $4a$. At unit time $K_\epsilon(1)\to K_0(1)$ in operator norm. For tails apply the time-dependent exponential test with $a(t)=a e^{-\delta(1-t)}$ and $0<\delta<2\min_j\alpha_j$ (then take $a$ sufficiently small). Its time derivative is absorbed by the dissipative term, yielding $\mathbb E_u V_a(u_1)\le C V_{a e^{-\delta}}(u)$. For bounded initial states stop at radius $R$. Exit probability tends uniformly to zero by the exponential supermartingale bound, and the post-exit contribution is small by Cauchy-Schwarz with $V_{2a}$. On the ball switching the bounded drift perturbation by Girsanov costs $O_R(|\epsilon|)$ in total variation on stopped paths by the exponential martingale second moment. The tilt differs from one by $O_R(|\epsilon|)$ there. The same proof gives convergence for each fixed input uniformly over times in $[0,1]$ by cutting off that input at infinity and using the uniform operator bound. Continuity and the vanishing-tail property follow by localization first for bounded compactly supported inputs.

The Gaussian time-one operator has a simple eigenvalue one separated from the rest. Indeed its powers converge in norm to $h\mapsto\pi_0(h){\bf1}$ by the tail bound (uniform for times at least one by the drift inequality) and weighted convergence of Gaussian transition densities on bounded initial sets. Norm convergence of powers to the projection implies spectral radius below one on the complement by submultiplicativity. Thus resolvent integration around one and around a disk strictly inside the unit circle containing the remaining spectrum gives a single simple eigenvalue $\zeta_\epsilon$ near one, with projection and normalized left eigenfunctional converging to the Gaussian ones. All other powers are exponentially smaller. This follows from the uniformly convergent resolvent Neumann series on those contours and preservation of the rank of projections at norm distance below one.

For local coherence the endpoint factors are $e^{-il\cdot u}$ and $e^{il\cdot u}$. The leading coefficient at zero coupling is $|\pi_0(e^{il\cdot u})|^2>0$. The convergence just proved, including over the fractional time left after the integer steps, and the uniform invariant exponential moments keep the coefficient away from zero. The independent mean Brownian factor gives $\Gamma=D_0-\log|\zeta_\epsilon|$.

## Computing the real part

Let $\bar f=\pi_0(f)$ and solve $-\mathcal L_0\phi=f-\bar f$ by integrating the centered Ornstein–Uhlenbeck semigroup, giving a real quadratic polynomial. For $h=1+i\epsilon\phi$ one has
$$
 (\mathcal L_\epsilon+i\epsilon f-i\epsilon\bar f)h
 =\epsilon^2[\,i b\cdot\nabla\phi-(f-\bar f)\phi\,]=:\epsilon^2 r .
$$
Apply the time-one variation formula from Itô's rule, justified by the exponential moment bound, then the normalized left eigenfunctional. Since $r$ is a fixed polynomial, convergence on $[0,1]$ gives
$$
 \zeta_\epsilon=e^{i\epsilon\bar f}+\epsilon^2\pi_0(r)+o(\epsilon^2).
$$
The slope-drift perturbation contributes only to the frequency at this order. The real decay correction is $\epsilon^2\int_0^\infty\operatorname{Cov}_0(f(u_0),f(u_t))dt$.

Write $u=m+z$ under $\pi_0$. Linear and centered quadratic parts have zero cross covariance by Gaussian parity. Each pair contributes
$$
 S_j |m_j|^2 e^{-\alpha_j t}\cos(\omega_j t)+S_j^2 e^{-2\alpha_j t}.
$$
The second term follows by Wick contraction of the squared Euclidean norm of a real two-component Gaussian, including the factor $1/2$ in $f$. Integrating proves the split. Changes in transport coefficients, noise, additional modes or stronger nonlinear coupling lie outside the expansion. The full lattice and the phase model need separate calibration for quantitative comparison.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
