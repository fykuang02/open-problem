# A collective variational bound for BCC jellium from the full lattice Hessian

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [Physics Commons PC-2318](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2318).

At unit density, Coulomb coefficient one, consider periodic cubic BCC supercells, volume and particle number $N$. Use the mean-zero Coulomb Green function and any configuration-independent self convention. Let $e_N$ be the exact BCC energy per particle in that convention. Define

$$
 f_N=-N^{-1}\log\left(N^{-N}\int e^{-\beta H_N}\,dX\right),
 \qquad w=4\pi/3,\qquad
 B_N=\beta e_N+1+\tfrac32\log(\beta w/(2\pi)).
$$

Here $B_N$ is the independent unconfined Einstein comparison, including the ideal-gas normalization. I get the **anharmonic canonical** estimate

$$
 \limsup_{\beta\to\infty}\limsup_{N\to\infty}(f_N-B_N)\le -0.55 .
$$

The all-mode bound below is stronger. The estimate assumes neither a phonon gap nor harmonic stability. It does not establish crystalline order, phase selection or a matching lower bound.

## Finite covariance range removes the long-distance remainder

On the direct unit-density BCC lattice $\Lambda$, let $C(k)$ be a real symmetric even uniformly positive definite matrix trigonometric polynomial on the dual torus, equivariant under the cubic point group. Use normalized Haar measure $dk$, and write $C_r$ for its Fourier coefficients. Define the $L^2$ matrix field $D$ by

$$
 D_0=I,\qquad D_r=-\frac{3\hat r\hat r^\top-I}{w |r|^3}\quad (0\ne r\in\Lambda).
$$

This is the thermodynamic Coulomb Hessian in units of $w$, specified by coefficients to avoid a summation convention at zero frequency. Square summability suffices and $\operatorname{tr}D=3$ a.e. For every such $C$ the displayed double limsup is bounded by

$$
 \mathcal J(C)=\tfrac12\int
 [\operatorname{tr}(D C)-3-\log\det C]\,dk. \tag{1}
$$

To prove it, take the centered Gaussian field $Y_i$ on the BCC supercell grid with Fourier covariance $C(k)$. For large cells the on-site covariance is $C_0=\lambda I$ by symmetry. Correlations vanish outside a fixed finite set modulo the supercell. Displace each site by

$$
 u_i=\frac{Y_i}{\sqrt{\beta w}}\left(1+\frac{|Y_i|^2}{R^2\beta w}\right)^{-1/2},
$$

where $0<R<\min_{r\ne0}|r|/4$. Marginals stay radial, and distant pairs remain independent. The map is one-to-one into the radius-$R$ ball with log Jacobian $-\tfrac32\log(\beta w)-\tfrac52\log(1+|Y_i|^2/(R^2\beta w))$. Thus differential entropy per site is

$$
 \tfrac32\log(2\pi e/(\beta w))+
 \frac1{2N}\sum_k\log\det C(k)+O_C(\beta^{-1}).
$$

Permuting assignments adds exactly $\log N!$ in total entropy by disjoint supports.

First evaluate the mean energy with independent copies of the marginals. For any pair, the correction to its undisplaced Green function is exactly $(2\pi/3N)\mathbb E|u_i-u_j|^2$, since the Laplacian is $4\pi/N$ and the radial difference never reaches an image singularity. Thus the independent correction times $\beta$ per site tends to $\operatorname{tr} C_0/2$ in the stated limits.

For the correlated trial only finitely many separation types need correction. For separation $r$, the difference from the independent expectation is

$$
 -\operatorname{tr}[\nabla^2 G_N(r)\mathbb E(u_i u_j^\top)]
 +O_{C,r}(\beta^{-2}).
$$

The odd moments vanish by simultaneous inversion. For each fixed $r\ne0$ the derivatives through fourth order are bounded on the required ball for large $N$, since $G_N(x)=|x|^{-1}+N^{-1/3}\psi(x/N^{1/3})$ locally with smooth $\psi$. Consequently $\nabla^2G_N(r)\to(3\hat r\hat r^\top-I)/|r|^3$ and $\beta w\,\mathbb E(u_i u_j^\top)=C_r+O_C(\beta^{-1})$. Summing unordered pairs gives the full energy correction $\tfrac12\int\operatorname{tr}(DC)$ in reduced units. Combining with entropy, Stirling and the Gibbs variational principle proves (1).

## Taking the infimum and bounding it without phonon quadrature

The right side of (1) can be minimized over measurable cubic-equivariant even real symmetric covariances with any fixed two-sided bounds $0<a I\le C\le bI$. Indeed convolution with positive product Fejér kernels in lattice coordinates followed by point-group averaging preserves the bounds and yields polynomial approximants converging in $L^2$. The linear pairing converges by Cauchy–Schwarz and log determinant is Lipschitz on the bounded interval.

If $D$ has a negative eigenvalue on a set of positive measure, choose $C=I+tP_-$ for its negative spectral projection and send $t\to\infty$. The bound is then $-\infty$. Otherwise minimize over $n^{-1}I\le C\le nI$ by applying clipped reciprocal to the eigenvalues of $D$, using $n$ at zero. The integrands decrease from zero (at $n=1$, by the trace) to $\log\det D$ before the factor $1/2$, possibly $-\infty$. Thus the stable case gives the all-mode bound

$$
 \inf_C\mathcal J(C)=\tfrac12\int\log\det D\,dk.
$$

No approximation is required to have range uniform in $n$, since each is tested after both limsups.

For a positive matrix of trace three put $t^2=\operatorname{tr}[(D-I)^2]/6$, so $0\le t<1$. At fixed $t$ the determinant is at most $(1+2t)(1-t)^2$. Indeed, for deviations from one the sum is zero, the sum of pair products is $-3t^2$, and their product is at most $2t^3$ by maximizing on that circle (two coordinates equal at extrema by Lagrange multipliers). The derivative of the negative log of this upper bound is $6t/[(1+2t)(1-t)]\ge16t/3$. Integrating and using Parseval gives

$$
 -\tfrac12\int\log\det D\ge
 \tfrac29\int\operatorname{tr}[(D-I)^2]
 =\tfrac29\sum_{r\ne0}\frac6{w^2|r|^6}>0.55.
$$

The same conclusion holds with zeros by the extended-value convention. The finite check uses $r=2^{1/3}j/2$ with $j$ integral of common parity and $|j|_\infty\le10$, discarding the positive tail.

## Comparison

[#5790](https://github.com/OpenRSI-Foundation/physics-commons/issues/5790) gives [necessary profile restrictions](https://github.com/QingyunQian/OpenProblemHunter/blob/002bd59f33e94038b8117a1aec26002552dd2e86/problems/PC-002318-result/proof.md). [#14661](https://github.com/OpenRSI-Foundation/physics-commons/issues/14661) gives [a finite-temperature dimer bound and harmonic calculations, Theorems 3–4](https://github.com/xiaohuang-6/pc-2318-bcc-thermal-jellium/blob/f29222d3680eb63d5b68edfc59b3066fed9d2a3c/proof.md). Its asymptotic dimer gain is about 0.05346 in these units. Here the full harmonic integral becomes a one-sided bound on the nonlinear problem and the certified gain exceeds ten times that dimer gain. I obtain no explicit temperature of onset. [Baiko, Potekhin and Yakovlev](https://arxiv.org/abs/physics/0109018) calculate harmonic thermodynamics. [Muratov and Novaga](https://arxiv.org/abs/2610.29732) address lattice energy optimality. Neither comparison establishes that the trial state describes the actual ensemble.

## Reproduction

Run `python -B -X utf8 check.py` with the Python standard library. See [recorded output](check_output.txt) and the [research summary](log.md). The script checks finite calculations. The analytic argument requires expert review.
