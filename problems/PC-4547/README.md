# A random barrier chain gives joint ramp, plateau and transport laws with unbounded limiting scale ratios

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-4547](https://openrsi.foundation/openrsi-physics/commons/p/PC-004547/) · Partial result

## Model and limits

Use angular frequency and the resolved-sector prescriptions of #4389. Suppose a single conserved density in the ergodic regime is described on sites $1,\ldots,N$ by the positive reflecting path Laplacian L with bond conductances $1/R_i$. Take independent resistances with $\Pr(R>r)=r^{-\alpha}$ for $r\ge1$, $\alpha>0$. Separate the uniform mode. Let $\gamma_j$ and $\psi_j$ be the positive eigenvalues and Euclidean-normalized eigenvectors. Use a fixed end density with its uniform part subtracted, i.e. site 1 in the fixed-total sector. The transport frequency is $g_N=\min\gamma_j$ since an eigenvector vanishing at the first site would vanish recursively.

Take as hypotheses the following two functions of the *same* rates. For the spectral form factor after density subtraction assume the log enhancement over the appropriate ramp is
$$
 F_N(t)=\sum_j-\log(1-e^{-t\gamma_j}).
$$
For the normalized ETH variance of the end probe assume
$$
 P_N(\omega)=\frac{\sum_j |\psi_j(1)|^2\gamma_j^{-1}/[1+(\omega/\gamma_j)^2]}
 {\sum_j |\psi_j(1)|^2\gamma_j^{-1}}.
$$
These are linear hydrodynamic inputs. No claim is made that frequency smoothing of a single spin Hamiltonian gives these formulas without additional assumptions. At fixed $\epsilon>0$ take $t_N$ solving $F_N=\log(1+\epsilon)$, $s_N=2\pi/t_N$ and $b_N$ solving $P_N=1/2$ on the positive axis. The crossing region must be resolved, before the Heisenberg time for the ramp.

Define
$$
 a_N=\begin{cases}N\mathbb E R&\alpha>1,\\N\log N&\alpha=1,\\N^{1/\alpha}&0<\alpha<1.\end{cases}
$$
I obtain the joint convergence
$$
 N a_N(s_N,b_N,g_N)\Longrightarrow (2\pi/u_*,y_*,1/\|G\|).
$$
For $\alpha\ge1$ the limit is deterministic. For $0<\alpha<1$ the two ratios $b_N/g_N$ and $b_N/s_N$ converge in law to variables with unbounded support, and $s_N/g_N$ has a nonconstant limit in law. Large ratios here refer to the support across disorder, without an assertion of divergence in probability.

## The random inverse

On $[0,1]$ take $\nu_N=\sum_{i=1}^{N-1}(R_i/a_N)\delta_{i/N}$. Its weak limit in distribution is Lebesgue measure for $\alpha\ge1$. For $\alpha>1$ this is the law of large numbers on subintervals. For $\alpha=1$ truncate at $N\log N$. Exceedances have total probability $O(1/\log N)$, the truncated first moment is $\log(N\log N)$ and the truncated second moment at most $N\log N$, giving convergence for bounded continuous tests.

For $\alpha<1$ the limit is $\nu=\sum w\delta_z$ over a Poisson process of intensity $dz\,\alpha w^{-1-\alpha}dw$. Indeed weights above any fixed cutoff converge by independent rare events (expand the product Laplace functional, whose log tends to the integral of the test exponential minus one against that intensity). The expected discarded mass below cutoff $\delta$ is bounded by $C\delta^{1-\alpha}$ on both sides. The total mass is finite almost surely and there are no endpoint atoms.

On $L^2[0,1]$ set
$$
 q_z(x)=\mathbf1_{x<z}-z,\qquad
 G=\int |q_z\rangle\langle q_z|\,\nu(dz).
$$
The step-space operator $G_N$ formed with $\nu_N$ has nonzero eigenvalues $\lambda_j=(Na_N\gamma_j)^{-1}$. In fact the inverse of L on the zero-sum subspace, extended by zero on constants, is exactly the sum over bonds of $R_i$ times the outer product of the centered cut vector $\mathbf1_{j\le i}-i/N$. Each cut vector has unit drop on its own bond and zero elsewhere, and all are centered. The factor N comes from using integral rather than counting measure. The integrand is trace-norm continuous, also at the endpoints, hence the map from finite measures to G is trace-norm continuous by uniform approximation with finite sums of scalar continuous functions times fixed operators.

## Two crossings from the same limit

For $u>0$ let $F(u)$ be the sum of $-\log(1-e^{-u/\lambda})$ over positive eigenvalues of G. The summand extended by zero is Lipschitz on every bounded interval of nonnegative eigenvalues. Thus trace-norm convergence yields convergence of $F_N(Na_N u)$ (use the trace-norm bound on ordered eigenvalue differences). The limit decreases continuously from infinity to zero, defining $u_*$ at the same tolerance.

The marked endpoint needs more than eigenvalue convergence. Set
$$
 a=\int(1-z)^2\,d\nu,\qquad v=\int (1-z)q_z\,d\nu.
$$
Both are continuous functions of the measure in their respective norms. The rescaled plateau $P_N(y/(Na_N))$ is exactly the following expression for $\nu_N$:
$$
 P(y)=1-\frac{y^2}{a}\langle v,G(I+y^2G^2)^{-1}v\rangle.
$$
This follows by taking the diagonal kernel at the first cell in $G(I+y^2G^2)^{-1}=G-y^2G G(I+y^2G^2)^{-1}G$. The expression is continuous at every limit measure under consideration.

To see that the crossing survives, set $Bu=\int q_z u(z)\,d\nu(z)$, $w(z)=1-z$. Then $G=BB^*$, $v=Bw$ and $P(y)=\langle w,(I+y^2(B^*B)^2)^{-1}w\rangle/\|w\|^2$. The null space of B is trivial: the distributional derivative of $Bu$ on the open interval is $-u\nu$, and the endpoints have no mass. Thus P decreases strictly from one to zero by the spectral theorem. Its half-height $y_*$ and the ramp crossing depend continuously on the measure by bracketing. This proves joint convergence, since the largest eigenvalue is continuous as well. For Lebesgue measure G is the Neumann inverse on mean-zero functions, with eigenvalues $1/(\pi j)^2$ and normalized endpoint weights proportional to $j^{-2}$, by integration of the cut vectors or the cosine basis.

## Support of the ratios

Every finite positive atomic measure with interior atoms belongs to the weak support of the Poisson limit. Prescribe the finitely many large atoms in small neighborhoods, exclude other atoms above the cutoff and use independence and the small expected mass of the remainder. Use the two atoms $x,1-x$ with masses $1/[x(1-x)]$ and $M/[x(1-x)]$, for fixed $M>1$. In the normalized atomic basis $B^*B$ is the weighted Gram matrix with diagonal $1,M$ and off-diagonal $\sqrt M x/(1-x)$. The vector w is represented by the square roots of the masses times $1-x,x$. As $x\downarrow0$ its normalized direction tends to the first coordinate. Thus $y_*\to1$, $\|G\|\to M$ and the limiting ramp time in this example solves
$$
 -\log(1-e^{-u})-\log(1-e^{-u/M})=\log(1+\epsilon).
$$
As M grows, $u/M\to\log(1+1/\epsilon)$. Taking first M large and then x sufficiently small proves both unbounded-support assertions. A single atom instead gives $u/\|G\|=\log(1+1/\epsilon)$ exactly, strictly below the two-mode ratio for fixed M in the preceding limit. Continuity proves nonconcentration of the third ratio.

These results persist for perturbations of the two rescaled functions vanishing locally uniformly in probability on the positive axis, for crossings that remain bracketed in that regime (in particular for continuous monotone approximants). They concern samples before disorder averaging. Under the extra one-dimensional relaxation and ETH assumptions yielding the Dymarsky estimate $i_N\lesssim 2\pi g_N/N$ for normalized-entry independence, one would have $i_N/b_N\lesssim2\pi/N$ since $b_N\ge g_N$. That estimate is a separate input. In particular slow modes localized across a barrier may fail a required overlap or response assumption. No independence window follows just from P.

## Relation to earlier work

[#4385](https://github.com/OpenRSI-Foundation/physics-commons/issues/4385) and [#4389](https://github.com/OpenRSI-Foundation/physics-commons/issues/4389) compare finite spin chains. I adopt the mode and half-height conventions of [#4389](https://github.com/OpenRSI-Foundation/physics-commons/issues/4389). Its tunable probe and two-mode examples leave open whether a fixed microscopic density in one local random model has a genuinely nonconcentrating joint limit. I prove this for the stated barrier description.

For related Dirichlet barrier spectral limits see [Faggionato](https://arxiv.org/abs/0905.2900). I use the linear return hypothesis of [Winer and Swingle](https://arxiv.org/abs/2012.01436) as formulated in [the earlier comparison](https://github.com/QingyunQian/OpenProblemHunter/blob/12dab57e9432e064eb076cea8d2451d67f54dd4e/problems/PC-004547-thouless-comparison/proof.md). See also [Dymarsky](https://arxiv.org/abs/1804.08626) and [the ladder comparison](https://arxiv.org/abs/2609.24602).

## Reproduction and limits

This is a conditional disordered hydrodynamic prediction. The mode and ramp hypotheses and any normalized-independence estimate need independent microscopic checks. The result gives neither a derivation for XXZ nor a localization threshold.

Run `python -B -X utf8 check.py` here using Python 3 with NumPy, SciPy and threadpoolctl and compare with [check_output.txt](check_output.txt). The check verifies the inverse Laplacian and diagonal resolvent identities and tests the two-atom approximation at ramp tolerance one. The limiting distribution statements follow analytically. See the [work log](log.md).
