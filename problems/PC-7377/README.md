# Gaussian fluctuations of harmonic quadrature errors for activated random walk

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-7377](https://openrsi.foundation/openrsi-physics/commons/p/PC-007377/) · [Research log](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, writing and verification. Research note for expert review.

The filled-region weak limit was addressed in [#7556](https://github.com/OpenRSI-Foundation/physics-commons/issues/7556) and [#10345](https://github.com/OpenRSI-Foundation/physics-commons/issues/10345). The latter also proves a local theorem, with a contact-point qualification in [#10346](https://github.com/OpenRSI-Foundation/physics-commons/issues/10346). Here the question is how accurately a *random final configuration* integrates harmonic functions. We identify its joint fluctuation law, with a covariance given entirely by the input and output measures. No independence assumption on terminal sleepers is needed.

## Result and inputs

Write $L=1/\epsilon$, $m=L^d$, and use unscaled lattice coordinates for sites $x$. Fix the parameters and bounded open $A$ with null boundary from the card. Let $I_L(x)=1_A(x/L)$, $S_L(x)$ the terminal sleeper bits, $\mu=1_A\,dz$, $\nu=\rho 1_\Omega\,dz$ the quadrature output at $\rho=\zeta_a$. We use two results from Bo Chen's #10345 as hypotheses.

* [Macroscopic theorem (3)](https://github.com/bochencs/pc7377-arw-quadrature-inequality-limit/blob/682461ea08a5e7ea115d4c4c1eaa337bbdd702f4/PROOF.md) gives weak convergence in probability of the normalized sleeper measure to $\nu$.
* [Outer estimate (D3)](https://github.com/bochencs/pc7377-arw-quadrature-inequality-limit/blob/682461ea08a5e7ea115d4c4c1eaa337bbdd702f4/SUPPORTING_DENSITY.md) gives confinement of every visit to $|x|<BL$ except with probability $O(e^{-cL})$, for sufficiently large fixed $B$. Indeed take a ball containing the input with radius $aL$ and use (D3) with $r=bL$ so large that $\alpha r^d$ exceeds the entire deterministic particle count $N_L=O(m)$. Increase $B>a+2b$.

These community inputs have not been independently reproved here. In fact the argument applies whenever the normalized initial and final measures have deterministic weak limits, the initial counts are deterministic with $N_L=O(m)$, and confinement has probability tending to one.

For a finite list of real functions $H$ harmonic and smooth on a neighborhood of the closed radius-$B$ ball, take lattice functions $H_L$ exactly discrete harmonic inside $|x|<BL$, converging uniformly to $H(x/L)$ there and on its exterior neighbors. Values farther out may be chosen arbitrarily. Then the vector with coordinates
$$
 Y_L(H)=m^{-1/2}\sum_x H_L(x)(S_L(x)-I_L(x))
$$
converges in law to a centered Gaussian vector with covariance
$$
 Q(H,K)=\int HK\,d(\nu-\mu).                                      \tag{1}
$$
In particular this signed integral gives a positive semidefinite form on harmonic tests. For the centroid numerator, use $H(z)=z_i$ without any lattice correction. For a ball of radius $r$ at zero, (1) for the coordinates gives the identity matrix times
$|A|r^2(\rho^{-2/d}-1)/(d+2)$ by radial integration. Here the concentric ball of equal weighted mass is a quadrature domain by the spherical mean inequality for superharmonic functions.

## Exact lattice tests

One choice is the harmonic extension of the sampled exterior data by stopped simple random walk. Taylor expansion and $\Delta H=0$ bound the one-step mean defect by $O(L^{-4})$. The mean exit step count is $O(L^2)$ by stopping $|X_j|^2-j$ at exit or step $n$, then letting $n$ increase. Telescoping bounds the uniform correction by $O(L^{-2})$. Hence when $d\le3$ the conclusion holds directly for the uncorrected smooth tests since the resulting error is $O(L^{d/2-2})$. In every dimension harmonic polynomials of degree at most three are already exactly discrete harmonic by symmetric differences. The formula uses the actual discrete input for centering. A rough boundary need not give an adequately small deterministic quadrature error at the fluctuation scale.

## A product martingale

It suffices to handle a fixed real linear combination $H_L$ of the tests. Stop the process on stabilization or at the first jump outside the ball, retaining the particle just outside in the latter case. At any stage put
$$
 P_L=\prod_{i=1}^{N_L}(1+i_{\rm c}H_L(X_i)/\sqrt m),
 \qquad i_{\rm c}=\sqrt{-1},
$$
where $X_i$ is the position of label $i$, asleep or active. A sleep or awakening leaves this product unchanged. Conditional on which particle jumps, its direction is uniform, so the conditional mean of the changed factor equals its previous value. Thus in event order $P_L$ is a martingale. Its modulus is at most $\exp(N_L\|H_L\|_\infty^2/(2m))=O(1)$, using the norm on the stopped region, and the initial modulus is at least one. Stopping is legitimate by bounded convergence. With finitely many particles inside a finite ball, from each nonabsorbed state there is a positive-probability sequence of jumps to exit, which also ensures almost sure stopping.

Let $S'_L$ be the resulting counts. The expectation of the terminal to initial product ratio is one. Expanding the logarithm of each factor at 1 shows
$$
 1=\mathbb E\exp\left(
 i_{\rm c}Y'_L(H)+\tfrac12 Q'_L(H)+O(m^{-1/2})\right),
 \qquad Q'_L(H)=m^{-1}\sum_x H_L(x)^2(S'_L(x)-I_L(x)),
$$
with primes indicating stopped counts. The positive sign comes from the square of the imaginary unit. The remainder is uniform since $N_L=O(m)$. By confinement, uniform approximation, Riemann sums and the weak limit (using a bounded continuous extension), $Q'_L(H)\to Q(H,H)$ in probability. The real exponential is bounded uniformly, so it can be replaced inside the expectation by the deterministic limit at cost $o(1)$. Consequently
$\mathbb E e^{i_{\rm c}Y'_L(H)}\to e^{-Q(H,H)/2}$. The modulus bound for characteristic functions forces $Q(H,H)\ge0$. Removing the stop changes the characteristic function by $o(1)$. Applying this to all real coefficients proves (1).

This concerns harmonic projections. It does not give a fluctuation law for arbitrary bounded continuous tests or for individual contact points. The check verifies the lattice correction for a quartic harmonic and the exact two-particle product and second-moment identities by enumerating stopped paths in a small interval.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with Python 3.11 or later. Only the standard library is needed. This finite check does not certify the asymptotic proof.
