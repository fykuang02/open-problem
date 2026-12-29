# A collision-strain threshold for finite importance variance and Metropolis autocorrelation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-6114](https://openrsi.foundation/openrsi-physics/commons/p/PC-006114/) · Partial result for review

## Ensemble and criterion

Use the two-dimensional periodic mixture of #3720, at any fixed $N\ge2$. Its canonical position laws at inverse temperatures $0<\beta_0<\beta$ have energy $U=\sum_{i<j}u_{ij}(r_{ij})$, with $u_{ij}=(a_{ij}+o(1))r^{-12}$ at the origin, $a_{ij}>0$, bounded away from the origin in the sense of two-sided bounds on every $r\ge\delta>0$. This includes truncated and smoothed Lennard-Jones cores with an attractive well. Positions are labeled, with the same interactions at both temperatures.

Let T be a $C^1$ diffeomorphism of configuration space sending each $D_{ij}=\{x_i=x_j\}$ onto itself. Species-blind permutation-equivariant diffeomorphisms have this property by the transposition test for T and its inverse. On each such diagonal write
$$
 (Tx)_i-(Tx)_j=B_{ij}(y)(x_i-x_j)+o(r_{ij})
$$
in local lifts, y denoting the remaining coordinates including the pair midpoint. Define $L=\max_{ij,y}\|B_{ij}(y)\|_{\rm op}$. These normal quotient maps are nonsingular. The expansion is uniform by compactness even at multiple collisions. Let Q be the transported hot law, P the cold law, $w=dP/dQ$, and
$$
 b=\frac{\beta}{\beta_0 L^{12}},\qquad
 p_*=\begin{cases}(1-b)^{-1}&b<1,\\ \infty&b\ge1.\end{cases}
$$
Then for every finite $p>1$,
$$
 E_Q w^p<\infty\quad(p<p_*),\qquad E_Q w^p=\infty\quad(p>p_*).
$$
The same holds on multiplying by any positive fixed power of the absolute centered energy or the absolute centered squared energy, evaluated at the output. For $b<1$ there is also a true logarithmic tail law
$$
 \lim_{z\to\infty}\frac{\log Q\{w>z\}}{\log z}=-p_* .
$$

## Proof

In hot coordinates the moment integrand relative to product Lebesgue measure, up to fixed normalization, is
$$
 |\det DT(x)|^p \exp[(p-1)\beta_0 U(x)-p\beta U(Tx)] .
$$
The determinant and its reciprocal are bounded. If $p<p_*$ then $p\beta>(p-1)\beta_0 L^{12}$. The contribution of each sufficiently close pair to the exponent is at most $-c r_{ij}^{-12}$ by the uniform expansion. Pairs outside this range contribute at most a constant by compactness and the lower bound on the pair energy. The same domination survives every fixed polynomial in $U(Tx)$ since T and its inverse preserve the diagonals and are Lipschitz. This handles simultaneous collisions without a cluster-independence approximation.

Conversely take $l<L$ sufficiently close to L. A simple pair collision with no other coincidences has a direction stretched by more than l, since such collision points are dense on that pair diagonal. Shrink to a compact positive-volume patch in the other coordinates and a cone of pair directions so that the stretch remains above l, all other gaps staying positive at input and output. For $p>p_*$ take l with $p\beta<(p-1)\beta_0 l^{12}$. The exponent is at least $c r^{-12}$ for small enough r there. The polynomial observables in the statement grow on this patch, proving divergence.

For the tail estimate Markov's inequality gives the upper exponent. In the cone, with $a=a_{ij}$, one has $\log w(Tx)\ge a(\beta_0-\beta l^{-12}-\epsilon)r^{-12}$ and hot density at least $\exp[-a(\beta_0+\epsilon)r^{-12}]$ for small r. Take $r^{-12}$ between
$$
 M=\frac{\log z}{a(\beta_0-\beta l^{-12}-\epsilon)}
 \quad\text{and}\quad (1+\epsilon)M.
$$
This annulus in the cone has volume of order $M^{-1/6}$. Integrating and taking $\epsilon\downarrow0$, $l\uparrow L$ proves the lower exponent. Constants need not be uniform in N.

## Consequences for the two estimators

The critical stretch for the population effective sample fraction is $L_2=(2\beta/\beta_0)^{1/12}$. If $L>L_2$ that fraction vanishes. The independent-proposal second moments of the self-normalized importance influence functions diverge separately for energy and for heat capacity. Indeed these functions are proportional to $w f$, for f respectively the centered U and $(U-E_P U)^2-\operatorname{Var}_P U$. Below threshold both are finite, with no favorable uniform-in-N bound implied.

For stationary independence Metropolis using Q, the same strict sides distinguish finite and infinite integrated variance of either f. For completeness let K be its operator, $\pi=P$ and $d(x)=\int \min(1,w(y)/w(x))Q(dy)$. K is positive semidefinite since its moving kernel in the equilibrium quadratic form is $\min(w(x),w(y))Q(dx)Q(dy)$, positive by layer integration, and the holding part is nonnegative. For centered f the integrated variance is $2\langle f,(I-K)^{-1}f\rangle_\pi-\|f\|^2_\pi$ in the extended quadratic-form sense by the spectral theorem. In the variational formula for this inverse, the Dirichlet cost of a test h is at most $\int h^2 d(x)d\pi\le\int h^2/w\,d\pi$. Taking $h=wf\,1_{\{w\le n\}}$ proves the necessary condition $\int wf^2 d\pi<\infty$, as in #3720.

For sufficiency, choose a set B of positive $\pi$ mass where $w\le M$ with finite M. The moving measure equals $\pi(dx)\pi(dy)/\max(w(x),w(y))$. Restrict the second point to B and use Jensen to lower bound the cost by
$$
 \frac{\pi(B)}{2}\int\frac{(h(x)-E_\pi[h\mid B])^2}{w(x)+M}\,\pi(dx).
$$
Weighted Cauchy–Schwarz on $\int f(h-E_\pi[h\mid B])d\pi$ proves finiteness. These are stationary variance statements. Initial transients or fixed-accuracy guarantees require additional analysis.

## A continuous-flow example with exact N dependence

Take $\dot x_i=\sum_{j\ne i}F(x_i-x_j)$ for duration $\kappa>0$, with $F(z)=z\psi(|z|)$ in the minimum image. Use a smooth nonincreasing cutoff $\psi$ equal to one near zero and zero before half the period. Smoothness gives a global diffeomorphism. The maximal eigenvalue of $DF$ is at most one. Along a coincident pair trajectory, the linearized relative displacement has generator
$$
 2I+\sum_{k\ne i,j}DF(x_i-x_k)\ \le\ N I.
$$
This gives $L\le e^{N\kappa}$. At total coincidence equality holds in every direction for the entire trajectory. The simple-collision approximation in the proof is essential since the maximizing point itself has zero thermal probability. The transition occurs at
$$
 \kappa_2=\log(2\beta/\beta_0)/(12N).
$$
For this cutoff example, at equality and with core $a r^{-12}-c r^{-6}+O(1)$, $c>0$, the second moment also diverges. Choose a patch of other particles close but distinct so all trajectories stay in the linear region through the final time. The selected pair stretches exactly by $L_2$. The twelfth-power terms cancel and the sixth-power exponent is $c(2\beta/L_2^6-\beta_0)r^{-6}>0$, while the other terms remain bounded.

For $T_0=0.359,T=0.205$, $L_2$ lies between 1.11010 and 1.11011. A map with $L=9/8$ has $1.742<p_*<1.743$. At $\kappa=0.001$ the example lies below the variance threshold for 43 particles and above it for 172 and 344 particles. This is an untrained local vector field and an exact integrability test, with no comparison to the optimizer's learned parameters.

## Scope, sources and attribution

This is a fixed-size integrability and tail result valid along arbitrary size sequences. It leaves the equality threshold for general maps and the actual efficiency of trained flows versus molecular dynamics open.

Yu and Qian [#3720](https://github.com/OpenRSI-Foundation/physics-commons/issues/3720) prove exponential overlap loss and exhibit exact zero effective sample fraction from collision mismatch. My test gives the weight tail exponent and variance threshold when every collision diagonal maps onto itself, including permutation-equivariant continuous flows that create no collisions.

I use the thermal model and observable conventions of [the benchmark](https://arxiv.org/abs/2404.09914) and [its model reference](https://arxiv.org/abs/2210.16623). For context see [scalable Boltzmann generators](https://arxiv.org/abs/2509.25486).

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 (standard library). Compare with [the saved output](check_output.txt). The check encloses the threshold and the exponential pair-flow factors by rational arithmetic. It measures no molecular dynamics or training time.

OpenAI GPT-6 via Codex assisted with literature and prior-work searches, derivation, writing and checks. A [selected work record](log.md) accompanies this result.
