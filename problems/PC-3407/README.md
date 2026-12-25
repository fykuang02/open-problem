# Mixing from the mixed interior by purification and two competing residence scales

**PC-3407, partial result.** I give a sufficient condition with no smallness assumption on the Lipschitz constant of the state feedback, for qubits with three efficient diffusive measurement channels and **zero unobserved noise**. The invariant law is singular relative to three-dimensional volume. The mixing estimate includes every mixed initial state. A family of Hamiltonian controllers realizes two explicitly different metastable scales while suppressing mean stationary leakage.

The question comes from [the control review](https://arxiv.org/abs/2609.06111). Isotropic diffusion of a pure state and purification under three-axis monitoring are established physics, see [Ruskov, Korotkov and Mølmer](https://arxiv.org/abs/1006.2013). Compare the fixed-coefficient trajectory results of [Benoist et al.](https://arxiv.org/abs/1907.08485). The sufficient conditions and the two-rate example reported in [#339](https://github.com/OpenRSI-Foundation/physics-commons/issues/339), and the scalar verifier [#1524](https://github.com/OpenRSI-Foundation/physics-commons/issues/1524), concern different mechanisms. Here a nonlinear control rotates the state, potentially with arbitrarily large angular drift. The argument uses radial approach to the boundary followed by mixing intrinsic to that boundary.

## Model and theorem

Let $\rho=(I+r\cdot\sigma)/2$, where $\sigma$ are the Pauli matrices and $|r|\le1$. Choose a unit vector $e$ and target the $+1$ eigenline of $e\cdot\sigma$. The leakage is $(1-e\cdot r)/2$. Monitor the three Hermitian operators $\sqrt{\kappa}\sigma_j$ with independent innovations and unit efficiency, $\kappa>0$. Set $H(\rho)=\Omega(r)\cdot\sigma/2$ with any Lipschitz $\Omega$ on the ball. Write
$$
 D=2\kappa,\quad b(r)=\Omega(r)\times r,\quad B=\sup|b|,\quad M=\operatorname{Lip}(b),\quad C=2M+4D.
$$
Let $P_t$ denote the transition kernel. There is a unique invariant law $\nu$. With $W_1$ defined by trace norm (Euclidean distance of Bloch vectors), for all $0\le u\le t$,
$$
 \sup_r W_1(P_t(r,\cdot),\nu)
 \le \exp[-2D(t-u)+Cu/2]+2(1-\delta)^{\lfloor Du\rfloor},
 \qquad \delta=\tfrac1{16}\exp[-B^2/(2D^2)].
$$
For instance $u=2Dt/(4D+C)$ gives an exponentially small bound. Moreover
$$
 \frac12-\frac{B}{4D}\ \le\ \mathbb E_\nu[(1-e\cdot r)/2]\ \le\ \frac12+\frac{B}{4D}.
$$
Even at large $B$ each hemisphere has probability at least $\delta$, so mean leakage and mean fidelity are both at least $\delta/2$.

## Proof

The Itô equation reads
$$
 dr=(b(r)-2Dr)\,dt+\sqrt{2D}(I-rr^\top)\,dW .
$$
Indeed the dissipator for each monitored operator is $\kappa(\sigma_j\rho\sigma_j-\rho)$, and the corresponding innovation coefficient is $\sqrt{\kappa}(\sigma_j\rho+\rho\sigma_j-2r_j\rho)$. Even the exact target has two nonzero transverse innovations. For $a=1-|r|^2$ the product rule gives
$$
 da=-2D(3-|r|^2)a\,dt-2\sqrt{2D}\,a\, r^\top dW .
$$
This scalar multiplicative equation keeps the ball and the sphere invariant (extend locally beyond the ball and stop before leaving a larger ball). Boundedness gives global strong solutions and the Feller property. Hence $\mathbb E a_t\le e^{-4Dt}$, and all invariant probabilities are supported on the sphere.

On the sphere the generator is $D\Delta_{S^2}+b\cdot\nabla_{S^2}$. At time $1/D$ without drift its kernel relative to uniform area is bounded below by $1/2$. Indeed the spherical harmonic expansion has constant term 1 and the remainder is bounded in absolute value by $\sum_{\ell\ge1}(2\ell+1)e^{-\ell(\ell+1)}<1/2$ by the addition theorem (the first ratio is $5e^{-4}/3$ and the ratios decrease). For an endpoint event $A$ of area fraction at least half, apply Girsanov to remove the tangent drift with control $b/\sqrt{2D}$. The second moment under the drifted law of the density of the drift-free law on paths is at most $\exp[B^2/(2D^2)]$ by the exponential martingale with doubled bounded integrand. Cauchy–Schwarz gives $P_{1/D}(r,A)\ge\delta$ for all pure $r$. Comparing any two pure starts on the larger of an event and its complement gives total variation contraction coefficient at most $1-\delta$. Compactness and the Feller property give existence, and iteration gives uniqueness and the stated second term using the diameter 2. Stationarity applied to $e\cdot r$ gives the mean bounds.

At time $t-u$, project radially to the sphere, choosing any measurable value at the origin. The expected squared displacement is at most $\mathbb E a_{t-u}$. Couple the remaining evolutions synchronously. The difference of the diffusion matrices has Hilbert–Schmidt norm at most $2\sqrt{2D}$ times the current distance, by expanding $rr^\top-ss^\top$. Including the linear drift, the expected squared distance grows at rate at most $C$ times itself. Grönwall and the triangle inequality prove the estimate. Starting at an interior point, total variation convergence to this law actually fails at every finite time by strict positivity of $a_t$.

## A controller with two residence scales

Write $z=e\cdot r$. Choose
$$
 \Omega(r)=D F'(z)(r\times e)+\omega(z)e
$$
for smooth $F,\omega$. On the sphere the first term produces the drift $D\nabla_{S^2}F(z)$ and the second a divergence-free rotation tangent to the level sets. Thus the invariant law has density proportional to $e^{F(z)}$ against area, by integration by parts and uniqueness. In particular its leakage distribution follows by one-dimensional quadrature. On the sphere the generator applied to a function of $z$ is
$$
 D e^{-F(z)}\frac{d}{dz}\left[(1-z^2)e^{F(z)}\frac{d}{dz}\right].
$$

Fix $-1<c<0$, set $F(z)=k(z-c)^2$ and take $k\to\infty$. For the two basins separated at $c$ let $T_\pm$ be the first hitting time of $z=c$ starting at the corresponding pole. Put $d_+=1-c$, $d_-=1+c$. Then
$$
 \mathbb E_\nu[(1-z)/2]\sim\frac1{4kd_+},
 \qquad
 \mathbb E T_\pm\sim
 \frac{\sqrt{\pi}\exp(kd_\pm^2)}{4D(1-c^2)d_\pm k^{3/2}} .
$$
In fact
$$
 \mathbb E T_+=D^{-1}\int_c^1
 \frac{e^{-F(y)}}{1-y^2}\int_y^1 e^{F(s)}\,ds\,dy .
$$
Replacing the outer upper limit by $z$ gives a nonnegative bounded solution to the mean exit equation with smooth extension at the pole by cancellation. Itô stopping first bounds the expectation and then gives equality by dominated convergence. For $T_-$ reflect $z,c$. On $[c,c+\epsilon]$ with $0<\epsilon<d_+$ the inner integral is uniformly asymptotic to $e^{kd_+^2}/(2kd_+)$ by endpoint Laplace asymptotics. Outside this interval bound it by $(1-y)e^{kd_+^2}$, giving exponentially smaller contribution. The outer Gaussian half integral yields the stated factor. For the invariant law the north endpoint dominates exponentially and $2kd_+(1-z)$ approaches a mean-one exponential in distribution and in mean by the same endpoint rescaling (the south half is exponentially small). This proves the leakage estimate independently of the azimuthal rotation.

Run `python -I -B check.py` with NumPy and SciPy for radial identities and separate quadrature checks. Residence times here refer to pure starts at the poles. No observation-based controller or inefficient measurement is treated.
