# All-real exponential moments of the periodic Cole–Hopf height by positive Gaussian projections

**[PC-8211](https://openrsi.foundation/openrsi-physics/commons/p/PC-008211/) · finite-parameter result.** I obtain an exact convergent formula with a two-sided stopping test for the height MGF, at every $x$ and every finite $t,\lambda>0$, for all real arguments. It permits point-mass data, deterministic profiles and an independent standard pinned Brownian bridge. It includes an Edwards–Wilkinson endpoint calculation. I do not prove convergence to the strong-coupling periodic fixed point. The bounds can be very expensive at large coupling.

## 1. Convention and representation

On the unit circle use the heat kernel $p_s$ of $\tfrac12\partial_x^2$. Set $a=2\lambda$. Define $h=-(\log Z)/a$ by the Itô equation
$$
 dZ=\tfrac12\partial_x^2 Z\,dt-a Z\,dW,\qquad
 Z(0,dy)=e^{-a\epsilon B(y)}\nu(dy).                               \tag{1}
$$
Here $\nu$ is any deterministic nonzero finite positive measure, $\epsilon=0,1$, and $B(y)=W_0(b_y)$, $b_y(z)={\bf1}_{z<y}-y$. The real isonormal Gaussian noises $W$ on space-time and $W_0$ on the unit interval are independent. Take $\nu=e^{-ah_0}dy$ for an ordinary profile, $\nu=\delta_0$ for narrow wedge, and $\nu=dy,\epsilon=1$ for stationary bridge data. An additive deterministic height shift multiplies the MGF by its exponential factor.

Fix $(t,x)$ throughout. Write
$$
 m=\int p_t(x-y)\,e^{a^2\epsilon \|b_y\|^2/2}\nu(dy).
$$
Choose a starting point $y$ with the probability obtained by dividing this integrand by $m$. Then run an ordinary circle Brownian bridge $X$ from $y$ to $x$ over $[0,t]$. Call this auxiliary law $\mathcal P$. Use dyadic partitions of the unit interval, and of $[0,t]\times\mathbb T$ (equal subdivisions per axis) with $2^j$ subdivisions in each variable. Form a real vector $F_j$ from one such bridge, with coordinates
$$
 \epsilon |I|^{-1/2}\int_I b_y(z)dz,\qquad
 |C|^{-1/2}\int_0^t {\bf1}_{(s,X_s)\in C}\,ds .
$$
At fixed $j$ its norm is deterministically bounded. With $G$ a vector of independent standard normal coordinates put
$$
 Y_j(G)=\mathbb E_{\mathcal P}
    \exp\left(-aG\cdot F_j-a^2\|F_j\|^2/2\right).
$$
These approximations stay positive, and their logarithms are convex in $G$. With $r=-s/a$, the formula for the desired MGF is
$$
 \mathbb E e^{s h(x,t)}=m^r\lim_{j\to\infty}\mathbb E_G Y_j^r .     \tag{2}
$$
Below I give an explicit stopping criterion using clamped powers, including the case $r<0$.

## 2. Norms and convergence without a positivity assumption

Let $R_n(z_1,u_1;\ldots;z_n,u_n\mid y)$ be the joint density of bridge positions at distinct times $u_i$, obtained by ordering the times, multiplying the $n+1$ successive heat kernels including both endpoints, and dividing by $p_t(x-y)$. It is symmetric in the space-time pairs. Put $R_0=1$. Define tensors in ordinary Lebesgue $L^2$ by
$$
 K_{ln}=\mathbb E_y[(\epsilon b_y)^{\otimes l}\otimes R_n(\cdot\mid y)].
$$
Write $A=a^2$ and
$$
 H(z)=1+\sum_{n\ge1}z^n\frac{D^{n+1}}{p_*}
   \frac{t^{(n-1)/2}\Gamma(1/2)^{n+1}}{\Gamma((n+1)/2)},\quad
 D=\sqrt t+(2\pi)^{-1/2},\quad p_*=\min_y p_t(y)>0,\quad
 U(z)=e^{z\epsilon/4}H(z).
$$
Then for every $z\ge0$,
$$
 M(z)=\sum_{l,n\ge0}\frac{z^{l+n}}{l! n!}\|K_{ln}\|^2\le U(z).       \tag{3}
$$
In fact $\sup p_v\le1+(2\pi v)^{-1/2}\le D/\sqrt v$ for $v\le t$ by bounding the positive Fourier series by a Gaussian integral. In the square of $R_n$ keep one copy of each kernel and bound the other by that supremum. Integrating the remaining product over positions gives $p_t(x-y)$. Integrating over the $n+1$ positive time gaps of sum $t$ gives the displayed gamma ratio times $t^{(n-1)/2}$ and a factor $n!$ from permutations. Apply Jensen and $\|b_y\|^2\le1/4$. The scalar series has infinite radius by taking successive terms of each parity.

For clarity use the Gaussian Hermite expansion normalized so a symmetric degree-$n$ integral $I_n(K)$ has variance $n!\|K\|^2$. This follows on step tensors from the generating function $\exp(gw-w^2/2)$ and Gaussian integration of a pair of such functions, then by $L^2$ completion. Independent noises give the tensor-product version $I_{ln}$. The normalized solution $Y=Z(t,x)/m$ is the orthogonal series
$$
 Y=\sum_{l,n\ge0}\frac{(-a)^{l+n}}{l!n!} I_{ln}(K_{ln}).          \tag{4}
$$
Indeed the expansion in $W_0$ gives the initial exponential including its deterministic factor in $m$. Each iteration of the Itô heat convolution in $W$ appends the next ordered heat kernel. Symmetrization on the full cube accounts for $1/n!$, as seen first with disjoint time boxes and then by the integral isometry. Bound (3) makes these iterations summable in squared norm, justifies insertion in the mild equation by isometry, and gives the usual Picard solution even for finite-measure data. This is the solution convention used throughout.

Projecting (4) onto the Gaussian variables of the two grids applies cell averaging in every tensor slot, by orthogonality of disjoint Gaussian coordinates. Denote this projection of kernels by $P_j$. The projected kernels are exactly the corresponding mixed moments of the coordinates of $F_j$, by the bridge density formula. Summing the generating function yields $Y_j$ above. In particular $Y_j\to Y$ almost surely by conditional expectation convergence, and in $L^2$ with
$$
 E_j=\mathbb E(Y-Y_j)^2=M(A)-\mathbb E_G Y_j^2
     =\sum_{l,n}\frac{A^{l+n}}{l!n!}
       \left(\|K_{ln}\|^2-\|P_j K_{ln}\|^2\right)\ \longrightarrow\ 0 . \tag{5}
$$
Here $P_j$ acts on the full symmetric kernels, keeping also the cells with repeated time bins. Tensor projection converges by density of step functions and (3).

## 3. Bounds for every real power

Uniformly over all grids, and then for $Y$ by Fatou, the following upper bounds $C_r$ apply to $\mathbb E Y_j^r$.

**Positive powers.** For each integer $k\ge2$, put $K=k(k-1)/2$. Integrating $k$ independent bridge copies against the same Gaussian vector gives
$$
 \mathbb E Y_j^k
 =\mathbb E_{\mathcal P^{\otimes k}}\exp\left(A\sum_{i<i'}F_j^{(i)}\cdot F_j^{(i')}\right)
 \le U(KA).
$$
Use Hölder on the $K$ pairs. Each pair moment before taking the $K$th root is the projected second moment (3) at $z=KA$, using the **same** starting distribution. Thus for $0<r\le k$ take $C_r=U(KA)^{r/k}$. Set $C_0=1$.

**Negative powers.** The Gaussian derivative, by differentiating the Hermite series at finite dimension, has
$$
 \mathbb E\|\nabla Y_j\|^2
 =\sum_{l,n}\frac{(l+n)A^{l+n}}{l!n!}\|P_j K_{ln}\|^2\le U(2A)-1=:D_2 .
$$
Differentiation converges in $L^2$ by this bound or directly by boundedness of the grid vectors. By Cauchy–Schwarz, $\mathbb P(Y_j\ge1/2)\ge1/(4U(A))$. Hence a good set $S$ of Gaussian measure at least $\rho=1/(8U(A))$ satisfies $Y_j\ge1/2$ and $\|\nabla Y_j\|^2\le D_2/\rho$. More generally use any threshold $b>0$ and gradient bound $L b$ giving good probability at least $\rho$. The default is $b=1/2$, $L=2\sqrt{D_2/\rho}$.

Let $f$ be the supremum of the affine tangents of $\log Y_j$ based at $S$. This is finite, $L$-Lipschitz, equals $\log Y_j$ on $S$ and lies below it everywhere. For a standard Gaussian vector $G$ and any $L$-Lipschitz $f$,
$$
 \mathbb E e^{u(f(G)-\mathbb Ef(G))}\le e^{\pi^2u^2L^2/8}.
$$
To verify this, introduce an independent $G'$ and replace the mean in the exponent by $f(G')$ using Jensen. Integrate along $G'\cos\theta+G\sin\theta$ from 0 to $\pi/2$. Another Jensen in uniform $\theta$ reduces the exponential to that of $\pi/2$ times one directional derivative. The velocity is an independent standard Gaussian vector, giving the bound. Smooth approximation by convolution proves the Lipschitz case. In particular $\operatorname{Var} f\le\pi^2L^2/4$. Since $f\ge\log b$ on $S$, $\mathbb Ef\ge\log b-\pi L/(2\sqrt\rho)$. Thus for $q>0$ take
$$
 C_{-q}=b^{-q}
 \exp\left(q\pi L/(2\sqrt\rho)+\pi^2 q^2L^2/8\right).              \tag{6}
$$
Fatou in (6) proves $Y>0$ almost surely. In particular the logarithm in (1) exists. The positive and negative bounds at twice the exponent give uniform integrability and prove (2).

## 4. Two-sided stopping test

Take $R>1$, let $f_{r,R}$ be $z^r$ clamped to the argument interval $[R^{-1},R]$, and take $r\ne0$. An explicit finite-grid error is
$$
 \left|m^{-r}\mathbb E e^{s h(x,t)}
     -\mathbb E_G f_{r,R}(Y_j)\right|
 \le (1+C_{2r}) R^{-|r|}+
    |r|R^{|r-1|}\sqrt{E_j}.                                      \tag{7}
$$
The first term bounds clamping on $Y$ by the small endpoint value on one side and the doubled power on the other. The second is the Lipschitz error from (5). Choose $R$ first, then enlarge the grid.

No random bridge simulation is needed to evaluate (7) to a prescribed accuracy for the named computable data. Truncate (5) by total degree $m_0$, with tail bounded by $2^{-m_0}U(2A)$. Bound close time gaps in each fixed term by the simplex integral in §2 with one gap restricted to $[0,\delta]$. For projected norms Cauchy–Schwarz and contraction transfer the same $L^2$ approximation error. The remaining integrals have continuous heat kernels with uniformly controlled Fourier tails on separated times, and piecewise elementary bridge covariance factors. Integrate boxes split along the finitely many time, space and starting-point cuts. For the Gaussian expectation in (7) truncate each coordinate to a common compact interval using the bounded clamped range and a Gaussian union bound. On this box use the ordinary exponential series with bounded argument, since $\|F_j\|$ is bounded directly from the finite cell sizes. Its moments are the projected bridge tensors already described. Approximation errors propagate through the clamp by the displayed Lipschitz constant. This gives ordinary finite integrals and arbitrarily small rigorous truncation errors. For unspecified measures $\nu$ the formula is analytic, with effective quadrature contingent on access to the deterministic source integrals.

For example take $t=1$, $a=10^{-4}$, $\epsilon=0$, arbitrary nonzero deterministic data. Use $p_*\ge1/2$ by the Fourier expansion and $D<3/2$. Then $H(z)\le1+24(3z)/(1-3z)$ for $3z<1$ using $\sqrt\pi<2$ and $\Gamma((n+1)/2)\ge1/2$. Chebyshev gives a good set with $b=1-1/500,\rho=1/2,L=2\sqrt{D_2}/b$. At the coarsest projection $Y_0=\exp(-aG-A/2)$ and conditional Jensen gives a lower bound for inverse moments. Standard Python `python -I -B check.py` [verifies](output.txt) the two resulting rational enclosures. In particular $1<\mathbb EY^{-1}<1.01$ and $1<\mathbb EY^{-2}<1.02$ also for a point mass. These coarse numbers illustrate only the moment control.

## 5. Weak-coupling check and limitations

Take bounded deterministic $h_0$ with $\nu=e^{-a h_0}dy$, and allow the independent bridge. As $a\downarrow0$, (4) gives
$$
 h(x,t)\ \longrightarrow\ (p_t*h_0)(x)
  +\epsilon (p_t*B)(x)+\int_0^t\int p_{t-u}(x-z)\,W(du,dz)
$$
in probability. Indeed $m=1-a(p_t*h_0)(x)+O(a^2)$, the degree-one terms converge after division by $a$ by dominated convergence, and the rest has $L^2$ norm $O(a^2)$ by (3). Taking the log uses differentiability at one. This convergence holds also for the real MGFs at every fixed argument. For negative powers of $Y$ use $b=1-2\sqrt{U(A)-1}$, $\rho=1/2$, $L=2\sqrt{D_2}/b$ for small $a$. This is valid by Chebyshev and the gradient bound. Then $1-b,L=O(a)$ so (6) stays bounded for $q=O(a^{-1})$. For positive powers of that size, take $k$ the next integer at least two in §3 so $KA$ stays bounded. This gives uniform integrability including the factor $m^r$.

The order and grids in (7) need not be efficient as $\lambda\to\infty$. The result addresses the full finite-parameter MGF with explicit errors. It gives neither an integrable closed form nor a proof of the singular strong-coupling limit.

## Sources and scope relative to prior submissions

* [#5155](https://github.com/OpenRSI-Foundation/physics-commons/issues/5155) and its [pinned derivation](https://github.com/QingyunQian/OpenProblemHunter/blob/2bcace82f39309d9a998b2cd26ad4095951dd21c/problems/PC-008211-ring-chaos-distribution/README.md) use flat data, a finite chaos polynomial, an $L^2$ residual and zero-mode anti-concentration to enclose a CDF. The present formula retains all orders at finite grid, so inverse moments can be controlled by convexity. It includes the two additional named initial conditions.
* [#5213](https://github.com/OpenRSI-Foundation/physics-commons/issues/5213) and its [proof](https://github.com/sultan11th/physics-commons-research/blob/745808271cc9e691db4e05ec7bc16b30feaee4ce/pc-8211/proof.md) give growth estimates for a range of arguments and stationary or flat data. The bounds above have a different purpose and are not claimed to improve long-time constants.
* [Moreno Flores](https://arxiv.org/abs/1206.1821) uses lower-tail concentration to prove strict positivity. [Prolhac](https://arxiv.org/abs/2401.15016) supplies the finite-volume context. [Interval cumulants](https://arxiv.org/abs/2504.18292) concern a different boundary condition.
