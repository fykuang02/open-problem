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
Indeed the expansion in $W_0$ gives the initial exponential including its deterministic factor in $m$. Each iteration of the Itô heat convolution in $W$ appends the next ordered heat kernel. Symmetrization on the full cube accounts for $1/n!$, as seen first with disjoint time boxes and then by the integral isometry.

### Insertion in the mild equation at short times

Use (3) at the **fixed final time**. Replacing $t$ there by an intermediate time $u$ and integrating the resulting crude bound down to zero would be unjustified. In fact $p_u(1/2)\sim 2(2\pi u)^{-1/2}e^{-1/(8u)}$ by the periodized Gaussian, so even $1/p_u(1/2)$ is nonintegrable. Before the final normalization one can keep a heat kernel rather than dividing by its minimum.

Write $V=\nu(\mathbb T)$, $J_n=\Gamma(1/2)^{n+1}/\Gamma((n+1)/2)$, and $(p_u*\nu)(z)=\int p_u(z-y)\nu(dy)$. Let $Z_0(u,z)$ be the initial measure in (1) convolved with $p_u$. Recursively let
$$
 Z_{n+1}(u,z)=-a\int_0^u\int_{\mathbb T}
      p_{u-v}(z-w) Z_n(v,w)\,W(dv,dw).
$$
The subscript counts the order in $W$ alone. Include $W_0$ in the initial sigma field. For $0<u\le t$,
$$
 \mathbb E|Z_n(u,z)|^2
 \le V e^{A\epsilon/2} A^n D^{n+1} J_n\,
           u^{(n-1)/2}(p_u*\nu)(z).                               \tag{4a}
$$
For $n=0$ use Cauchy–Schwarz in $\nu$, the bound $\mathbb E e^{-2a\epsilon B(y)}\le e^{A\epsilon/2}$ and $p_u^2\le D u^{-1/2}p_u$. For the induction step apply the Itô isometry, bound the square of the last kernel by $D(u-v)^{-1/2}p_{u-v}$ and use spatial convolution. The remaining integral is
$$
 \int_0^u (u-v)^{-1/2} v^{(n-1)/2}\,dv
   = u^{n/2} J_{n+1}/J_n .
$$
This also proves finiteness of each defining integral. The iterates are predictable in the stochastic-integral sense, by approximation of their deterministic ordered kernels by simple functions with strictly ordered disjoint time intervals and completion in the Itô isometry. With $W_0$ fixed they belong to mutually orthogonal noise orders. In particular
$$
 A\int_0^t\int p_{t-u}(x-z)^2
      \sum_{n\ge0}\mathbb E|Z_n(u,z)|^2\,dz\,du
   =\sum_{n\ge0}\mathbb E|Z_{n+1}(t,x)|^2<\infty .
$$
The equality is Tonelli and the isometry. The bound follows by (4a) at $t$, using the gamma denominator. Thus the partial sums converge also in the weighted predictable integrand norm, and their limit can be inserted in the mild equation. The ordered kernels after expanding the independent initial factor are exactly those in (4) upon division by $m$. This gives the Picard solution convention even for point masses.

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

### One deterministic error budget for (7)

This subsection specifies sufficient truncations for evaluating the right side and center of (7). No path simulation is needed. Assume access to arbitrarily accurate deterministic source integrals, for example masses of prescribed half-open dyadic intervals for $\nu$. This holds for the named flat, pinned-bridge and $\delta_0$ sources and for profiles with computable cell integrals. For an unspecified finite positive measure the formula is analytic, with effective numerical evaluation contingent on input access. All scalar operations below may use outward enclosures. In particular $p_*$ in upper bounds can be replaced by the nearest-image lower bound
$$
 p_{\rm lo}=(2\pi t)^{-1/2}e^{-1/(8t)},\qquad m\ge m_{\rm lo}=V p_{\rm lo}>0.
$$
The ratio of term $n+2$ to term $n\ge1$ in the nonconstant part of $H(z)$ is $2\pi D^2 t z^2/(n+1)$, so a geometric majorant of each parity bounds the scalar tails.

**Kernel errors.** Let $B_{ln}^2$ denote the following upper bound on $\|K_{ln}\|^2$ from (3), where $0^0=1$.
$$
 B_{ln}^2=(\epsilon/4)^l
 \begin{cases}
 1 & n=0,\\
 n!D^{n+1}J_n\, t^{(n-1)/2}/p_{\rm lo} & n\ge1.
 \end{cases}
$$
Discard times with any gap below $\delta$, where $0<\delta<t$ and $\delta/t$ is rational. For $n=0$ discard nothing. The resulting norm error is at most $B_{ln}\sqrt{\theta_n}$, with $\theta_0=0$ and for $n\ge1$
$$
 \theta_n=\min\left\{1,
 \frac{(n+1)\int_0^{\delta/t} v^{-1/2}(1-v)^{n/2-1}dv}
      {\mathrm{Beta}(1/2,n/2)}\right\}.
$$
Indeed the gap simplex majorant in §2 has a $\mathrm{Beta}(1/2,n/2)$ fraction for each single gap. Use the union bound. For an elementary upper estimate of the numerator integral alone use $2\sqrt{\delta/t}(1-\delta/t)^{-1/2}$.

To avoid any small denominator inside a bridge kernel, compute $m K_{ln}$ directly as
$$
 \int e^{A\epsilon y(1-y)/2}(\epsilon b_y)^{\otimes l}
        \prod_{\text{successive gaps }v}p_v(\text{displacement})\,\nu(dy).
$$
There are $n+1$ kernels, including the single kernel at $n=0$. On retained gaps truncate each Fourier series at $|k|\le K$. The absolute error per kernel is at most
$$
 \xi=\frac{2e^{-2\pi^2\delta(K+1)^2}}{1-e^{-2\pi^2\delta(2K+3)}} .
$$
Both exact and truncated kernels are bounded in modulus by $Q=D/\sqrt\delta$. The truncated kernels have space and time derivative bounds
$$
 L_x=4\pi\sum_{k=1}^K k e^{-2\pi^2\delta k^2},\qquad
 L_t=4\pi^2\sum_{k=1}^K k^2 e^{-2\pi^2\delta k^2}.
$$

Use a dyadic mesh of side $h$ for the start $y$, spatial variables and times divided by $t$. Split each time box exactly by the ordering and gap cuts. Approximate the smooth factors by their values at one point of each retained piece, taking a common start representative $y'$ for each source interval. Keep $b_{y'}$ exactly as a step function of its own variable. Volumes of the time pieces reduce to rational polytopes with factor $t^n$ after rescaling. Common refinements with the projection grids give finite sums for norms and projected coefficients.

For clarity, put
$$
 \begin{aligned}
 e&=\xi+2h(L_x+t L_t),\qquad W_*=\frac{V e^{A\epsilon/8}}{m_{\rm lo}},\\
 e_m&= V e^{A\epsilon/8}\big(\xi+h L_x+A\epsilon h Q/2\big).
 \end{aligned}
$$
Approximate $m$ by the same Fourier and start quadrature, clipping its estimate from below at $m_{\rm lo}$. Its error is at most $e_m$. For the corresponding approximate normalized tensor $\widetilde K_{ln}$, a sufficient norm error is
$$
 d_{ln}= B_{ln}\sqrt{\theta_n}
 + t^{n/2} W_*\left[(n+1)Q^n e+
      Q^{n+1}\left(A\epsilon h/2+l\sqrt h+e_m/m_{\rm lo}\right)\right].     \tag{7a}
$$
Indeed each displacement changes by at most $2h$ and each retained gap by at most $2th$. Telescope the products and use $\|b_y-b_{y'}\|_2^2\le |y-y'|$ and $\|b_y\|_2\le1$. The exponential factor has derivative bounded by $(A\epsilon/2)e^{A\epsilon/8}$. The last term comes from dividing by two normalizers bounded below by $m_{\rm lo}$. For fixed $l,n$, first reduce $\delta$, then increase $K$, then reduce $h$. Each step can achieve arbitrarily small error in its respective contribution.

**Residual in (5).** Truncate to $l+n\le m_0$. The discarded part is bounded by $2^{-m_0}U(2A)$. For each retained term use the squared norm of $(I-P_j)\widetilde K_{ln}$, with additive error at most $(2B_{ln}+d_{ln})d_{ln}$ before multiplication by $A^{l+n}/(l!n!)$. This follows from contraction and the difference of squared norms. Denote the resulting upper enclosure including the tail by $E_j^+$.

**Center of (7).** Put $p=2^j$, $d=p+p^2$, $F_*=\sqrt{\epsilon/4+pt}$. Then $\|F_j\|\le F_*$ since the occupation times in one time slice sum to $t/p$ and each cell has area $t/p^2$. On the Gaussian box $[-M,M]^d$ define
$$
 H_*=aM\sqrt d\, F_*+A F_*^2/2,\quad
 L_*=|r|R^{|r-1|},\quad
 d_*=\max_{l+n\le 2N_0}d_{ln}.
$$
Approximate the exponential in $Y_j$ by its Taylor polynomial through degree $N_0$ in its scalar exponent. This uses mixed moments of at most $2N_0$ coordinates of $F_j$. Each such moment is a tensor coefficient in a product of normalized cell indicators and has absolute error at most $d_*$ by (7a). The sum of absolute polynomial coefficients in the coordinates of $F_j$ is at most $\exp(d(aM+A/2))$ by the multinomial theorem.

Partition the box into cells of side at most $h_G$. At one point of each cell clamp the approximate $Y_j$ to $[R^{-1},R]$, take the power and weight by the cell's Gaussian probability. An absolute error bound for this sum relative to the clamped expectation is
$$
 2d R^{|r|}e^{-M^2/2}
 + L_*\left[
 e^{H_*}\frac{H_*^{N_0+1}}{(N_0+1)!}
 + e^{d(aM+A/2)}d_*
 + a F_* e^{H_*}\sqrt d\,h_G
 \right].                                                        \tag{7b}
$$
The terms follow from the Gaussian union bound, the scalar Taylor remainder, the coefficient estimate, and $\|\nabla Y_j\|\le a F_* e^{H_*}$ on the box. The clamp is defined even for negative polynomial outputs. For fixed $j,R$ choose $M$, then $N_0$, then the tensor accuracy and $h_G$. Each required moment can be evaluated on its own mesh. Enclose the finite scalar sums and Gaussian cell masses to any additional desired tolerance.

Add (7b) and $(1+C_{2r})R^{-|r|}+L_*\sqrt{E_j^+}$ to the arithmetic error for a two-sided enclosure in the normalization of (7). Multiply the interval by a positive enclosure of $m^r$. These controls are deliberately conservative. They establish termination in principle by (5) and (7), with no assertion of efficient quadrature.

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
