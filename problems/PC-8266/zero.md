# Zero transfer in the isotropic chain

Let $\tau=|Jt|$ and let $p_0(\tau)$ denote the probability that the right half contains no up spins. Write $\phi$ for the initial domain wall. In a finite open chain, conservation of the number of up spins makes this event equivalent to returning to the initial configuration. Take the infinite-chain limit at each fixed $\tau$.

## Result

For every finite $\tau$ one has $p_0(\tau)>0$. The following sum rule and large-time limit hold
$$
 \int_0^\infty \frac{-\log p_0(\tau)}{\tau^2}\,d\tau=\frac{\pi}{2},
 \qquad
 \lim_{T\to\infty}\frac{1}{T^{3/2}}\int_{aT}^{bT} -\log p_0(\tau)\,d\tau
 =\frac{2\zeta(3/2)}{3\sqrt{\pi}}(b^{3/2}-a^{3/2})
 \quad(0\le a<b<\infty).                                      \tag{Z1}
$$

[Stéphan, Eq. (34)](https://arxiv.org/pdf/1707.06625#page=17) gives the corresponding pointwise prediction with a power prefactor. We prove the leading coefficient after averaging the logarithm over any fixed fractional time window. The proof also applies to continuous compactly supported weights in $\tau/T$. It leaves pointwise asymptotics, subleading terms and the statistics near the mean open. The argument below uses the finite six-vertex determinant, then proves the necessary limits. It does not continue an asymptotic expansion to the imaginary axis.

## 1. A finite determinant and its limit

Use the positive Hamiltonian $H=\sum_j (1-p_j)/2$, where $p_j$ swaps sites $j,j+1$. This is minus the spin Hamiltonian in units of $J$ after subtracting the polarized background. Thus $Z(z)=\langle\phi,e^{-zH}\phi\rangle$ satisfies $p_0(\tau)=|Z(i\tau)|^2$. It is entire. Indeed, on configurations with at most $k$ inversions (a hole to the left of a particle), the number of active bonds is at most $1+2\sqrt{2k}$. There are at least $d(d+1)/2$ inversions if there are $d$ adjacent hole-particle pairs. Each swap changes the inversion count by one. Row and column sums give an operator norm bound $C\sqrt{k+1}$ from this subspace to the next. Hence $\|H^k\phi\|\le C^k\sqrt{k!}$ uniformly in open-chain length, and every fixed Taylor coefficient stabilizes. Positivity in finite volume gives $|Z(z)|\le1$ for $\operatorname{Re}z\ge0$.

For real $z>0$ put $\epsilon=z/(2n)$. The homogeneous six-vertex partition function $Z_n$ with domain-wall boundaries and weights
$$
 a=1,\qquad b=\frac{\epsilon}{1+\epsilon},\qquad c=\frac{1}{1+\epsilon}
$$
has the finite form
$$
 Z_n=\frac{\epsilon^{n^2}}{\prod_{j=0}^{n-1}(j!)^2}
 \det\left[\int_0^\infty x^{j+k}e^{-\epsilon x}(1-e^{-x})\,dx\right]_{j,k=0}^{n-1}.
                                                               \tag{Z2}
$$
For this identity use [Stéphan, Eqs. (6)–(8) and Fig. 3](https://arxiv.org/pdf/1707.06625#page=8). In the trigonometric parametrization take $\gamma\downarrow0$ with the spectral parameter there equal to $\gamma\epsilon$. The zeroth moment is $\cot(\gamma\epsilon)-\cot(\gamma\epsilon+\gamma)$ by expansion on the two half-lines and the partial fractions of cotangent. Multiplication by $\gamma$ gives $1/\epsilon-1/(1+\epsilon)$ in the limit. Differentiation in $-\epsilon$ gives the remaining scaled moments. The powers of $\gamma$ cancel against the prefactor.

To see $Z_n\to Z(z)$, use alternating even and odd layers, each acting on equal spins as the identity and on unequal spins by the matrix with diagonal $c$ and off-diagonal $b$. Take $n$ pairs of layers, starting with the bond $0,1$ active. The domain-wall return element is the above square partition function. In layer $\ell=0,\ldots,2n-1$ the only possibly active bonds $j,j+1$ on a returning path satisfy $j\equiv\ell\bmod 2$ and $|j|\le\min(\ell,2n-2-\ell)$ by forward and backward freezing. The two coordinates $(\ell\pm j)/2$ range over the square $0,\ldots,n-1$. One pair of layers is $I-(z/n)H+O((z/n)^2)$ on each fixed finite chain. At each fixed Taylor order only a fixed finite interval can be affected, giving convergence of the coefficients by the finite-dimensional product limit.

For local boundedness on $|z|\le R$, let $D_k=\lceil 1+2\sqrt{2k}\rceil$. A path with $k$ swaps has at most $2nD_k$ active decisions. Recording those decisions in order and padding by zeros determines the path. For large enough $n$, $|b|\le C_R/n$ and $|c|\le1+C_R/n$. The total absolute weight with $k\ge1$ swaps is bounded by
$$
 {2nD_k\choose k}(C_R/n)^k e^{2 C_R D_k}
 \le (2e C_R D_k/k)^k e^{2 C_R D_k}.
$$
This is summable in $k$, and the no-swap term is bounded as well. The coefficient convergence therefore gives convergence on compact sets.

In (Z2) the same determinant without $1-e^{-x}$ cancels the prefactor. This follows by using the polynomials $\sqrt{\epsilon}L_j(\epsilon x)$ orthonormal for $e^{-\epsilon x}dx$, with $L_j$ the ordinary Laguerre polynomials of leading coefficient $(-1)^j/j!$. Thus $Z_n=\det(I-A_n A_n^*)$, where, on Lebesgue spaces from $(0,\infty)$ to $(0,1)$,
$$
 A_n(s,x)=\sqrt{n\epsilon}\,e^{-(1+\epsilon)x/2}L_{\lfloor ns\rfloor}(\epsilon x).
$$
Indeed the normalized interval indicators of length $1/n$ give precisely the Laguerre matrix of the subtracted factor $e^{-x}$. By the polynomial series $L_m(y)=\sum_{l=0}^m {m\choose l}(-y)^l/l!$,
$$
 A_n(s,x)\longrightarrow
 \sqrt{z/2}\,e^{-x/2}J_0(\sqrt{2zs x}).
$$
The series is bounded in absolute value by $\sum_{l\ge0}(zx/2)^l/(l!)^2\le e^{2\sqrt{zx/2}}$. Hence the convergence is Hilbert–Schmidt, the products converge in trace norm, and the Fredholm determinants converge. Integrating the product of the limiting kernels gives
$$
 Z(z)=\det(I-K_z),\qquad
 K_z(s,s')=\frac z2 e^{-z(s+s')/2} I_0(z\sqrt{s s'}),\quad 0<s,s'<1 . \tag{Z3}
$$
The integral follows by averaging the two-dimensional Gaussian Fourier transform over the angle between momenta of lengths $\sqrt{2zs}$ and $\sqrt{2zs'}$, with Gaussian density $\pi^{-1}e^{-|v|^2}$. This is the rescaled kernel of [Stéphan, Appendix A.5, Eq. (A.35)](https://arxiv.org/pdf/1707.06625#page=26). The series $I_0(w)=\sum_{l\ge0}(w/2)^{2l}/(l!)^2$ gives a locally uniformly trace-norm convergent sum of rank-one kernels in (Z3). The determinant identity extends to all complex $z$.

## 2. Absence of zeros on the closed right half-plane

Put $s=r^2$. Under the unitary change from $ds$ to $r\,dr$ given by $f\mapsto\sqrt2 f(r^2)$, $K_z$ becomes the compression to $0<r<1$ of the radial part of
$$
 \exp(\Delta_{\mathbb R^2}/(2z)).
$$
For $\operatorname{Re}z>0$ this follows by angular integration of the kernel $(z/2\pi)e^{-z|v-w|^2/2}$. For $z=i\tau\ne0$ take the limit from the right, using strong convergence of the Fourier multipliers and convergence of the kernels from the source disk to every bounded target disk. In the open half-plane every nonzero vector strictly loses norm under the full multiplier $e^{-|\xi|^2/(2z)}$. On the imaginary axis this multiplier is unitary, but a nonzero disk-supported vector cannot still be disk-supported after its action. Indeed its image is given by the same integral over the source disk and is real analytic on the entire plane. If it vanished outside the disk, it would vanish identically.

In either case the compression is compact and norm attainment gives $\|K_z\|<1$. Also $K_0=0$. Thus $Z$ has no zeros here, and $U(z)=-\log|Z(z)|$ is nonnegative and harmonic on the open right half-plane, extending continuously across each finite boundary point.

## 3. The positive real axis

Let $z=x>0$ and $L=\sqrt{x}$. After scaling the radius to $(0,L)$ and passing to Lebesgue measure, $K_x$ is the restriction of the unit-time radial heat kernel
$$
 W_1(y,v)=\sqrt{yv}\,e^{-(y^2+v^2)/2}I_0(yv)
$$
to that interval. Write $W_k$ for the full radial heat kernel at time $k$, so $W_k(y,v)=k^{-1/2}W_1(y/\sqrt k,v/\sqrt k)$. The angular integral for $I_0$ gives
$$
 W_1(y,v)\le C e^{-(y-v)^2/2},\qquad
 \sqrt{u}\,e^{-u} I_0(u)\longrightarrow(2\pi)^{-1/2}
 \quad (u\to\infty).
$$
For example, substitute $\theta=w/\sqrt u$ in $\pi^{-1}\int_0^\pi e^{-u(1-\cos\theta)}d\theta$ and dominate by a Gaussian. Positivity of the kernels and the full semigroup property imply
$$
 0\le\operatorname{Tr}K_x^k\le\int_0^L W_k(y,y)\,dy\le C L/\sqrt k .
$$
At each fixed integer $k\ge1$ the trace divided by $L$ tends to $1/\sqrt{2\pi k}$. To see this in the cyclic kernel integral, put $y_1=L u$ with $0<u<1$ and fix the differences $y_j-y_1$ for $2\le j\le k$. Each factor tends to the unit-time one-dimensional Gaussian at the corresponding difference. The cyclic product has an integrable Gaussian majorant in the $k-1$ differences. The resulting integral is the time-$k$ Gaussian at zero. For $k=1$ this follows directly on the diagonal.

Consequently the logarithmic determinant series is dominated after division by $L$ by a constant times $\sum k^{-3/2}$. This proves
$$
 U(x)=\sum_{k\ge1}\frac{\operatorname{Tr}K_x^k}{k}
 \sim A\sqrt x,\qquad A=\frac{\zeta(3/2)}{\sqrt{2\pi}} .              \tag{Z4}
$$

## 4. Transfer to the real-time average

For $x>0$ the half-plane Poisson representation gives
$$
 U(x)=\frac2\pi\int_0^\infty\frac{x U(i\tau)}{x^2+\tau^2}\,d\tau . \tag{Z5}
$$
For completeness, map the half-plane to the disk by $w=(z-1)/(z+1)$. Apply the Poisson formula on concentric circles of radius increasing to one. The boundary measures formed from the nonnegative harmonic values times $d\theta/(2\pi)$ have fixed mass $U(1)$ by the mean value property, so take a weak limit. Away from $w=1$ continuity gives the stated boundary density. An atom at $1$ would contribute a nonnegative multiple of $x$, excluded by (Z4). Changing boundary coordinates to $\tau=\cot(\theta/2)$ and using evenness gives (Z5). Now $U'(0)$ along the positive real axis equals $\langle\phi,H\phi\rangle=1/2$. Divide (Z5) by $x$ and take $x\downarrow0$ by monotone convergence. Since $-\log p_0(\tau)=2U(i\tau)$ this yields the sum rule in (Z1).

To identify the large-time average, form finite measures on the compactified half-line
$$
 d\nu_T(u)=\frac{U(iTu)}{\sqrt T(1+u^2)}\,du .
$$
By (Z4)–(Z5) their masses converge to $\pi A/2$. For every $s>0$,
$$
 \int\frac{s(1+u^2)}{s^2+u^2}\,d\nu_T(u)
 =\frac{\pi U(Ts)}{2\sqrt T}\longrightarrow\frac{\pi A}{2}\sqrt s .
$$
The limiting integrals are those of
$$
 d\nu(u)=\frac A{\sqrt2}\frac{\sqrt u}{1+u^2}\,du ,
$$
as $\int_0^\infty \sqrt u/(1+u^2)\,du=\pi/\sqrt2$. They determine the measure uniquely. In the coordinate $v=(1+u^2)^{-1}$ on $[0,1]$ the test functions become $s/(1+(s^2-1)v)$. Dividing by $s$ and taking derivatives in $s^2-1$ at zero determines every polynomial moment by uniform convergence of the geometric series. Polynomial density gives weak convergence $\nu_T\to\nu$. Integrate $2(1+u^2)$ over $[a,b]$, whose endpoints have no limiting atoms, to obtain (Z1).
