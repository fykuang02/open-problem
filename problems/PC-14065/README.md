# PC-14065 · Conditional joint convergence of a weak XXX wall and its spin transfer

**Partial result.** Under off-zero equilibrium scaling and one upper bound on a cut variance, the rescaled weak-wall response converges strongly in space and the cut transfers locally uniformly in a joint limit of small bias and long time. The first-order convolution is the known identity of [Ljubotina, Žnidarič and Prosen, Eqs. (5)–(7)](https://arxiv.org/pdf/1903.01329), see also [Bulchandani, Gopalakrishnan and Ilievski, Eq. (2)](https://arxiv.org/pdf/2103.01976). The contribution concerns conditional convergence and the possible loss at small wave number. The identity for the memory multiplier below does not independently determine the response.

The new supplement derives two current formulas directly from the finite Hamiltonian and gives a variational criterion for the missing cut estimate. The required uniform bound for XXX and the scaling law itself remain open.

[Supplement](supplement.md) · [Check](supplement.py) · [Output](supplement_output.txt) · [Record](supplement_log.md)

## Data and solution

Use $S^z=\sigma^z/2$, $\chi=1/4$, a wall between sites 0 and 1, and time in units $1/|J|$. Choose a large length $l$, time scale $T=l^{3/2}$ and initial factors $1+h s_j S^z_j$, where $s_j=1$ at $j\le0$ and $-1$ otherwise. Take $h>0$ with $h^2 T\log(2+T)\to0$. Denote by $B_j$ the mean integrated spin current to the right across cut $j$. Define
$$
 C(k,t)=\chi^{-1}\sum_j e^{-ikj}\langle S^z_j(t) S^z_0\rangle_0,\quad
 R_l(p,z)=\int_0^\infty e^{-zt} C(p/l,Tt)\,dt
$$
in infinite-temperature equilibrium. At each $k$, $C$ is the cosine transform of a probability measure by stationarity and reflection (take normalized plane waves on periodic intervals, then the volume limit). In particular $C(0,t)=1$ by conservation.

**First test.** For almost every fixed $p\ne0$, require convergence for every $z>0$ of $R_l(p,z)$ to the Laplace transform $R(p,z)$ of a normalized continuous cosine characteristic function $c(p,t)$. For clarity take $c(p,t)=\widehat f_t(p)$ with $f_t$ symmetric probability measures of finite first moment, $f_0=\delta_0$, and locally bounded first moments integrable against $e^{-t}dt$. For the intended application $f_t$ has the proposed stationary KPZ density at scale $(\lambda t)^{2/3}$. Other equilibrium shapes work too.

Let $s(x)=-\mathrm{sign}(x)$. For the magnetization $M$ divided by the bias, evolve its spatial derivative from $G_0=-2\chi\delta_0$. The memory equation in Fourier and Laplace variables is
$$
 z\widetilde G-\widehat G_0=-p^2\mathcal K(p,z)\widetilde G,\qquad
 \mathcal K=(R^{-1}-z)/p^2 .
$$
Here a tilde denotes both transforms. This is an algebraic rewriting of a given response. It uses a Laplace multiplier and does not require a regular time kernel. $R>0$ since it averages $z/(z^2+\omega^2)$. The unique transform solution for the gradient is $-2\chi R$. Odd symmetry fixes the additive constant. In real space the solution and the conditional limiting integrated current are
$$
 M(x,t)=\chi(s*f_t)(x),\qquad
 H(x,t)=\chi\int (|x-y|-|x|)\,df_t(y).
$$
In particular $H(0,t)=\chi\int |y|\,df_t(y)$, and $-\partial_x H=M-\chi s$. A constant in $H$ cannot be fixed from this derivative alone.

**Second test.** Put $V(t)=\partial_h B_0(0,t)$, also an equilibrium variance below. Require just
$$
 \limsup_{l\to\infty}\int_0^\infty e^{-t}\frac{V(Tt)}l\,dt
 \le\int_0^\infty e^{-t}H(0,t)\,dt. \tag{1}
$$
Under both tests, uniformly on bounded macroscopic time intervals,

- $B_{\lfloor lx\rfloor}(h,Tt)/(hl)\to H(x,t)$ locally uniformly in $x$.
- The change $(\langle S^z_j(Tt)\rangle_h-\chi h s_j)/h$, made constant on $((j-1)/l,j/l]$, tends **strongly in $L^2(\mathbb R)$** to $M-\chi s$.

No monotonicity of the microscopic profile or positivity of the real-space spin correlation is required.

## Proof of the linear limit

Use pairs of initial and final spin configurations with equilibrium probabilities $2^{-N}|U_{fi}|^2$ on a long open chain. Write $d_j$ for the change in the sum of spins to the right of $j$. Total spin conservation and the symmetry of the transition probabilities under exchanging initial and final strings give
$$
 \partial_h B_j(0,t)=\mathbb E_0 d_j d_0 .
$$
Indeed the derivative inserts $Q_i=\sum s_a S^z_a(i)$, and $Q_i-Q_f=2d_0$. Thus $V=\mathbb E_0 d_0^2$. These current covariances have an infinite-volume limit. Equivalently use the symmetrized trace of integrated currents, since the two measured configurations give exactly that covariance of the differences of commuting spin sums. Locality bounds give exponential decay in cut separation at fixed time. Taking two discrete differences gives spin-change covariance with symbol $2\chi(1-C(k,t))$. Hence in infinite volume
$$
 \frac{\partial_h B_j(0,Tt)}l
 =\int_{-\pi l}^{\pi l} e^{ipj/l}
 \frac{2\chi(1-C(p/l,Tt))}{4l^2\sin^2(p/(2l))}\frac{dp}{2\pi}. \tag{2}
$$
There is no constant component because the cut covariances decay. In the continuum the corresponding integrand with $C$ replaced by $c$ and denominator $p^2$ gives $H$ by the Fourier integral for absolute value.

At fixed $p$, the first test gives weak convergence of the frequency measures scaled by $T$. Indeed $zR_l$ tests $z^2/(z^2+\omega^2)$, giving tightness by sending $z$ to infinity in the limit. The Stieltjes transforms determine the law of $\omega^2$ by uniqueness of the Laplace transform applied twice. Thus $C(p/l,Tt)\to c(p,t)$ uniformly for $t$ in compacts by truncating the frequency tail. This suffices in (2) on any compact annulus. The large-$p$ tail is uniformly $O(1/P)$ beyond $P$.

At the origin average (2) at $j=0$ against $e^{-t}dt$. The integrand is nonnegative, and (1) combined with annulus convergence forces the limiting upper mass of $|p|<\epsilon$ to vanish as $\epsilon\downarrow0$. This gives uniform real-time control there too. For $0\le t\le A$,
$$
 1-\cos(\omega t)\le (4+A^2)\frac{\omega^2}{1+\omega^2},
 \qquad
 \int_0^\infty e^{-u}(1-\cos(\omega u))du=\frac{\omega^2}{1+\omega^2}.
$$
Integrate in the scaled frequency measure, and use the same estimate for $c$. This proves the current limit.

For the profile take discrete differences of the two neighboring unscaled linear currents. On the scaled Brillouin zone the Fourier transform of the cell density is the integrand of (2) without its phase and measure, times $-2il\sin(p/(2l))\operatorname{sinc}(p/(2l))$ where $\operatorname{sinc}(v)=\sin(v)/v$ by continuity at zero. Its squared modulus is at most $4\chi$ times the positive integrand. The same bound holds for the **sum** over all cell replicas, since the squared sinc factors at shifts by integer multiples of $\pi$ sum to one by Parseval on a cell. On an annulus the principal cell factor tends to one, so the other replicas lose their mass. The two tail estimates now give strong convergence by Plancherel, uniformly in the stated time range.

## Uniform passage from zero bias

This extends the central transfer identity used in [PC-14067, #7533](https://github.com/OpenRSI-Foundation/physics-commons/issues/7533) to arbitrary cuts and the entire profile in norm. Set $u=2\operatorname{arctanh}(h/2)=h+O(h^3)$. First use an open interval of $N=O_A(T)$ sites extending a fixed sufficiently large multiple of $T$ both ways. For any spin-flip-odd observable diagonal in the spin basis write $D$ for its change between measurements. Reversing the measurement order and using global spin flip for odd observables yields
$$
 \frac{\mathbb E_h D}{u}=\mathbb E_0[D d_0 W],\qquad
 W=\frac{\int_0^1\cosh(u[(1-v)Q_i+vQ_f])\,dv}{\cosh(u/2)^N}.
$$
This follows by integrating the difference of the two exponential weights. Uniformly in $0\le t\le A$,
$$
 \mathbb E_0[d_0^2(W-1)^2]=o(l).
$$
In fact $V(Tt)=O_A(l)$ from the linear result. The same bound holds in the chosen interval by locality. Both $Q_i$ and $Q_f$ are sums of independent fair signs divided by two in their respective marginals. The probability that either exceeds $\sqrt{10N\log N}$ in absolute value is at most $4N^{-20}$ by Chernoff. On the complement $W=1+o(1)$ uniformly. On the tail use $|d_0|\le N$, Cauchy–Schwarz and $\mathbb E_0 W^4=O(1)$ by convexity and $\cosh(2u)^N\le e^{2Nu^2}$.

For $D=d_j$ the equilibrium second moment is $O_A(l)$ for all cuts in the observation region by translation invariance and locality. This gives $o(l)$ absolute error in linear current units. For $D$ the change of $\sum g_j S^z_j$, $\mathbb E_0D^2\le4\chi\|g\|_2^2$ by the two uniform marginals. Taking the supremum over unit vectors gives profile error $o(\sqrt l)$ in lattice norm. Replacing $u$ by $h$ costs a vanishing relative factor, using the same bounds for the linear term.

For precision about locality, use the finite-range [Lieb–Robinson estimate](https://arxiv.org/pdf/1004.2086). For a single spin or cut current the norm error of truncation at distance $d$ is at most $C e^{vAT-cd}$, by integrating commutators with the removed boundary interactions. This also applies to a time integral with an extra polynomial. Use nested intervals growing one site at a time. Differences have support of order $d$ and their product-state expectations have bias derivatives bounded by $O(d)$ times their norms by differentiating one normalized factor at a time. At zero bias all mean changes vanish. Thus even after dividing by $h$ the truncation errors are exponentially small beyond a sufficiently large multiple of $T$. Outside a central interval of that size compare each spin with the homogeneous reservoir on its side, stationary by total spin conservation. Summing the exponential tail handles the infinite profile. Use a larger finite interval for the two-measurement estimate so every central site has the required buffer. This completes the joint limit even for arbitrarily small $h$.

## A missing contribution and tests

As a diagnostic take a symmetric displacement of length 1 with probability $1-1/a$ and length $a$ with probability $1/a$. As $a\to\infty$ its characteristic function tends uniformly to $\cos p$, but the central height tends to $2\chi$ instead of $\chi$. The extra term is spatially constant on every fixed window in the limit. This is a test of the transform implication, not a proposed XXX dynamics.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. It checks the crossed covariance, the nonlinear profile bound and all shifted cuts by exact diagonalization up to eight sites, then independently integrates the escaping-tail example. See [output](check_output.txt). [Bulchandani et al.](https://arxiv.org/pdf/2103.01976) describe the lost orientation in the two-reservoir data, and [Ljubotina, Žnidarič and Prosen](https://arxiv.org/pdf/1903.01329) connect weak-wall profiles to equilibrium spin spreading. The signed initial gradient here retains the orientation. The theorem reduces the space-time problem to equilibrium tests. Calculating the kernel and proving (1) for the XXX chain remain open.
