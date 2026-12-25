# PC-2560 · A sharp stretched-exponential spectral tail at the free end

**Partial result.** At every fixed $T,k_0>0$, the equilibrium free-end momentum spectrum of the pinned quartic chain has a unique thermodynamic weak limit. There are $c,C,R_0>0$ and $B>1$, depending only on $T,k_0$, such that both the limit and **every** finite-chain spectrum with at least two sites satisfy

$$
 e^{-C R^{4/5}}\le \mu\{R<|\omega|<BR\}
 \le \mu\{|\omega|>R\}\le e^{-c R^{4/5}},\qquad R\ge R_0.
$$

Here $\omega=2\pi\nu$ and $\mu$ has total mass one. In particular linear response in the sense of a positive measure survives outside **any** fixed band, including the harmonic band. This gives a power-law exponent in the logarithm of an integrated spectral weight. It does not prove absolute continuity, an interval of pointwise positive work rates, or a statement about a driven dissipative steady state.

## Model and interpretation

Use sites $0,\ldots,n$, $n\ge1$, a Gibbs start and

$$
 H=\tfrac12\sum_{i=0}^n(p_i^2+k_0 q_i^2)+\sum_{i=1}^n V(q_i-q_{i-1}),\qquad
 V(r)=r^2/2+r^4/4.
$$

This is (32) with zero flips in the [source paper](https://arxiv.org/pdf/2507.11319). The normalized equilibrium correlation $C_n(t)=\mathbb E[p_0(t)p_0(0)]/T$ is the Fourier transform of a symmetric probability measure $\mu_n$ by stationarity and positive definiteness. The work in (24), with convergence factor $e^{-\epsilon t}$, is

$$
 W_{n,\epsilon}(\omega)=\frac{f_0^2}{2}\int
 \frac{\epsilon}{\epsilon^2+(\omega-u)^2}\,\mu_n(du).
$$

Thus as a measure in angular frequency it tends weakly to $(\pi f_0^2/2)\mu_n$ as $\epsilon\downarrow0$. The same holds with $n$ sent to infinity first, by weak convergence proved below. In fact the limits commute on continuous compactly supported tests, by uniform approximation with the Poisson kernel. With $f_0\ne0$, a smooth nonnegative test supported above the harmonic edge and equal to one on $[R,BR]$ therefore detects positive limiting work for every sufficiently large $R$. No passage to a pointwise density is used.

## Uniform equilibrium moments

Write $r_i=q_i-q_{i-1}$. With all norms in the equilibrium probability space, for $a\ge2$,

$$
 \|q_i\|_a+\|p_i\|_a\le C_0\sqrt a,\qquad
 \|r_i\|_a\le C_0 a^{1/4}. \tag{1}
$$

Indeed each one-sided branch weight at its root, including its pinning factor, is even decreasing in the absolute coordinate. This follows recursively from products and convolutions of even decreasing functions, the latter by decomposing both into centered interval indicators. Thus the single-site density is a Gaussian times an even decreasing weight. Cutting a bond gives its difference density as $e^{-V(r)/T}$ times the convolution of the two branch weights. The absolute values are stochastically dominated by those of a centered Gaussian or a density proportional to $e^{-r^4/(4T)}$, respectively. Multiplication by a decreasing weight on the half-line can only lower upper-tail probabilities, by comparing the relative weights on each side of the cut. Their moments give (1) by the gamma integral, and the momenta are independent $N(0,T)$.

## Two-sided growth of moments

Let $L$ be differentiation along the Hamiltonian flow. For $k\ge1$,

$$
 m_{8k}:=\int \omega^{8k}\mu_n(d\omega)=\|L^{4k}p_0\|_2^2/T.
$$

For instance the order-$4k$ forward difference quotient converges to that derivative in $L^2$ by the integral formula for differences and continuity of the flow on polynomials in $L^2$. The latter follows from energy conservation, coercivity and finite polynomial moments at fixed $n$. Its squared norm divided by $T$ integrates $|(e^{ih\omega}-1)/h|^{8k}$ against $\mu_n$. Fatou and then domination give the formula.

For an upper estimate keep $q,p,r$ as separate formal variables of weights $2,2,1$. Their derivatives are respectively $p$, a pinning term plus at most two signed $V'(r)$, and a momentum difference. A differentiation raises weighted degree by at most one, so at step $s$ the weighted degree is at most $2+s$. The sum of absolute coefficients increases at the next step by at most a factor $(k_0+5)(2+s)$, by the product rule. A monomial of weight at most $2+s$ has $L^2$ norm at most $(C_1(2+s)^{1/4})^{2+s}$, by applying (1) and Hölder to at most $2+s$ factors. This proves the upper half of

$$
 a_0 k^{5/4}\le m_{8k}^{1/(8k)}\le b_0 k^{5/4} \tag{2}
$$

with positive constants independent of $n$.

For the lower half, use **different** weights $1,2$ for $q,p$, now eliminating the $r$'s. The cubic force and streaming each raise degree by one. The linear force lowers it by one. Consequently $L^{4k}p_0$ has degree at most $2k+1$ in $p_0$ and the coefficient of $p_0^{2k+1}$ is constant. Only pure quartic dynamics can contribute to that coefficient. Evaluate its Taylor derivatives at all positions zero, $p_0=1$, all other momenta zero. By homogeneity every surviving monomial there has exactly the required degree.

In those dynamics put $Q_i=(-1)^i q_i$. Then $\ddot Q_i=-\sum_{j\sim i}(Q_i+Q_j)^3$ with free endpoints. Formal Taylor comparison gives $Q_i(t)=\sum_{k\ge0}(-1)^k A_{i,k}t^{4k+1}$, $A_{i,0}=\mathbf1_{i=0}$ and

$$
 4k(4k+1)A_{i,k}
 =\sum_{j\sim i}\sum_{u+v+w=k-1}
 (A_{i,u}+A_{j,u})(A_{i,v}+A_{j,v})(A_{i,w}+A_{j,w}).
$$

All coefficients are nonnegative. At site zero, keeping just site-zero factors gives $A_{0,k}\ge 32^{-k}$ by induction, since $\binom{k+1}{2}/[4k(4k+1)]\ge1/32$. The required signed coefficient is $(-1)^k(4k+1)!\,A_{0,k}$. Projecting onto the monic Gaussian orthogonal polynomial of degree $2k+1$ in $p_0$ eliminates every lower power. Its squared norm is $(2k+1)!T^{2k+1}$ by the Hermite formula (or repeated Gaussian integration by parts). Thus

$$
 m_{8k}\ge ((4k+1)!)^2\,32^{-2k}(2k+1)!\,T^{2k}.
$$

Factorial growth proves (2). The calculation identifies both the nonlinear source of the tail and the importance of thermal averaging.

## Thermodynamic limit

The initial positions on any fixed initial segment converge in total variation. To see this, the compact self-adjoint transfer operator has kernel

$$
 K(x,y)=u(x)e^{-V(x-y)/T}u(y),\qquad u(x)=e^{-k_0 x^2/(4T)}.
$$

It is Hilbert-Schmidt and strictly positive pointwise. Its top eigenvalue $\lambda>0$ is simple and strictly dominant in modulus. Indeed replacing an extremal real eigenfunction by its absolute value strictly improves the absolute Rayleigh quotient for a sign-changing function, and two fixed-sign extremizers cannot be orthogonal. Compactness and the spectral theorem then give $\lambda^{-m}K^m u\to\phi\langle\phi,u\rangle$ in $L^2$, with $\phi$ the positive normalized eigenfunction. The initial-segment density to site $b$ has factors $u(q_0)\prod_{i=1}^b K(q_{i-1},q_i)$ times $(K^{n-b}u)(q_b)$ before normalization. Rescale that last factor by $\lambda^{-(n-b)}$. The integrated absolute error is bounded by $\|K^b u\|_2$ times the last-factor $L^2$ error, and the limiting normalizer is positive.

Here is a finite-time comparison to justify convergence of the dynamic correlations. Couple two lengths $n,m>b$ to agree initially on $[0,b]$ except on an event of probability tending to zero, using the common part of the densities and identical initial momenta there. Put $D_i=|\Delta q_i|+|\Delta p_i|$. For $i<b$ and $t\ge0$,

$$
 D_i(t)\le D_i(0)+\int_0^t A_i(s)\sum_{|j-i|\le1,\ j\ge0}D_j(s)\,ds,
$$

where $A_i$ is a constant times one plus the squares of adjacent stretches in both chains, using the difference of cubics. By (1) and invariance, $\|A_i(s)\|_a\le C a$ and $\|D_i(s)\|_a\le C\sqrt a$. To get a sharper iteration, use the second-order equation for positions instead. For $X_i=|\Delta q_i|$ it gives

$$
 X_i(t)\le(1+t)D_i(0)+\int_0^t(t-s) A_i(s)\sum_{|j-i|\le1,\ j\ge0}X_j(s)\,ds .
$$

After $b$ iterations from site zero, all initial terms vanish in $L^2$ as $m,n\to\infty$ for fixed $b,t$, by Hölder, uniform moments and the coupling. The remainder has $L^2$ norm bounded by

$$
 3^b \frac{t^{2b}}{(2b)!} (C(2b+2))^b C\sqrt{2b+2}.
$$

This uses Hölder at exponent $2(b+1)$ and the iterated kernel integral. The bound vanishes as $b\to\infty$. For the end momentum use one outer force integral without the factor $t-s$, followed by $b-1$ position steps, giving $t^{2b-1}/(2b-1)!$ in place of the displayed time factor, again vanishing. Thus $C_n(t)$ is Cauchy by the coupling and Cauchy-Schwarz. Its limit is continuous at zero by the uniform moment bound (2). The continuity theorem for characteristic functions yields weak convergence. Each moment in (2) passes to the limit by the next higher bound. This avoids any assumption that the moments determine a measure.

## Tail comparison

For any of these probability measures, take $k=\lfloor(R/(2b_0))^{4/5}\rfloor$ for large $R$. Markov's inequality gives the upper estimate $2^{-8k}$. For a lower estimate take $k=\lceil(2R/a_0)^{4/5}\rceil$. Then

$$
 \mu(|\omega|>R)\ge\frac{(m_{8k}-R^{8k})^2}{m_{16k}}
 \ge \tfrac14\left(\frac{a_0}{2^{5/4}b_0}\right)^{16k}
$$

by Cauchy-Schwarz. Subtract the upper estimate at $BR/2$ with $B>2$ large enough, absorbing fixed prefactors into $C$. This proves the asserted open-shell estimate. The shell width grows with $R$, so narrow gaps and singular spectral components remain possible.

## Sources and check

- [Physics Commons PC-2560](https://openrsi.foundation/openrsi-physics/commons/p/PC-002560/) for the target and limitations.
- [Periodically forced pinned anharmonic atom chains](https://arxiv.org/abs/2507.11319), especially equations (24), (32) and Figure 10. The paper reports the numerical response. The argument above concerns the equilibrium spectral measure in those formulas.

Run `python -I -B check.py` from this folder with standard Python. It compares the Taylor recursion to full polynomial Liouville derivatives including pinning, tests the coefficient lower bound, and checks angular cut-offs at $T=1$ by exact integer inequalities. See [output](check_output.txt) and [work log](log.md). These checks are independent of the proof and are not an official checker.
