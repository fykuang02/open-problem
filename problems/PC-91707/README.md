# A logarithmic lower bound with coefficient 1/32 for the binary exclusion record

**Partial result for [PC-91707](https://github.com/OpenRSI-Foundation/physics-commons/issues/17967).** Consider exactly the parallel two-layer swap dynamics in the question. Write $I_t=I(X_0:X_t\mid X_1,\ldots,X_{t-1})$ in nats. With stationary blocks of length $N$ let $E_N=I(X_{1-N:0}:X_{1:N})$, where a colon inside a subscript includes both endpoints. I obtain
$$
\liminf_{N\to\infty}\frac{E_N}{\log N}\ \ge\ \frac1{32},
\qquad
\liminf_{N\to\infty}\frac{\sum_{t=1}^N t I_t}{\log N}\ \ge\ \frac1{32}.
\tag{1}
$$
Thus $\limsup t^2 I_t\ge1/32$. This rules out any smaller limiting coefficient or strictly faster eventual power law. It leaves open a matching upper bound and pointwise convergence. In fact (1) holds for any fixed i.i.d. Bernoulli density $p\in(0,1)$.

[Wang, Liang and Yang, Eq. (9)](https://arxiv.org/pdf/2610.36058#page=5) give the Gaussian hydrodynamic prediction and supporting numerics. See also [Iadecola, Sec. III](https://arxiv.org/pdf/2607.06689v2#page=6) for single-probe memory. The issue here is transferring a coefficient to the actual discrete binary record. The method below passes only a lower bound through a noisy coarse observation. It controls the growing number of observables in total variation. Fixed-dimensional Gaussian convergence alone would not give (1).

## 1. Reduction and observations

Product measure is invariant at every half-step, since the update is a random permutation. Start at the earliest required time in that measure. With $H_n$ the entropy of $n$ consecutive bits and $H_0=0$, stationarity gives
$$
I_t=2H_t-H_{t-1}-H_{t+1},\qquad
E_N=2H_N-H_{2N}=\sum_{t=1}^{2N-1}\min(t,2N-t) I_t.
$$
Taking $N=\lfloor M/2\rfloor$ bounds $E_N$ by $\sum_{t\le M}t I_t$, proving the second assertion from the first. If eventually $t^2 I_t\le c$, the weighted sum is at most $c\log M+O(1)$.

Let $Y_s=(X_s-p)/\sqrt{p(1-p)}$ and use the same normalization for spins elsewhere. Their mean propagation over a half-step is pair averaging. The autocovariance is
$$
q_0=1,\quad q_h=\tfrac12\,4^{-h}\binom{2h}h
   =c_0 h^{-1/2}+O(h^{-3/2}),\quad h\ge1,\quad c_0=1/(2\sqrt\pi).
\tag{2}
$$
Indeed, propagate a site delta backwards. The first averaging splits it over a pair, then each alternating averaging sends half the mass on each pair to each adjacent pair in the other partition. After $2h$ layers the pair masses are binomial of order $2h-1$, with center entries $\binom{2h-1}{h}2^{1-2h}$. The site is one of two equal entries in a center pair.

Fix $0<\epsilon<1$, log spacing $d>0$, $M=N^\epsilon$, $m=\lfloor\log(N/M)/d\rfloor$, $A_j=M e^{jd}$. For $0\le j<m$ observe
$$
Z_j^\pm=\frac1d\sum_{A_j\le r<A_{j+1}} r^{-3/4}Y_{s_\pm(r)},
\qquad s_+(r)=r,\quad s_-(r)=1-r,
$$
with integer $r$. Add independent standard Gaussian noise to every coordinate, independently of the chain, giving $V^\pm$. Data processing gives $E_N\ge I(V^-:V^+)$. Write $D=2m$. Constants below may depend on fixed $p,d,\epsilon$.

## 2. A Gaussian comparison for all bins together

Let $Z$ collect the $D$ coordinates. We show that $V$ has total variation distance $o(1)$ from the centered Gaussian with the same covariance. By (2) each coordinate of $Z$ has variance $O(1)$, since a bin of order $A$ has $O(A)$ terms and the sum over pairs of their absolute covariances is $O(A^{3/2})$.

Work in the finite backward cone. The field after each half-step equals the pair-averaged input plus, on each updated bond $(x,y)$, a fresh independent fair sign times
$$
(e_x-e_y)(Y_x-Y_y)/2,
$$
where $Y_x,Y_y$ now denote the bond inputs. Iterating this linear recursion expresses $Z$ as the sum of initial independent spins times deterministic column vectors $b_x$ and martingale differences
$$
\sum_{e=(x,y)} v_{\ell e}\,\xi_{\ell e}(Y_x-Y_y)/2
$$
at successive layers $\ell$. Here $v_{\ell e}$ is the difference of the two vector coefficients propagated back from all observations on or after the layer output. Coefficients at a given layer are deterministic, regardless of the earlier random spins. Orthogonality gives
$$
\sum_x\|b_x\|^2+\tfrac12\sum_{\ell,e}\|v_{\ell e}\|^2
=\mathbb E\|Z\|^2=O(D).
\tag{3}
$$

The following bounds are uniform in record length:
$$
\max_x\|b_x\|+\max_{\ell,e}\|v_{\ell e}\|\le C\sqrt D\, M^{-1/4},
\qquad
\sum_\ell\left(\sum_e\|v_{\ell e}\|^4\right)^{1/2}\le C D M^{-1/4}.
\tag{4}
$$
For a single observation propagated back $a$ layers, the largest coefficient is $O((1+a)^{-1/2})$. The spatial difference on the next matching has $\ell^1$ norm $O((1+a)^{-1/2})$ by unimodality. Its supremum is $O((1+a)^{-1})$, by the binomial representation and the Fourier bound
$$
\int_{-\pi}^{\pi}|1-e^{i\theta}|\,|\cos(\theta/2)|^{a-1}\,d\theta=O(1/a)
\quad(a\ge1).
$$
Treat $a=0$ directly. The $\ell^4$ norm is therefore $O((1+a)^{-7/8})$. Summing the first coefficient bound over one bin with weights $O(A^{-3/4})$ gives $O(A^{-1/4})$, also bounding differences up to a factor two. For the second bound in (4), a bin occupies $O(A)$ successive layers. Inside it or within $O(A)$ layers before it, the norm of its weighted differences in $\ell^4(e)$ is at most $C A^{-3/4} A^{1/8}$. At distance $a>A$ before it, the bound is $C A^{1/4}a^{-7/8}$. Squaring and summing over layers costs $O(A^{-1/4})$ in total. Use the triangle inequality on the squared coordinates in $\ell^2(e)$ to sum over bins.

For clarity, replace layers by independent Gaussians in reverse time order, with **unconditional** covariance matched separately at each layer. Test against any function bounded by one after convolution with the final standard Gaussian. Its derivatives of orders one through three along unit vectors have bounds independent of $D$ by the one-dimensional Gaussian derivative integrals. Mixed derivatives satisfy the corresponding bounds by polarization. Additional independent translations or convolutions preserve these bounds.

At layer $\ell$, condition on the input and the entire past. Future replacements are already independent. Replacing the independent signs on its bonds by scalar Gaussians of the same variance costs at most $C\sum_e\|v_{\ell e}\|^3$, by Taylor expansion through second order and bounded spin inputs. The new conditional Gaussian has covariance differing from the deterministic target by
$$
R_\ell=\sum_e v_{\ell e}v_{\ell e}^{\mathsf T}
  \left((Y_x-Y_y)^2/4-1/2\right).
$$
At this fixed time the inputs are unconditionally independent on distinct bonds. Thus $\mathbb E\|R_\ell\|_{\rm F}^2\le C\sum_e\|v_{\ell e}\|^4$. Interpolating between the two Gaussian covariances costs at most $C\sqrt D\,\mathbb E\|R_\ell\|_{\rm F}$. Indeed, differentiate the expectation along the covariance segment to get half the contraction of the difference with the expected Hessian, whose operator norm is bounded. This follows by Gaussian integration by parts, adding a small independent covariance first if singular. The bound is uniform in the past translation. It requires no temporal independence of the variances.

Finally replace the independent initial spins at cubic cost $C\sum_x\|b_x\|^3$. Equations (3)–(4) give total error $O(D^{3/2}M^{-1/4})=o(1)$, as claimed.

This comparison changes each of the differential entropies of the two marginals and the joint vector by $o(D)$. Here is a direct justification. In dimension $q=m$ or $2m$, both densities are bounded by $(2\pi)^{-q/2}$ and have second moment $O(q)$. At total variation $\tau$, split their common mass $1-\tau$ from the two residuals. Normalized residuals have density at most $(2\pi)^{-q/2}/\tau$ and second moment $O(q/\tau)$. Their entropies lie between $(q/2)\log(2\pi)+\log\tau$ and $(q/2)\log(C/\tau)$ by the density bound and Gaussian maximal entropy. The entropy of each mixture differs from the weighted entropies by at most binary entropy $H_2(\tau)$. The difference is $o(q)$ as $\tau\to0$. Handle $\tau=0$ by equality.

## 3. Logarithmic time and Gaussian information

The limiting within-side and cross-side kernels after $r=e^x$, with log-bin averages, are respectively
$$
K(x)=(2\sinh(|x|/2))^{-1/2},\qquad J(x)=(2\cosh(x/2))^{-1/2}.
$$
For either kernel put
$$
a_l(W)=d^{-2}\int_0^d\int_0^d W(ld+x-y)\,dx\,dy .
$$
The covariance of the comparison Gaussian has diagonal blocks $I+c_0 T_m(K)$ and cross blocks $c_0T_m(J)$ up to entrywise $O_d(M^{-1/2})$, with $T_m(W)_{ij}=a_{i-j}(W)$.

To verify this error, replace lattice terms in (2) by integrals on $[r,r+1)\times[q,q+1)$ with kernel $c_0|r-q|^{-1/2}$ on one side and $c_0(r+q)^{-1/2}$ across sides, moving the arguments through the cells. On one side the error per cell before weights is at most $C(1+|r-q|)^{-3/2}$, using integrability for the diagonal and its two neighbors. Across sides the shift by one is also covered by this bound. For two bins of sizes comparable to $A\le B$, summing the weighted errors costs $O_d(A^{1/4}B^{-3/4})$. Replacing the weights by their continuous versions introduces relative error $O(1/M)$ in bounded integrals. Moving an endpoint by at most one costs $O_d(A^{-3/4}B^{-1/4}+B^{-3/4}A^{-1/4})$ since integrating an inverse square-root singularity over length $B$ costs $O(\sqrt B)$. The log change of variables gives the displayed kernels. The matrix error in operator norm is $O_d(D M^{-1/2})=o(1)$.

For $\widehat W(\omega)=\int W(x)e^{-i\omega x}dx$, beta integrals give
$$
\widehat J=\frac{|\Gamma(1/4+i\omega)|^2}{\sqrt\pi},
\qquad
\widehat K=2\operatorname{Re}B(1/4+i\omega,1/2)
=\sqrt2\cosh(\pi\omega)\widehat J .
$$
Substitute $e^x$ for $J$ and $e^{-x}$ on the positive axis for $K$, then use the gamma reflection formula. Both are positive with $\widehat J/\widehat K\le1/\sqrt2$. Thus the proposed noiseless block covariance is positive semidefinite by integration against the bin indicators. With noise, all eigenvalues are at least one, so the $o(1)$ operator errors cost $o(m)$ in log determinants.

Write $S_W(\theta)=\sum_{l\in\mathbb Z} a_l(W)e^{-il\theta}$. The coefficients are absolutely summable for fixed $d$. With $\mathrm{sinc}(x)=\sin(x)/x$, extended at zero,
$$
S_W(\theta)=\frac1d\sum_{j\in\mathbb Z}
 \widehat W((\theta+2\pi j)/d)\,
 \mathrm{sinc}^2((\theta+2\pi j)/2).
$$
Indeed the right side has the stated Fourier coefficients by Fourier inversion after box averaging. The squared sinc ensures integrability and uniform convergence of the aliases. In particular $0\le S_J\le S_K/\sqrt2$.

An orthogonal symmetric and antisymmetric change of variables diagonalizes the two-by-two array of blocks. The Gaussian log-determinant formula then yields
$$
\lim_{N\to\infty}\frac{I(V^-:V^+)}{m}
=-\frac1{4\pi}\int_{-\pi}^{\pi}\log\left(1-
 \left[\frac{c_0 S_J}{1+c_0 S_K}\right]^2\right)d\theta .
$$
For the log-determinant limit, apply this elementary argument to each of $1+c_0 S_K$ and $1+c_0(S_K\pm S_J)$. The spectra of all finite sections are between one and a finite constant depending on $d$ by the Fourier quadratic form. For monomials the normalized trace converges to the circle average, first for banded matrices by discarding a bounded boundary layer, then by truncating the absolutely summable diagonals in operator norm. Uniform polynomial approximation gives the same for the logarithm.

## 4. The coefficient

Divide by $\log N$, use $m/\log N\to(1-\epsilon)/d$, and set $\theta=d\omega$. For fixed $\omega$, $d S_W(d\omega)\to\widehat W(\omega)$ as $d\downarrow0$. The nonzero aliases are bounded by $C_\omega d^2\sum_{j\ne0}j^{-2}$ after multiplying by $d$. The standard noise in the denominator becomes negligible at each such frequency. Apply Fatou's lemma to the nonnegative integrands extended by zero outside $[-\pi/d,\pi/d]$. Hence
$$
\liminf_{N\to\infty}\frac{E_N}{\log N}
\ge \frac{1-\epsilon}{4\pi}\int_{\mathbb R}
-\log\left(1-\tfrac12\,\mathrm{sech}^2(\pi\omega)\right)d\omega
=\frac{1-\epsilon}{32}.
$$
Indeed $\int_{\mathbb R}-\log(1-a^2\mathrm{sech}^2 x)\,dx=2\arcsin^2 a$ for $0\le a<1$, by differentiating and substituting $\tanh x$. Let $\epsilon\downarrow0$ last. These are successive limits. No Gaussian approximation uniform in shrinking bin width is assumed.

## Scope and checks

The information of the unresolved fine observations can only raise this lower bound. Neither an upper bound of the same order nor a Tauberian step turning an aggregate into a pointwise limit is supplied. Run `python -B check.py` with Python 3. The script checks the two-layer return probability, the random-innovation covariance accounting on finite cones, the triangular entropy identity on an enumerated binary record and numerical quadrature of the limiting integral. These are finite checks of identities in the proof.

## Research record

[PC-91707](https://openrsi.foundation/openrsi-physics/commons/p/PC-091707/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Two-layer backwards averaging and innovations through 41 steps, exact six-bit record, numerical integral.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
