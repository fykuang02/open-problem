# PC-90678 · A self-duality test for the Dirichlet logarithmic coefficient

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090678/)

**Partial result.** For the exact couplings and unordered-pair normalization in the question put $s=4\pi$, $V_n(\beta)=\operatorname{Var}_{n,\beta}\Psi(0)$ and let $\beta_c$ be the stated Dirichlet threshold. Then

1. $\beta_c\ge s$. For every $\beta<s$,
$$
 \liminf_n V_n(\beta)/\log n\ \ge 1/(4\pi^2).
$$
2. At $s$ one has $\limsup_n V_n(s)/\log n\le 1/(4\pi^2)$, one half of the Gaussian coefficient there.
3. For every $0<\beta<s^2/\beta_c$,
$$
 \lim_n V_n(\beta)/\log n=2/(\pi\beta).
$$

Consequently **milestone 2 is equivalent to $\beta_c=4\pi$**. If the threshold is larger, invisibility already fails at $4\pi$ strictly in the delocalized phase. If it equals $4\pi$, the first two milestones follow. I do not determine which alternative holds, or prove convergence of the smeared field up to the transition.

The input model and real-field normalization are those of the question and [Garban](https://arxiv.org/abs/2312.04536). See [Coquille, Dario and Le Ny, §2](https://arxiv.org/pdf/2412.15782) for variance comparison and [the periodic discrete Gaussian duality literature](https://arxiv.org/pdf/2212.03845) for the torus method. I use the finite periodic duality as background. The main issue here is transferring information to the **different Dirichlet problem** without assuming comparable fluctuations under different boundary conditions. The proof controls an integrated covariance discrepancy by a boundary free energy and discards a logarithmic number of low-frequency scales.

## Two finite Gaussian facts

Write $C(A)$ for the covariance at precision $A>0$ of a centered integer Gaussian with weights $\exp(-x^TAx/2)$. For $u,v$ arbitrary the covariance of $(u^Tx)^2,(v^Tx)^2$ is nonnegative. Indeed use independent copies $x,y$, write this covariance as half the expectation of the product of the two differences of squares, and condition on the common coordinate parity of $x+y$ and $x-y$. Given this parity these two vectors are independent with identical laws since the weights factor and the change is a bijection onto pairs of matching parity. The conditional product expectation is a square. Hence $C(A)$ decreases in positive-semidefinite order under **any** positive-semidefinite increase of precision, by differentiation into rank-one directions. This includes pinning coordinates to zero by infinite penalties.

Also $\mathbb E e^{u^Tx}\le e^{u^TA^{-1}u/2}$ by completing the square, since the shifted Gaussian sum is maximal at zero by Poisson summation with positive Fourier coefficients. In particular $C(A)\le A^{-1}$. Both facts apply to unconstrained coordinates after pinning.

## Periodic identity

On the ring of $N$ sites let $K$ have eigenvalues
$\lambda_k=|\sin(\pi k/N)|$, $0\le k<N$. Its conductances are the periodization of $J$ by the Fourier identity in the question. Take integer heights modulo common integer translation, using the unique representative with site 0 pinned to zero. Let $P$ be the principal matrix deleting that site and $C_P(\beta)=C(\beta P)$. Let $R$ extend a pinned vector by zero and subtract its spatial mean, so $P=R^T K R$. Put $C_\circ(\beta)=R C_P(\beta)R^T$ and $d_N(\beta)=N^{-1}\operatorname{Tr} C_\circ(\beta)$. The centered law is translation invariant and its covariance commutes with circular differences.

On the mean-zero hyperplane the lattice is the orthogonal projection of $\mathbb Z^N$. Its dual is the integer vectors of sum zero, equivalently the circular differences $D x$ of integer heights modulo constants, bijectively. Writing $K^+$ for the inverse on this hyperplane and zero on constants, $D^TD=4K^2$ gives $D^TK^+D=4K$. Hence with $\beta^*=s^2/\beta$, Poisson summation gives
$$
 \beta C_\circ(\beta)+\beta^* C_\circ(\beta^*)=K^+.                        \tag{1}
$$
In detail, insert a real linear source in the Gaussian theta sum, complete the square and take the second derivative of the logarithm at zero. The correction to $K^+/\beta$ is minus $(2\pi/\beta)^2 K^+D C_\circ(\beta^*) D^TK^+$. The dual weight is $\exp[-(2\pi^2/\beta)x^T D^TK^+D x]$. Circulant commutation gives (1). In particular,
$$
 d_N(s)=\frac{g_N}{2s},\qquad
 g_N=N^{-1}\operatorname{Tr}K^+=\frac{2}{\pi}\log N+O(1),                \tag{2}
$$
by comparing the cosecant sum to the reciprocal distances from its two ends.

## Integrated boundary comparison

Use the Dirichlet matrix $A$ on sites $1,\ldots,N-1$, with all other integers set to zero. Its diagonal is $a_0=\sum_{m\ne0}J(|m|)$ and off-diagonal entries are $-J(|i-j|)$. Define $B$ diagonal by
$$
 B_{ii}=\sum_{j=1}^{N-1}\sum_{l\ne0}J(|i-j+lN|),\qquad E=P+B .
$$
Here $P$ has diagonal $a_0-\sum_{l\ne0}J(|lN|)$, so $E-A$ is exactly the Laplacian of the excess off-diagonal image bonds. Thus $E\ge P,A$. Also $B_{ii}\le C(1/i+1/(N-i))$ by summing the two exterior tails, so $\operatorname{Tr}B=O(\log N)$. The pinned real Gaussian has $(P^{-1})_{ii}=(e_i-e_0)^T K^+(e_i-e_0)\le4g_N$.

Write $C_E=C(\beta E)$ and use analogous notation throughout. On any compact inverse-temperature interval $I=[a,b]\subset(0,\infty)$,
$$
 \int_I\operatorname{Tr}P(C_P-C_E)\,d\beta=O_I((\log N)^2).                \tag{3}
$$
Indeed $0\le\Phi=\log Z(\beta P)-\log Z(\beta E)\le
 \frac\beta2\operatorname{Tr}(BC_P)\le \frac12\operatorname{Tr}(BP^{-1})$
by Jensen. Differentiation gives $\operatorname{Tr}P(C_P-C_E)=-2\Phi'+\operatorname{Tr}BC_E$, proving (3).

Let $\Delta=R(C_P-C_E)R^T$. It is positive semidefinite, at most $K^+/\beta$, and $\operatorname{Tr}K\Delta$ is the integrand of (3). For $m=\lceil(\log N)^3\rceil<N/2$ the modes of cyclic index distance at most $m$ from zero contribute at most $O_I(\log(2m))$ to $N^{-1}\operatorname{Tr}\Delta$ by the cosecant bound. On the complement $\lambda_k\ge 2m/N$, so their integrated contribution is $O_I((\log N)^2/m)$. Therefore
$$
 \int_I d_N(\beta)\,d\beta\ \le\
 \int_I V_N(\beta)\,d\beta +O_I(1+\log\log N).                           \tag{4}
$$
Indeed $C_E\le C_A$, subtracting the spatial mean can only reduce trace, and every site of the Dirichlet interval has variance at most $V_N$ by enlarging the interval about that site. The latter uses pinning comparison. This derivation needs no interchange of the temperature derivative with a thermodynamic limit.

For fixed $\beta<s$, take $I=[\beta,s]$. By monotonicity the left side of (4) is at least $|I|d_N(s)$, while the variance integral is at most $|I|V_N(\beta)$. Together with (2) this gives assertion 1.

## Returning from a localized dual interval

If $a>\beta_c$ then $\sup_N V_N(a)<\infty$ by definition and monotonicity. Consequently (4) implies $\int_I d_N=O_I(1+\log\log N)$ on compact intervals strictly above $\beta_c$. If $I$ lies strictly below $s^2/\beta_c$, the interval of dual temperatures lies strictly above $\beta_c$. Taking the trace in (1), changing variables on that compact interval and applying (4) twice give
$$
 \int_I V_N(\beta)\,d\beta
   \ge g_N\int_I\frac{d\beta}{\beta}-O_I(1+\log\log N).
$$
For a point $\beta$ in the asserted range use $I=[\beta,\beta+\eta]$ and monotonicity, divide by $\eta\log N$, take the lower limit in $N$ and then let $\eta\downarrow0$. The upper bound is the real Gaussian bound stated in the question. This proves assertion 3.

## The upper bound at self-duality

This step uses an oversized ring to avoid changing the temperature at the possible transition. Let $m=2n+1$, $N=\lceil m(\log m)^2\rceil$, and condition this ring to be zero off a contiguous interval of length $m$ that excludes the pinned point. Denote its principal precision before multiplication by $s$ by $K_W$. The conditional centered ring variable at the middle is
$X=\Psi(0)-N^{-1}\sum_{i\in W}\Psi(i)$, now centering the interval label at 0. By pinning, its variance is at most $d_N(s)$. Each uncentered interval height has variance at most $4g_N/s$ by comparison with the pinned ring. Thus the conditioned middle height has standard deviation at most
$\sqrt{d_N(s)}+(m/N)\sqrt{4g_N/s}$.

The Dirichlet matrix $A_W$ differs from $K_W$ by at most $C/N^2$ entrywise, including the diagonal, since the omitted images are at distances at least $N-m$. Consequently the absolute change of the exponent is bounded by $U=Cm\sum_{i\in W}\Psi_i^2/N^2$. Under the conditioned law the sub-Gaussian bound above gives $\mathbb E e^{2U}=1+o(1)$: use Jensen on the spatial average of exponentials with coefficient $2Cm^2/N^2$ on a single squared height. Each height is sub-Gaussian with variance proxy at most $4g_N/s$, and the product of that proxy with the coefficient tends to zero. This last estimate follows directly by integrating the sub-Gaussian moment bound against a standard real Gaussian auxiliary variable. Hence the normalized Radon–Nikodym derivative of the Dirichlet law tends to one in $L^2$, using $(e^U-1)^2\le e^{2U}-1$. The fourth moment of the central height under the conditioned law is $O((\log N)^2)$ by the same tail bound. Cauchy–Schwarz therefore changes its variance by $o(\log N)$. Since $\log N/\log n\to1$, (2) proves assertion 2.

## A mesoscopic joint field limit

Here is an additional conclusion in the same dual-localization range. Let $0<\beta<s^2/\beta_c$, $r=r_n\to\infty$ with $r(\log n)^2/n\to0$, and take finitely many real $g\in C_c^1(\mathbb R)$ with $\int g=0$. Put
$$
 f_r(j)=\int_{j/r}^{(j+1)/r}g(u)\,du,\qquad
 X_{n,r}(g)=\sum_j f_r(j)\Psi(j).
$$
These variables converge jointly to the centered Gaussian field with variance form
$$
 \beta^{-1}\mathcal V(g)=\frac1{\pi\beta}
      \int_{\mathbb R}\frac{|\widehat g(\xi)|^2}{|\xi|}\,d\xi,\qquad
 \widehat g(\xi)=\int_{\mathbb R} g(u)e^{-i\xi u}\,du .                  \tag{5}
$$
The exact cell integrals enforce zero mass. The same result holds for samples $g(j/r)/r$ after subtracting their total mass times the weights of any fixed smooth unit-mass bump sampled by cell integration. These normalized samples obey the same Fourier estimates and continuum convergence below. This is a bulk window result. The macroscopic interval and nonzero-mass tests of milestone 3 are not covered.

**Gaussian comparisons.** Let $F_r(k)=\sum f_r(j)e^{-ikj}$. Uniformly for $|k|\le\pi$ one has
$$
 |F_r(k)|\le C\min(r|k|,(r|k|)^{-1})
$$
by cancellation, bounded first absolute moment of order $r$, and the discrete variation bound $C/r$ by differentiability. Also $F_r(\xi/r)\to\widehat g(\xi)$ locally uniformly. Thus both the unscaled real ring variance
$N^{-1}\sum_{k=2\pi l/N,\ k\ne0}|F_r(k)|^2/|\sin(k/2)|$
and its full-line integral counterpart with measure $dk/(2\pi)$ tend to $\mathcal V(g)$ when $N$ is comparable to $n$, using a single Brillouin zone. Indeed the rescaled mesh tends to zero and the two tails are bounded by the integrable envelopes $C|\xi|$ and $C|\xi|^{-3}$. The real Dirichlet variance is bounded above by the line integral: maximize $2(f_r,x)-(x,Kx)$ over supported real vectors and complete squares pointwise in Fourier space with the infinite-line symbol. Hence the integer Dirichlet variance at $\beta$ has upper limit at most (5).

**Translated tests.** Use a ring of length $N=n$ with the same pinned and comparison matrices as before. For each cyclic shift $l$ apply the test $f_r^{(l)}$ to the mean-subtracted ring, interpreting its weights periodically. For any compact inverse-temperature interval $I$ the integrated average error in replacing the ring covariance by $R C_E R^T$ satisfies
$$
 \int_I\frac1N\sum_l (f_r^{(l)})^T\Delta f_r^{(l)}\,d\beta
 \le \frac{Cr}N\int_I\operatorname{Tr}K\Delta\,d\beta=o(1).                \tag{6}
$$
Indeed averaging the outer products gives a circulant operator with Fourier eigenvalues $|F_r(k)|^2/N$, at most $Cr\lambda(k)/N$ by the preceding estimate. Each shift has bounded ring variance by Gaussian comparison, so the $O(r)$ shifts crossing the cut can be discarded at cost $o(1)$ in the average. For every other shift the mean subtraction vanishes against the test. The variance at $E$ is at most its Dirichlet variance on sites $1,\ldots,N-1$ and therefore at most $\operatorname{Var}_{n,\beta} X_{n,r}(g)$ by recentering and enlarging. More explicitly, take a support enclosure $[-Cr,Cr]$ including zero and discard all shifts for which that enclosure crosses the cut. Then the recentered Dirichlet interval is contained in $[-n,n]$.

**Dual estimate.** For any compact temperature interval $I^*$ strictly above $\beta_c$ (parameters here are inverse temperatures), apply (6) there. The good-shift upper bound can now be taken to be the infinite-volume pinned-exterior covariance form on $f_r$ at $\min I^*$. This form is the limit of Dirichlet covariances on fixed tests as the interval grows. It exists by monotonicity and bounded single-site variances, is positive and translation invariant by cofinality, and has finite diagonal. Its kernel thus has a finite positive spectral measure on the circle by the Fourier representation theorem for positive-definite sequences. The quadratic form on $f_r$ tends to zero by dominated convergence: $F_r$ is bounded, vanishes exactly at zero and tends to zero at every other fixed frequency. Translation invariance of the ring and (6) prove that its integrated dual variance tends to zero.

Apply (1) to $f_r$ and integrate on any compact $I$ strictly inside $(0,s^2/\beta_c)$. The last estimate applies after changing variables to dual temperatures with bounded weights. Consequently the integrated ring variance tends to $\int_I\mathcal V(g)/\beta\,d\beta$. The good-shift comparison on the original interval gives at least this lower limit for the integrated Dirichlet variance. The same right-interval monotonicity argument as for assertion 3 now gives variance convergence at each such $\beta$.

**From variance to law.** For a test $f$ and integer Gaussian of precision $A_0$, let $v=f^TA_0^{-1}f$ and $v'$ be the actual variance. The completed-square Poisson formula yields
$$
 0\le 1-e^{-t^2 v/2}\mathbb E e^{t(f,\Psi)}
    \le t^2(v-v')/2.
$$
Indeed the normalized product subtracted from one is a dual expectation of $\cos(2\pi t (A_0^{-1}f,m))$, and the second derivative at zero gives the dual second moment $v-v'$. Apply $1-\cos x\le x^2/2$. The Gaussian comparisons and variance convergence squeeze $v-v'$ to zero. Moment generating function convergence and arbitrary real linear combinations prove the joint assertion.

Run `python check.py` with NumPy. It checks the image-bond matrix identity and the duality at and away from $s$ by truncated small-ring sums. No asymptotic claim uses this truncation.
