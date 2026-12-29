# A sharp change in resolution at the edge of a diffusive rate band

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [Physics Commons PC-2501](https://openrsi.foundation/openrsi-physics/commons/p/PC-002501/).

## A microscopic class with fixed hydrodynamic data

Take an infinite chain of two qubits per cell at any fixed finite inverse temperature for a sum of identical single-qubit diagonal energy terms, with no intra-cell coupling. Independently swap neighboring first qubits at rate $D>0$ per edge and reset each second qubit to its thermal state at rate $\lambda>0$. These are local Lindblad terms preserving the product thermal state. One may include its on-site Hamiltonian. Let $Z_j$ and $Y_j$ be the respective centered diagonal spin observables divided by their positive equilibrium standard deviations. For a finite real sequence $a_j$ use
$$
 O=\sum_j a_j Z_j+\sqrt A\,Y_0,\qquad A\ge0 .
$$
Its equilibrium symmetrized connected correlation is
$$
 C(t)=\int_0^\pi x(k)^t |a(e^{ik})|^2\,\frac{dk}{\pi}+ A x_0^t,
\quad x(k)=e^{-2D(1-\cos k)},\quad x_0=e^{-\lambda}.
$$
Indeed the swap generator acts on the $Z$ span by the discrete Laplacian times $D$, and $Y_0$ is an eigenoperator. The diagonal test algebra is classical, so symmetrization changes nothing.

Fix an integer $K\ge0$, $0<M<1$. Specify the uncertainty class by
$$
 |a(e^{ik})|^2=1+M w_K(k) f(\cos k),\qquad
 w_K(k)=((1-\cos k)/2)^K ,
$$
where $f$ ranges over real polynomials bounded by one on $[-1,1]$. Every such weight has a finite real spectral factor by Fejér–Riesz (for the real even positive polynomial choose reciprocal roots on one side of the circle in conjugate pairs). The nuisance perturbation to the baseline correlation is uniformly $O_{K,D}(M t^{-K-1/2})$ for $t\ge1$ by the quadratic lower bound on $1-\cos k$. The first $K$ half-integer diffusive terms are therefore fixed.

## Joint resolution test

Sample at integer times $h,\ldots,h+N$, $h\ge0$, with absolute error at most $\delta$ per sample. Compare a model with no exponential to a model with a prescribed $(A,x_0)$, allowing different nuisance polynomials. Put $d\nu=dk/\pi$, $x=x(k)$. The critical amplitude is

$$
 A_*=\frac{2}{x_0^h}\inf_{\deg P\le N,\ P(x_0)=1}
 \left\{M\int x^h w_K|P(x)|\,d\nu+
              \delta\sum_{j=0}^N |P_j|\right\},
 \qquad P(x)=\sum_{j=0}^N P_j x^j .
$$

Above $A_*$ the data sets are disjoint. Strictly below it, identical reported data are possible with finite-support probes. Equality is a closure statement. Subtract the baseline first. The nuisance and noise set is centrally symmetric and convex. Its support function in direction $(P_j)$ is the braces: continuous approximants to the sign of $P(x)$ attain the integral in the limit, and polynomials in $\cos k$ approximate them uniformly with rescaling to the unit ball. The set has nonempty interior because its support function is positive in every nonzero direction and it spans finite-dimensional data space. The difference set is twice this set. Separation of its closure gives the formula, and a convex set contains the interior of its closure. Equivalently, any strictly interior target lies inside a simplex with vertices approximable by allowed data and hence is achieved exactly. This explains why a finite probe suffices despite no uniform support bound.

For **two** proposed rates and amplitudes, the same separation compares
$|A x_0^hP(x_0)-A' (x'_0)^h P(x'_0)|$ directly to twice the braces for arbitrary $P$. Longer windows can only help when they contain the old window. Increasing $K$ reduces the threshold by the pointwise weight ordering. Delaying the entire window $j$ steps at zero noise multiplies the threshold by a factor between $(b/x_0)^j$ and $x_0^{-j}$, $b=e^{-4D}$. In particular a late start is costly beyond the rate band. At positive noise $A_*\ge 2\delta x_0^{-h}$ and the coefficient cost penalizes unstable extrapolation.

## Sharp asymptotics for exact data

Hold $h,K,D,M,x_0$ fixed with $0<x_0<1$. Write $y(x)=(2x-1-b)/(1-b)$ and $y_0=y(x_0)$. At $\delta=0$,
$$
 A_*\asymp
 \begin{cases}
 e^{-N\eta}, & x_0<b,\quad \eta=\operatorname{arcosh}|y_0|,\\
 (N+1)^{-1}, & b\le x_0<1 .
 \end{cases}
$$
Here $x_0<b$ means a rate **higher** than the whole diffusive band. The constants are not uniform as the rate approaches a band edge.

The pushforward of $d\nu$ is comparable to the arcsine law in $y$ since $x$ as a function of $\cos k$ has derivative bounded above and below by positive constants. Also $w_K$ is comparable to $(1-y)^K$. In particular the integral controls the arcsine $L^1$ norm of $Q(y)=(1-y)^K P(x(y))$ up to constants. Expand $Q$ in Chebyshev polynomials $T_j$. Each coefficient is at most twice this norm by cosine orthogonality. Since $Q(y_0)=(1-y_0)^K>0$, summing $|T_j(y_0)|$ up to $N+K$ gives both lower bounds: the sum is $O(e^{N\eta})$ outside and $O(N+1)$ inside.

Outside, use $T_N(y)/T_N(y_0)$ for the upper bound. Inside, put $y=\cos\theta$, $y_0=\cos\theta_0$. With
$G_N(u)=|\sum_{j=0}^N e^{iju}|^2/(N+1)$,
take $G_N(\theta-\theta_0)+G_N(\theta+\theta_0)$ divided by its value at $\theta_0$. This even trigonometric polynomial is a degree-$N$ polynomial in $y$, the numerator has bounded integral, and the denominator is at least $N+1$, including the endpoint $\theta_0=\pi$.

## A scale versus a tolerance time

For the baseline $f=0$ and $A>0$ the exact time beyond which the baseline error stays below or equal to $\epsilon$ is $\max(0,\log(A/\epsilon)/\lambda)$. Resolving the exponential at arbitrarily small positive amplitude as $N$ grows does not force this time to be of order $1/\lambda$. With $f=1$ the deviation is positive and monotone, and the additional term is of order $t^{-K-1/2}$ by also restricting the integral to $0\le k\le t^{-1/2}$. At small tolerance the onset then grows as $\epsilon^{-1/(K+1/2)}$ at fixed rate and amplitude.

## Prior results and scope

Qingyun Qian's [#3066](https://github.com/OpenRSI-Foundation/physics-commons/issues/3066) gives separation tests under supplied remainder intervals and derives budgets in SWAP models. I retain one common bounded spectral distortion across the window and prove matching lower and upper resolution rates, including local realizations below threshold.

See [Planckian dissipation](https://arxiv.org/abs/2107.07802), [diffusive fluctuations](https://arxiv.org/abs/2310.16948) and [Dritschel and Rovnyak on Fejér–Riesz factorization](https://arxiv.org/abs/0903.3639).

This is an open quantum Markov example and an inverse problem over a specified nuisance class. The probe support is finite per experiment but can grow with the sample count. No closed Hamiltonian result or universal unknown-tail assumption is asserted.

## Verification

The test constructs exterior and in-band polynomial filters, evaluates their exact-data costs by quadrature and checks them against the analytic scaling bounds. These are candidate filters, not a numerical minimization. Run `python -B -X utf8 check.py` using Python 3 with NumPy and SciPy and compare with [check_output.txt](check_output.txt).
