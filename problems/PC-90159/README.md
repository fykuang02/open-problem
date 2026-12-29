# A cubic variational bound for a band of critical microcanonical modes

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90159](https://openrsi.foundation/openrsi-physics/commons/p/PC-090159/) · Research extension · Pending independent review

## Claim

Let $M_N$ have $\sum q_i=N$, $\sum q_i^2=2N$, $q_i\ge0$, intrinsic occupation metric and normalized surface measure, exactly as in [#1843](https://github.com/OpenRSI-Foundation/physics-commons/issues/1843). Write $\lambda_{N,j}$ for the $j$th min-max value on the mean-zero subspace of the full Neumann form, indexed from 1. This convention needs no compact-resolvent assumption. Let $E_\ell$ be the $\ell$th eigenvalue of
$$
-D_y^2+y^3/4,\qquad y>0,\qquad g(0)=0.
$$

For each fixed positive integer $\ell$,
$$
\limsup_{N\to\infty}N^{2/5}\big(\lambda_{N,\ell N}-1/4\big)\le E_\ell .
$$
In particular $E_1\le(5/2)\pi^{-1/5}$. The same bound with $E_\ell$ holds at index $\ell$ if we restrict to permutation-invariant functions. The construction uses bumps at occupations of order $N^{1/5}$. Neither optimality of the correction exponent for the actual gap nor a matching positive lower correction is claimed.

[Bo Chen, #2269](https://github.com/OpenRSI-Foundation/physics-commons/issues/2269) already proved the limit in the question, with lower bound $1/4-CN^{-5/8}$. Combined with that input, a band of at least $\ell N$ min-max levels converges to $1/4$. The upper bounds below are independent of the lower-bound argument. The one-coordinate density and Fourier method are from [§6 of that proof](https://github.com/bochencs/pc90159-microcanonical-critical-neumann-gap/blob/5347adf67e5ac7d9ac97cf2de9ed1e101e519b26/PROOF.md). Earlier exponential trials and fixed-coordinate asymptotics are in the proposal. For the physical setting see [Arezzo, Balducci, Piergallini, Scardicchio and Vanoni](https://arxiv.org/abs/2102.10298) and [Arezzo and Scardicchio](https://arxiv.org/abs/2611.02025).

## Conditional density on the moving scale

For independent rate-one exponentials, let $p_n$ be the joint density of their sum and sum of squares. The marginal of $j=1,2$ coordinates under surface measure is
$$
 e^{-\sum x_i}\,
 \frac{p_{N-j}(N-\sum x_i,2N-\sum x_i^2)}{p_N(N,2N)}
 \qquad(x_i>0).
$$
Indeed the coarea Jacobian of the two constraints is constant on each level. As in #2269, one may evaluate at the specified level by continuity, using the polar integral in the zero-sum hyperplane. The boundary walls have sphere measure zero at positive radius, and at zero radius the power of the radius tends to zero for the large remaining dimensions in use.

With
$\Sigma=\left(\begin{smallmatrix}1&4\\4&20\end{smallmatrix}\right)$,
the following estimate is uniform in $z\in\mathbb R^2$:
$$
 n p_n(n+\sqrt n\,z_1,2n+\sqrt n\,z_2)
 =\frac{e^{-z^\top\Sigma^{-1}z/2}}{4\pi}+O(n^{-1/2}).
$$
For completeness, the characteristic function $\phi$ of $(X-1,X^2-2)$ has $\phi\in L^9$. With $B=\max(|a|,|b|)$, the integral with phase $ax+bx^2$ is $O(B^{-1/4})$ for $B$ large. If $|b|\ge \sqrt B$ remove a neighborhood of radius $|b|^{-1/2}$ of the stationary point and integrate by parts on the rest. Otherwise truncate at $\sqrt B/4$ and the derivative has modulus at least $B/2$. The exponential amplitude has bounded variation. Also $|\phi|<1$ off zero by nonconstant phase. On $|u|\le c\sqrt n$ the Taylor error in $n\log\phi(u/\sqrt n)$ about $-u^\top\Sigma u/2$ is $O(|u|^3/\sqrt n)$. For sufficiently small $c$ the error in the exponential is bounded by $C n^{-1/2}|u|^3 e^{-c'|u|^2}$, by integrating along the line between the two exponents. Outside this ball the integral is exponentially small by the ninth-power bound. Fourier inversion proves the estimate.

Thus the two-coordinate ratio is uniformly bounded, and for $L=N^{1/5}$ the one-coordinate ratio $R_N(x)$ satisfies
$$
 R_N(Ly)=1-\frac{y^4}{8L}+o(L^{-1})
$$
uniformly on compact $y$ intervals. Indeed the last diagonal entry of $\Sigma^{-1}$ is $1/4$, the displacement in the second sum is $2-L^2y^2$, and $L^4/N=L^{-1}$. The rate here suffices without differentiating the density.

## Trial subspace

For smooth $g$ supported in a compact subinterval of $(0,\infty)$ put
$$
 T_i g=L^{-1/2}e^{q_i/2}g(q_i/L).
$$
All estimates below are uniform for $g$ in the unit sphere of any fixed finite-dimensional space of such functions, with common support in $[a,b]$, $a>0$. The mean is $O(\sqrt L e^{-aL/2})$ and different-coordinate products are $O(L e^{-aL})$ by the two-coordinate bound. The same bounds hold for derivatives in the respective occupations. The one-coordinate squared norm is $\int R_N(Ly)g^2\,dy$. Its energy is bounded above by the ambient squared derivative integral. Subtracting one fourth of the squared norm from this last integral gives
$$
\begin{aligned}
&L^{-1}\int R_N(Ly)gg'\,dy+L^{-2}\int R_N(Ly)|g'|^2\,dy\\
&=L^{-2}\int\left(|g'|^2+\tfrac14 y^3 g^2\right)\,dy+o(L^{-2}).
\end{aligned}
$$
Here $\int gg'=0$ and $\int y^4gg'=-2\int y^3g^2$. This is the origin of the cubic potential. The tangential projection of a single derivative has squared factor $1-[1+(q_i-1)^2]/N=1-O(L^{-3})$ on the support. Hence the energy expansion for one coordinate also holds with equality to the displayed order.

Take arbitrary $g_i$ in the chosen $\ell$-dimensional space and center $\sum_i T_i g_i$. Its variance is $\sum_i\int R_N(Ly)g_i^2\,dy$ up to $O(NL e^{-aL})\sum_i\|g_i\|_2^2$ by Cauchy–Schwarz. It is therefore nondegenerate for large $N$. The intrinsic energy is bounded by the sum of ambient squared derivatives, since their coordinate directions are orthogonal before projection. Centering contributes exponentially little to the difference from a quarter of the variance. We have constructed an $\ell N$-dimensional mean-zero subspace with the asserted scaled upper bound replaced by the largest cubic Rayleigh quotient on the chosen space. Setting all $g_i$ equal gives the symmetric claim. Approximate the first $\ell$ half-line eigenfunctions by compactly supported smooth functions in the Dirichlet form norm and then send the approximation error to zero. This is valid since the potential is continuous, nonnegative and tends to infinity. The limits in $N$ are taken first.

The test $g=y\exp(-a y^2/2)$ gives the upper value $3a/2+1/(\sqrt\pi\,a^{3/2})$, minimized at $a=\pi^{-1/5}$. This last function is used only for the half-line problem.

The diagnostic checks the covariance constants and the scaled energy with the Gaussian density approximation. It is not a computation of the true Neumann spectrum.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. Requires SciPy. See the [output](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, checks and writing. Earlier grades do not apply to these results.
