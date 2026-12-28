# Fast switching and finite exceptional sets for three blurred frames

**Partial results for [PC-90978](https://openrsi.foundation/openrsi-physics/commons/p/PC-090978/).** Write the rate ray as $sQ$, $s>0$, keeping the stationary law $\pi$ and pairwise distinct diffusivities fixed. Call a speed exceptional if a nonreversible chain passes all tests through displacement degree $4m-6$.

1. For almost every positive off-diagonal rate vector, one fixed degree-six comparison detects the arrow at all sufficiently high speeds. The leading signed signal has order $s^{-5}$.
2. For the family hiding its current in the last two orthogonal polynomial modes in [Zhang and Cui, §9](https://github.com/DelicateNorman/three-frame-arrow/blob/232d3939ef9024d0831ddb52a5735f11fa6f4327/proof.md), the first possible degree $4m-6$ works at all sufficiently high speeds, with signal of order $s^{-2m+1}$. This extends to unequal mode decay rates and a class of oscillating blocks below. In both results there are only finitely many possible exceptions on the **entire** ray.
3. On **every** nonreversible real-spectrum ray, a uniform finite count follows without a genericity hypothesis.

[The proposal #8753](https://github.com/OpenRSI-Foundation/physics-commons/issues/8753) supplies slow-switching sufficiency, hence isolated exceptions on bounded speed ranges. [Qian #9387](https://github.com/OpenRSI-Foundation/physics-commons/issues/9387) eliminates them for three states. I do not exclude all intermediate speeds in higher dimensions.

## A shutter expansion

Let $h(t)=(1-|t-1|)_+$ and $g(t)=h(t-1)$ be the two Brownian weights. Use $w=(h+g/2)^2$. Conditional on the chain, $U+V/2$ has variance $2\int w d_{S_t}\,dt$. Thus the difference between the $2n$-th moments of $U+V/2$ and $V+U/2$, divided by $(2n)!$, is the integral over increasing times of the ordered $n$-point function minus its reversal times the product of the $w$'s. Indeed reflection in the shutter midpoint exchanges $h$ and $g$, and the Gaussian and ordering factorials cancel. This is one linear combination of the permitted tests.

For offsets $z_i$ centered to sum to zero, put $H(u)=\int_\mathbb R\prod_{i=1}^n w(t+uz_i)\,dt$, $n\ge3$. We need the **odd** expansion despite the shutter corners:

$$
 H(u)-H(-u)=\frac{n^2}{6}u^3 I_n\sum_i z_i^3 +o(u^3),\qquad
 I_n=\int w^{n-3}(w')^3
 =\frac{6}{2n-2}>0. \tag{1}
$$

Indeed $h+g/2$ rises with slope one to its peak and then falls with slope $-1/2$ over two units. Substituting its value into the integral gives the factor $8(1-1/4)$ in the numerator. The difference is bounded in absolute value by $C_n |u|^3\max_i|z_i|^3$ for all offsets and scales.

Here is justification at the corners. Twice differentiating and integrating by parts in $t$ gives

$$
 H''(u)=-\sum_{i<j}(z_i-z_j)^2 J_{ij}(u),\qquad
 J_{ij}(u)=\int w'_i w'_j\prod_{k\ne i,j} w_k\,dt ,
$$

where subscripts indicate translations. Mollify first and pass to the limit: the functions converge uniformly and their derivatives in $L^1$ with uniformly bounded sup norms. The displayed right side converges uniformly in $u$. Since $w'$ has bounded variation, $J_{ij}$ is Lipschitz with constant $C_n\max |z_i|$. In its integral shift coordinates so the two differentiated factors are translated by opposite amounts. Their product is even in $u$. Taking the symmetric derivative of the remaining Lipschitz factors by dominated convergence gives

$$
 \lim_{u\downarrow0}\frac{J_{ij}(u)-J_{ij}(-u)}{2u}
 =-\tfrac n2(z_i+z_j)I_n .
$$

Now $H'(0)=0$ and $\sum_{i<j}(z_i-z_j)^2(z_i+z_j)=n\sum_i z_i^3$. Integrating twice gives (1) and its stated bound.

Scale the $n-1$ time gaps by $s$, and call these positive scaled gaps $b$. Write $D_n(b)$ for the forward minus reversed scalar correlation at these gaps with generator $Q$. Define $z(b)$ by accumulating $b$ from zero and subtracting the mean of the resulting $n$ positions. Reversing the gaps leaves the domain unchanged and negates $D_n$. The normalized signal is therefore exactly

$$
 \frac{s^{1-n}}2\int D_n(b)[H(1/s)-H(-1/s)]\,db ,
$$

using $z=z(b)$. Whenever $D_n$ decays exponentially in the sum of gaps, (1) gives a limit after multiplication by $s^{n+2}$:

$$
 \frac{n^2 I_n}{12}\int D_n(b)\sum_i z_i(b)^3\,db . \tag{2}
$$

## Currents hidden to the last possible order

Use the real orthonormal polynomial basis in the diffusivities for $\pi$, degrees $0,\ldots,m-1$, positive leading coefficients. Multiplication by diffusivity is a symmetric tridiagonal $J$ with positive off-diagonals. Suppose $Q$ is zero on constants, diagonal with negative eigenvalues on degrees $1,\ldots,m-3$, and on the last two degrees has block

$$
 M=-aI+B,\quad a>0,\quad \operatorname{tr} B=0,\quad
 B^2=-\omega^2 I,\quad B_{12}\ne B_{21}.
$$

Assume the original generator has strictly positive off-diagonal rates. Allow real eigenvalues including the defective case, or oscillations with $0<\omega\le a$. The skew perturbations of a common decay rate in the proposal meet this last condition: in stationary orthonormal coordinates the skew entries are bounded in absolute value by $a\sqrt{\pi_i\pi_j}$ by positivity in both directions. Their squared sum is below $a^2$, bounding the squared operator norm.

The ordered correlator is the constant-to-constant matrix element of $n$ copies of $J$ interleaved with $e^{b_jQ}$. Transposing the propagators computes reversal. A path can enter and exit the top block only through its lower coordinate, at a cost of $m-2$ insertions each way. With no intervening $J$ inside that block the entry is unchanged by transposition. Thus all comparisons vanish below $n=2m-3$. At equality the only differing paths ascend and descend without detours and have one middle insertion. Write $r,t$ for the two central gaps and $\lambda_j$ for the decay rates of the lower nonconstant modes. Up to a nonzero real constant,

$$
 D_n(b)=\prod_{j=1}^{m-3}e^{-\lambda_j(b_j+b_{n-j})}
 \ e^{-a(r+t)} S(r-t),\qquad S(v)=\sin(\omega v)/\omega . \tag{3}
$$

Use the continuous or hyperbolic version of $S$ at zero or imaginary frequency. Indeed in $(e^{rM}J_{\rm top}e^{tM})_{11}$ the constant and double-$B$ terms are symmetric in the gaps. The single-$B$ difference has factor $(B_{12}-B_{21})(J_{\rm top})_{12}$ times the sine difference. The exterior multipliers are squares of positive Jacobi entries. Exponential decay follows from strict stability on the mean-zero subspace.

To prove nonvanishing of (2), fix the exterior gaps and average also over exchanging the left and right exterior lists, preserving (3). Put the two endpoints of the central triple at $\pm l$, with $l=(r+t)/2$, and its middle at $y=(r-t)/2$. The $n-1$ positions other than the middle are $a_i=\pm(l+h_i)$ with equal numbers of each sign and $h_i\ge0$ fixed by the exterior gaps. Let $A=\sum a_i$, $C=\sum a_i^2$. The symmetrized centered cubic sum is exactly

$$
 -y\left[\frac3n(C-2A^2/n)-\frac{(n-1)(n-2)}{n^2}y^2\right].
$$

This follows by expanding about the mean $(A+y)/n$ and canceling terms odd under $a_i\mapsto-a_i$. Since $A^2\le (n-1)\sum h_i^2/2$ by Cauchy–Schwarz on the side with the larger sum, the bracket is positive for $l>0$ and $|y|\le l$. For real decay modes this already suffices.

For oscillations restrict by symmetry to $r>t$, write $v=r-t$ and $l=t+v/2$, $y=v/2$. The bracket is a polynomial in $v$ with nonnegative coefficients and strictly positive constant for $t>0$. Indeed $A$ is independent of $l$ and the coefficient of $v^2$ is $(n-1)(2n+2)/(4n^2)$. The three possible integrals are proportional to

$$
 \int_0^\infty v^j e^{-av}\sin(\omega v)\,dv
 =j!\operatorname{Im}(a-i\omega)^{-(j+1)},\qquad j=1,2,3 .
$$

They are nonnegative for $\arctan(\omega/a)\le\pi/4$, the first strictly positive. This proves the fast-speed assertion even for the oscillating examples and supplies nonzero tests precisely at the proposed cutoff.

## Generic rays and real spectra

At $n=3$ center the diffusivities. The subtractions cancel from $D_3$ by stationarity. In the stationary inner product the triple is $\langle x,e^{rQ}\operatorname{diag}(x)e^{tQ}x\rangle_\pi$, $x=d-\pi d$. The two exterior vectors are mean zero, giving exponential decay in both gaps. The coefficient (2) is analytic in positive rates: the stationary law is analytic and locally uniform exponential bounds follow by restricting the resolvent to the separated nonzero spectrum. Equivalently one can integrate the cubic using powers of the reduced inverse.

For any fixed distinct diffusivities the coefficient is not identically zero. Partition the states into three nonempty ordered groups, take a symmetric three-state reset generator of unit decay with a small nonzero skew cyclic perturbation, and on jumping to another group choose its new state uniformly. Add independent within-group uniform resets at rate $R$. The stationary weights are equal per group and uniform inside each group. As $R\to\infty$ the triple at positive gaps converges to that for the three distinct group averages: the within-group centered modes decay at least as $e^{-Rt}$ and group constants evolve exactly by the three-state generator. Dominated convergence applies uniformly for $R\ge1$. The three-state limit has nonzero coefficient by (3). The zero set of the analytic coefficient therefore has Lebesgue measure zero. This proves the generic claim.

In both fast-switching results an analytic moment difference is eventually nonzero. It is entire in speed by integration on the fixed compact shutter. Consequently there are only finitely many positive exceptions, including near zero.

Finally take any nonreversible real-spectrum ray. By the slow-switching result of [the proposers, §§10–12](https://github.com/OpenRSI-Foundation/physics-commons/issues/8753) some fixed test of order $2n\le4m-6$ is nonzero as a function of speed. One may take a power of a linear combination by polarization. Multiplying its moment difference by $s^{3n}$ produces an exponential polynomial in $s$ with at most $m^3$ real exponents and coefficient degrees at most $D=3n+(n+3)(m-1)$. Indeed split at the three exposures, scaling local times by $s$. Each insertion contributes a quadratic in the scaled time and $s$ after clearing $s^2$ plus one Jacobian denominator. In an exposure with $j$ insertions there are $j+1$ propagators, including the two end pieces. Their Jordan polynomials cost at most $(j+1)(m-1)$ degrees. Integrating over ordered times adds at most $j$ degrees: expand the gap polynomials and use successive integration of polynomials times exponentials. At each endpoint the exponents are individual eigenvalues times the interval length $s$, since each integration merges adjacent gaps and retains one of their two exponents (also for repeated eigenvalues). Multiplication over the three intervals proves the count. Successively factoring out an exponential and differentiating past its polynomial degree, Rolle's theorem bounds the positive zeros by $m^3(D+1)-1$. This last estimate is deliberately coarse.

The unrestricted higher-state cutoff is open here. The [finite checks](check.py) verify the cubic shutter coefficient by polynomial integration, the centered identity and the oscillatory signs. For context see [observed reversibility in a three-state hidden model](https://arxiv.org/abs/1101.5482) and [camera tracking statistics](https://doi.org/10.1103/PhysRevE.82.011917).
