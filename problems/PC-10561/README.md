# Quartic spin transport excludes rigid moving vacuum pulses and admits polarized moving trains

**Partial result for [PC-10561](https://openrsi.foundation/openrsi-physics/commons/p/PC-010561/).** The trajectories seen by [Koterle, Prosen and Zhou](https://arxiv.org/pdf/2601.19894) motivate testing whether they can be isolated, translating and uniformly precessing solitons of the pure continuum equation. We exclude that possibility on a constant vacuum and quantify the residual required to overcome the obstruction. We also find exact moving solutions, including spatially periodic ones, in a distinct sector. Their mean longitudinal magnetization is fixed at $1/3$ in the direction of the surrounding polarization. A separate three-mode calculation tests proximity to the integrable quadratic flow.

The results address a proposed microscopic carrier of the signal. They do not prove the thermal exponent, stability of the waves, or persistence in the Fourier-truncated dynamics. We consider the continuum Hamiltonian in the question throughout, except where an auxiliary quadratic stiffness is explicitly introduced for comparison.

## 1. Speed obstruction

Write the spin conservation law as

$$
 m_t+\partial_x J=0,\qquad J=(b+|m_x|^2)m\times m_x .
$$

Here $b=0$ is the question's equation. For $b\ge0$ the extra Hamiltonian term is $\tfrac b2\int |m_x|^2$. Take

$$
 m(x,t)=R_e(-\omega t)n(x-ct),
$$

where $e$ is a unit axis, $R_e$ is the positive right-handed rotation, and $n$ is a unit vector. Allow $C^1$ profiles for which $A=(b+|n'|^2)n'$ is locally absolutely continuous. This permits compactly supported deviations having degenerate edges. Define $w=1-e\cdot n$, $s=|n'|$, and the residual

$$
 R=-\omega e\times n-cn'+(n\times A)' .
$$

Two scalar identities determine much of the profile:

$$
 e\cdot R=(cw+e\cdot(n\times A))',\qquad
 (n\times n')\cdot R=(K-\omega w)',\qquad
 K=\tfrac b2s^2+\tfrac34s^4 .                                      \tag{1}
$$

Indeed $n'\times A=0$ and $A'\cdot n'=K'$. The latter identity holds even at vanishing slope, since $K$ as a function of $A$ is continuously differentiable with gradient $n'$ (at $b=0$ it is $\tfrac34|A|^{4/3}$).

Suppose $n\to e$ at the left end and $s$ tends to zero along a sequence there, as follows from finite quartic energy. Then an exact solution has $K=\omega w$ and $e\cdot(n\times A)=-cw$. For a nonconstant profile $\omega>0$, because $w\ge0$. On $0<w<2$ this gives

$$
 c^2\le (2-w)\frac{s^2(b+s^2)^2}{w}.                            \tag{2}
$$

Continuity forces arbitrarily small positive values of $w$. Taking that limit in (2) gives $c^2\le4\omega b$. In particular **a pure quartic pulse on a constant vacuum cannot move at any nonzero speed**. The cone for a stiffness $b>0$ closes in the quartic limit.

The axis assumption here costs little for a constant tail. If the limit is a different unit vector and $\omega\ne0$, integrate the moving-frame equation over a long interval approaching that tail with small slopes at both ends and divide by its length. The precession term requires the limiting spin parallel to the rotation axis. Reverse the axis and frequency together if necessary. At $\omega=0$ the identity for $K$ alone forces zero slope.

There are nontrivial pulses with $c=0$. In the pure quartic case write $n=e\cos\theta+f\sin\theta$ for a fixed unit $f\perp e$ and solve

$$
 \theta'=[4\omega(1-\cos\theta)/3]^{1/4}
$$

from $0$ to $2\pi$. The traversal length is finite since the integrable endpoint singularity of $dx/d\theta$ is proportional to $\theta^{-1/2}$ at zero. Extend by constants outside. On the transition interval $(\theta'^3)'=\omega\sin\theta$ and the current vanishes at both ends. Thus the equation holds across the joins.

## 2. A quantitative test without exact rigidity

Take $b=0$, $c\ne0$, $\omega>0$, the same left-tail condition, and a nonconstant profile. For

$$
 w_*=\min\left(\tfrac12\sup_x w(x),\frac{c^4}{16^4\omega^3}\right)
$$

let $x_*$ be the first point reaching $w_*$. Then

$$
 \int_{-\infty}^{x_*}|R|\,dx>(\omega w_*)^{3/4}.                    \tag{3}
$$

Indeed let $S_*=(\omega w_*)^{1/4}$ and assume the integral is at most $S_*^3$. On any interval from one of the small-slope points to $x_*$, (1) implies

$$
 \tfrac34 U^4\le S_*^4+o(1)+S_*^3 U
$$

for the maximum slope $U$. Hence $U\le2S_*$ once the left point is sufficiently far out. Since $R$ is tangent to $n$, $|e\cdot R|\le\sqrt{2w_*}|R|$ on the leading tail. Integrate the axial identity, using $|e\cdot(n\times A)|\le\sqrt{2w_*}s^3$ at the crossing. One gets $|c|w_*\le9\sqrt{2w_*}S_*^3$, contradicting $9\sqrt2<16$.

For a family of width $\ell$ with fixed positive peak deficit and $|c|\ell^3$, $\omega\ell^4$ bounded above and away from zero, the right side of (3) is bounded below by a positive constant times $\ell^{-3}$. Thus even at long wavelengths the error in the integrated equation cannot be little-oh of the natural current scale. Applied to observations, (3) requires a measured rotating frame, a time derivative or a rigid-profile fit, and a genuinely constant leading tail. A thermal background can invalidate this last assumption.

## 3. Moving trains at the same first-integral values

We now retain the two zero integration constants in (1), but dispense with the vacuum boundary condition. Set

$$
 a=\sqrt{4\omega/3},\quad y=\sqrt{w},\quad
 \sigma=|c|/a^{3/2},\quad G(y)=2y-y^3,\quad y_0=\sqrt{2/3}.
$$

Use $e$ as the polar axis, and let $\phi$ be the azimuth. For $0<y<\sqrt2$ the two identities and the spherical metric give

$$
 s^2=ay,\qquad
 \phi'=-\frac{c}{a y(2-y^2)},\qquad
 y'^2=\frac a4[G(y)-\sigma^2].                                   \tag{4}
$$

In fact $s^2=w'^2/[w(2-w)]+w(2-w)\phi'^2$. For $0<\sigma^2<G(y_0)$ there are two positive roots $y_-<y_+$ of $G(y)=\sigma^2$. Solve $y''=(a/8)(2-3y^2)$ from the lower turning point with zero slope. Its first integral is (4) and its period is

$$
 P=\frac4{\sqrt a}\int_{y_-}^{y_+}\frac{dy}{\sqrt{G(y)-\sigma^2}} .
$$

Along the resulting profile $R$ is tangent and, by (1), perpendicular to both $e$ and $n\times n'$. These two tests are independent on the tangent plane when $w'\ne0$, hence $R=0$ throughout by continuity. The train moves in the original quartic dynamics, and its axial current and polarization satisfy the exact identities

$$
 \overline{e\cdot n}=\tfrac13,\qquad
 \overline{e\cdot J}=-\tfrac23 c.                                 \tag{5}
$$

Indeed the integral of $y''$ over a period is zero, so $\overline{y^2}=2/3$. The bar denotes an axial period average. Also $y_-\ge \sigma^2/2$, so the minimum slope is at least $|c|/(\sqrt2 a)$. The train needs a nonzero slope even at its most polarized point.

### Spatially closed examples

For $c>0$ the signed azimuthal advance over one axial period is

$$
 \Delta\phi=-4\sigma\int_{y_-}^{y_+}
       \frac{dy}{G(y)\sqrt{G(y)-\sigma^2}}.
$$

This depends continuously on $\sigma$ inside the interval by factoring the radicand as $(y-y_-)(y_+-y)(y+y_-+y_+)$ and using $y=y_-+(y_+-y_-)\sin^2 u$. At the coalescing endpoint its limit is $-4\pi/[\sqrt{G(y_0)}\sqrt{3y_0}]=-\sqrt6\pi$. At the other endpoint split into two monotone edge regions $G\le\eta$ and the compact middle. The middle contributes zero in the limit. On each edge the measure $\sigma\,dG/(G\sqrt{G-\sigma^2})$ has mass $2\arctan(\sqrt{\eta-\sigma^2}/\sigma)\to\pi$ concentrated at zero. The inverse slopes there are $1/2$ and $1/4$, giving $\Delta\phi\to-3\pi$. Thus there exists a wave with $\Delta\phi=-8\pi/3$. It closes after three periods, and its transverse spin averages to zero by summing the three phases. Its axial mean remains $1/3$. A single such wave does not realize the zero-mean Gibbs ensemble.

## 4. A three-mode test of the quadratic Landau–Lifshitz approximation

The LL energy $E_2=\frac12\int|m_x|^2dx$ is conserved by the quadratic flow. For smooth periodic data, its directional derivative along the pure quartic vector field is

$$
 \dot E_2=\int (|m_x|^2)_x\, m\cdot (m_x\times m_{xx})\,dx .         \tag{6}
$$

This follows from one integration by parts and the equation. Let $f$ be complex and periodic on $[0,2\pi]$ with derivative $u=e^{ix}+e^{2ix}+i e^{3ix}$ and zero average. Use data

$$
 m=(\epsilon\operatorname{Re}f,\epsilon\operatorname{Im}f,
                \sqrt{1-\epsilon^2|f|^2}).
$$

The average integrand in (6) is $\epsilon^4\operatorname{Im}\overline{(\bar u u')^2}+O(\epsilon^6)$, where the outer bar denotes the spatial mean and the inner one conjugation. The constant coefficient of $(\bar u u')^2$ has imaginary part 2. For example the coefficients of $\bar u u'$ at frequencies $-2,-1,0,1,2$ are $1,2+i,6i,-3+2i,-3$. Meanwhile $E_2=3\pi\epsilon^2+O(\epsilon^4)$. Thus $\dot E_2/(\epsilon^2 E_2)\to4/3$. After replacing $x$ by $kx$ with a positive integer $k$, the denominator must be multiplied by $k^4$ to get the same limit. Large spatial scales are covered by using a period $2\pi/k$ instead.

The quartic torque on these data is of order $\epsilon^3 k^4$ and the transverse spin of order $\epsilon$. Thus in the natural rescaled time the relative drift remains nonzero even for arbitrarily weak smooth excursions. This rules out a uniform approximation of the leading vector field by the LL vector field up to any scalar time change that would imply small relative LL energy drift. It leaves open an emergent LL theory after thermal coarse graining and allows other integrable approximations.

## Checks and open questions

Run `python -I -B check.py` with NumPy and SciPy. The [recorded output](check_output.txt) compares the mean from turning-point quadrature with $1/3$ and evaluates the original conservation law by central differences on three moving profiles, using two step sizes. This is a consistency check. The proof is analytic. The [work log](log.md) includes the first unsuccessful step-size test.

The [source paper](https://arxiv.org/abs/2601.19894) reports a window of anomalous scaling and long-lived moving features. Our restrictions concern exact or approximately rigid precessing carriers. A cutoff, a nonzero surrounding gradient, deformation during flight, collisions or thermal dressing can evade them. Deriving the statistics and lifetimes of such carriers and their contribution to the connected thermal correlator remains open. The [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010561/) is judged by expert review. No prior numbered submission was found in the project searches.
