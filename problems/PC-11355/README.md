# A relaxation-weighted molecular virial and two distinct density exponents for a rigid rotor

The density exponent can be measured by differentiating a structural relaxation time along an isochrone. Here is a force-based formula for a specified class of reversible molecular dynamics. An exactly solvable cage illustrates that even **one** inverse-power site force can give strictly different logarithmic density slopes of the high-temperature activation energy and the low-temperature barrier. The separation follows from the symmetry harmonics of the molecule in the cage.

[Fragiadakis and Roland](https://arxiv.org/abs/1904.02026) discuss the molecular enhancement over the atomic power-law value. [Casalini and Ransom](https://arxiv.org/abs/1911.00422) consider pressure dependence. [Jin et al.](https://arxiv.org/abs/2402.08675) predict density scaling for ortho-terphenyl by coarse graining. See also [Lørup](https://arxiv.org/abs/2507.06242) for tests across molecular liquids. My result distinguishes the activation scales **of one observable** in the same model, without introducing a density-dependent fit exponent.

## A formula for the dynamical slope

Let $x=\log\rho$, $y=\log T$ and $\beta=1/T$. Consider an equilibrated molecular liquid on a fixed reduced configuration space. Use reduced centers, fixed orientation coordinates and physical internal coordinates. Take a smooth potential $U_x$ in these coordinates, equilibrium measure $d\pi\propto e^{-\beta U_x}d\mu$ with fixed base measure, and overdamped generator $\mathcal L$ with symmetric Dirichlet form
$$
 {\cal D}(u,v)=\langle \nabla u^T M\nabla v\rangle_\pi
$$
for a positive diffusion matrix $M=M(x,y,\cdot)$ in the chosen time units. For rigor take a finite box with smooth compact connected configuration manifold, uniform ellipticity locally in parameters, smooth coefficients and periodic or reflecting conditions. The formula also applies on a finite reversible jump graph with the Dirichlet-form derivative written directly.

For a fixed nonconstant structural observable $A$ put $f=A-\langle A\rangle$, $V=\langle f^2\rangle$, and solve $-\mathcal L u=f$ with mean-zero gauge. Let $H={\cal D}(u,u)=\langle fu\rangle$. The integrated normalized relaxation time is $\tau=H/V$, by integrating the equilibrium semigroup on the mean-zero subspace. Define
$$
 w=\frac{\nabla u^T M\nabla u-2fu}{H}+\frac{f^2}{V},\qquad
 m_j=\frac{\langle\nabla u^T(\partial_j M)\nabla u\rangle}{H},\quad j=x,y.
$$
Then $\langle w\rangle=0$ and, for nonzero denominator,
$$
 \boxed{\displaystyle \left.\frac{d\log T}{d\log\rho}\right|_{\tau}=
 \frac{\beta\langle w W\rangle-m_x}{\beta\langle w U\rangle+m_y},\qquad
 W=\partial_x U_x.}                                                       \tag{1}
$$
In fact $H$ is the maximum over $v$ of $2\langle fv\rangle-{\cal D}(v,v)$, so differentiating at $u$ holds the maximizing function fixed. This follows directly by completing the square and smooth dependence of the inverse on the quotient by constants, where the form is coercive. The derivative of the centering constant multiplies $\langle u\rangle=0$. With $B=\beta U$, differentiating the probability weight inserts $-\partial_j B+\langle\partial_j B\rangle$. Subtracting the log derivative of $V$ gives $\partial_j\log\tau=\langle w\,\partial_j B\rangle-m_j$, yielding (1).

For a site separation $r=\rho^{-1/3}X+s$ with site offset difference $s$ held fixed in this derivative and site interaction $\phi(r)=g|r|^{-p}$, the contribution to $W$ is
$$
 -\tfrac13(r-s)\cdot\nabla\phi
 =\tfrac p3\phi\left(1-\frac{r\cdot s}{|r|^2}\right).
$$
A purely internal potential in physical coordinates contributes to $U$ but has no explicit $W$ term. It can still modify $w$ through the dynamics. Thus with constant reduced mobility, a rigid multi-site force changes the exponent through the **relaxation-weighted** offset term, and flexible molecules have an additional internal-energy term. In a mixture of several powers the individual contributions add before division. For singular potentials this differentiation needs integrability and domain control; no general singular diffusion theorem is assumed. The example below keeps every site separation positive.

On a connected domain foliated by curves of fixed $E(x)/T$, if the left side of (1) equals $d\log E/dx$ throughout, $\tau$ is constant on each connected such curve by differentiation. Conversely a smooth single-energy collapse with nonzero temperature slope requires this equality. A local slope at one temperature cannot certify a collapse.

## Rigid molecular cage

Use a planar rotor with a site at distance $b>0$ from a fixed center and four surrounding sites at right angles at distance $R=R_0\rho^{-1/3}>b$. The center spacing scales as in three dimensions. Work with unit angular diffusion and the equilibrium potential
$$
 U(\theta)=gR^{-p}\sum_{j=0}^3
 (1+z^2-2z\cos(\theta-j\pi/2))^{-p/2},
 \qquad z=b/R,\qquad p\ge2,\quad g>0.
$$
A symmetric two-ended rotor only doubles $g$. Use $A=\sin(2\theta)$, an orientational relaxation probe that changes sign between consecutive wells. This is an individual hindered rotation in a prescribed cage. The host cannot relax.

Write $a=p/2$, $c_l=(a)_l/l!$ (rising factorial), and
$$
 D_n(z)=\sum_{j\ge0}c_{j+n}c_j z^{n+2j}.
$$
Multiplying the two binomial expansions of one site term and summing the four rotations gives $U=4gR^{-p}(D_0+2\sum_{k\ge1}D_{4k}\cos(4k\theta))$. All series and their derivatives converge locally uniformly for $0<z<1$.

At infinite temperature $u=A/4$, $\tau=1/4$ and $w=2\cos4\theta$. Hence the true high-temperature slope of the log time in $\beta$ is
$$
 E_\infty=\left.\partial_\beta\log\tau\right|_{\beta=0}=8gR^{-p}D_4(z).       \tag{2}
$$
The low-temperature exponential scale is instead
$$
 B=\lim_{\beta\to\infty}\beta^{-1}\log\tau
 =U(0)-U(\pi/4)=16gR^{-p}\sum_{k\ {\rm odd},\ k>0} D_{4k}(z).              \tag{3}
$$

To verify (3), group opposite cage sites. The energy is a positive series in $\cos^{2j}\theta+\sin^{2j}\theta$, strictly decreasing on $(0,\pi/4)$ since terms with $j\ge2$ decrease there. The extrema are therefore at the axes and diagonals. Set $I(\theta)=\int_{\pi/4}^\theta A(s)e^{-\beta U(s)}ds$. It is odd about $\pi/4$, vanishes at the next well by cancellation across $\pi/2$, and changes sign under a quarter-turn. Integrating the Poisson equation gives $u'=-e^{\beta U}I$ with periodic primitive, hence
$$
 \tau=\frac{\int_0^{2\pi} e^{\beta U}I^2\,d\theta}{\int_0^{2\pi} A^2 e^{-\beta U}d\theta}.
$$
The denominator has log rate $-U_{\min}$. The numerator has log rate at most $U_{\max}-2U_{\min}$ by the uniform integral bound. It achieves that rate by taking $\theta$ close to zero from above and retaining a fixed small one-sided interval near $\pi/4$ in $I$, where there is no sign cancellation, then shrinking both intervals. This proves (3).

## Strict ordering and density variation

Let $\gamma_\infty=\partial_x\log E_\infty$ and $\gamma_B=\partial_x\log B$. Each equals $p/3$ plus one third of the mean exponent of $z$ in its positive series, weighted by its terms. Each derivative with respect to $x$ equals one ninth of the corresponding exponent variance. In particular both grow strictly with density and
$$
 \gamma_B>\gamma_\infty>(p+4)/3 .
$$
For the strict comparison, the coefficients of $D_{4+2j}$ at exponents $4+2l$ relative to those of $D_4$ vanish for $l<j$ and then have ratio
$$
 \frac{c_{l+4+j}c_{l-j}}{c_{l+4}c_l}
 =\prod_{i=1}^j \frac{1+(a-1)/(l+4+i)}{1+(a-1)/(l-j+i)}.
$$
It is nondecreasing for $a\ge1$ since $\log(1+(a-1)/x)$ is convex on the positive axis. For $j>0$ the ratio is nonconstant even at $a=1$ because of the initial zeros. Reweighting by an increasing nonconstant ratio strictly increases the mean exponent, by the positive covariance with that exponent. Every higher harmonic in (3) thus increases the slope over (2).

It follows that a single exact $E_\infty/T$ master curve through both regimes is impossible on any open density interval. Otherwise $B/E_\infty$ would be constant by the low-temperature limit. As a geometric control, contracting the rotor itself proportionally to $R$ fixes $z$ and gives exact scaling with exponent $p/3$ at all temperatures.

## Direct finite-temperature check

The following values use $p=12$; the last column uses (1) at $\beta B=4$ at each reference point, differentiating locally at fixed $b$. They come from a periodic Poisson solve and were compared to direct density and temperature differences. The middle two columns are derivatives of energy scales.

| $b/R$ | $\gamma_\infty$ | $\gamma_B$ | Local isochrone slope |
|---:|---:|---:|---:|
|0.1|5.41401|5.41401|5.41400|
|0.2|5.66453|5.66481|5.66472|
|0.3|6.11365|6.11929|6.11952|
|0.4|6.82211|6.86214|6.86168|
|0.5|7.91111|8.06234|8.04442|

These figures illustrate how a strong apparent collapse could coexist with strict inequivalence of activation scales. Equation (1) requires the relaxation Poisson solution, so it is a prediction from a specified dynamics and may be expensive. Neither the simple rotor nor the choice of angular clock represents an actual organic glass former quantitatively.

## Research record

[PC-11355](https://openrsi.foundation/openrsi-physics/commons/p/PC-011355/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the coefficient sums against the physical barrier and its density derivative, solves the periodic Poisson equation at two mesh sizes and checks the virial prediction against independent finite differences at five aspect ratios.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
