# A positive level gain in a shrinking slab for the monochromatic wave

Let $d\ge3$. Use the unit-frequency normalization of [PC-4151](https://openrsi.foundation/openrsi-physics/commons/p/PC-004151/). Write $x\in\mathbb R^2$ and let $z$ be a third coordinate, fixing any others to zero. Denote a planar restriction of the wave by $p$. In dimension three its covariance is $\sin |x|/|x|$, **not** the Bessel covariance of the intrinsic two-dimensional wave.

## Two results

**Uniform lifting.** For each fixed $m>0$ there are constants $b,c>0$ such that for every sufficiently large $R$, with $r=b/\sqrt{\log R}$, we can couple a planar restriction $p$ and a full wave $f$, each with the correct law, so that except for probability at most $R^{-m}$,
$$
 f(x,z_r(x))\ \ge\ g_r(x)\ \ge\ p(x)+c r
 \qquad(x\in[-4R,4R]^2). \tag{1}
$$
Here $z_r$ is a **continuous** function taking values in $[0,r]$, and $g_r$ is a fixed local function of $f$ given below. Both are defined on the whole plane. The first inequality always holds. This is a coupling of laws, with no assertion that $p=f(\cdot,0)$ in the coupling.

In particular the probability of a horizontal crossing of a square of side $R$ in the slab of height $r$, at **positive** level $cr$, is at least $1/2-R^{-m}$. The planar zero-level probability is $1/2$ by square symmetry, sign reversal and planar duality. There is almost surely no critical zero in the interior or on an open side, nor a corner zero. For example on a bounded second derivative event a critical zero gives a mesh point at spacing $\delta$ with value $O(\delta^2)$ and all tangential derivatives $O(\delta)$. Joint densities are uniformly bounded on each stratum by the spectral law, so a union bound and then removal of the derivative cutoff suffice.

**Reduction to a shrinking planar window.** Let $P_R(u)$ be the probability of a long-way crossing by $p\ge u$ of a $4R$ by $R$ rectangle. A sufficient condition for $\ell_c>0$ is that along some $R_j\to\infty$,
$$
 P_{R_j}(-\epsilon_j)\longrightarrow 1,\qquad
 \epsilon_j\ge0,\qquad \epsilon_j\sqrt{\log R_j}\longrightarrow0. \tag{2}
$$
In fact it suffices to exceed a fixed probability strictly below one with $\epsilon_j\le cr_j/2$. This is a conditional implication. The fixed-level planar transition in [Muirhead, Rivera, Vanneuville and Köhler-Schindler, Theorems 1.3 and 1.7](https://arxiv.org/pdf/2010.11770) does not by itself give (2). The annulus argument below uses no independence of disjoint restrictions of this analytic wave.

For context see [Duminil-Copin et al., Conjecture 1.10](https://arxiv.org/pdf/2108.08008), [Severo's uniqueness study](https://arxiv.org/abs/2208.04340) and [the study of giant components on spheres](https://arxiv.org/abs/2406.09659). The issue here is the positive level for a sign-changing covariance. The construction couples the *entire* planar field on a box to one graph, so it lifts many connections simultaneously, keeping their intersections.

## A deterministic graph

Put $D(x)=\partial_z f(x,0)$ and $M(x)=\sup_{0\le z\le1}|\partial_{zz}f(x,z)|$. Take a piecewise linear cutoff $\eta$ equal to zero below $1/2$ and one above $1$, and a cutoff $\chi$ equal to one below $1/4$ and zero above $1/2$, both between zero and one. For $0<r\le1$ let
$$
 z_r(x)=r\eta(D(x))\chi(r M(x)),\qquad
 g_r(x)=f(x,0)+z_r(x)/4.
$$
At positive height, $D\ge1/2$ and $r M\le1/2$. Taylor's theorem gives the first inequality of (1). The field $g_r$ is stationary and uniformly Lipschitz in the three inputs consisting of the plane, the normal derivative and the local second derivative profile (sup norm). The remaining problem is to compensate at every location where this lift is zero.

## A supply of planar Gaussian coordinates

The plane and $D$ are independent by reflection. The planar spectral density is proportional to $(1-|k|^2)^{(d-4)/2}$ inside the unit disk, from projection of spherical measure. For $D$ multiply by $(1-|k|^2)/(d-2)$, the conditional second moment of the normal frequency. In particular both densities are positive near zero.

Choose a nonzero real Schwartz function $\phi$ with smooth Fourier transform supported in $|k|<1/4$. Set
$$
 \psi(x)=(L^2-|x|^2)\phi(x)^2
$$
with fixed $L$ so large that $I=\int\psi>0$. This function is nonpositive outside the radius $L$ ball and has Fourier support in $|k|<1/2$. Periodizing gives $\sum_{j\in\mathbb Z^2}\psi(x-j)=I$ by Fourier series. Write $S=\sup_x\sum_j|\psi(x-j)|<\infty$.

For any finite set $\Lambda$ of these sites we may realize the planar field as
$$
 p(x)=p_*(x)+\alpha\sum_{j\in\Lambda}\psi(x-j)X_j
$$
with $X_j$ independent standard normals independent of $p_*$, for fixed $\alpha>0$ independent of the set. Indeed for test weights $q_i$ at points $x_i$, Parseval sums the squared moduli of $\sum_i q_i\psi(x_i-j)$ over all $j$ to
$$
 (2\pi)^{-2}\int_{[-\pi,\pi]^2}
 |\widehat\psi(k)|^2\left|\sum_iq_i e^{ikx_i}\right|^2\,dk.
$$
This is bounded by a constant times the variance of the corresponding planar linear combination. The residual covariance is therefore positive semidefinite. We use all sites in $[-5R,5R]^2$. On the target square the omitted terms are nonpositive for $R>L$, so the retained sum is at least $I$.

## Transferring the gain while preserving the law

Use a common finite mesh in the ball of radius $L$, with covering radius $R^{-2}$ and $O(R^4)$ points. Use its translate at every site. Realize the values of $D$ at these points as $D(y)=d_y\cdot Y$ with $Y$ a standard Gaussian vector independent of $X,p_*$. This uses just the span of these evaluation vectors.

For each $j$ form a smooth mark $B_j(Y)\in[0,1]$ that is zero unless **all** values on the translated mesh exceed 2, and is one if all are at least 3. Use the smooth minimum $-\rho^{-1}\log\sum_i e^{-\rho v_i}$, with $\rho$ large enough to approximate the minimum from below within $1/4$, followed by a smooth nondecreasing cutoff between 2 and $11/4$. Thus $\nabla B_j$ is a combination of the vectors at its mesh with sum of absolute coefficients bounded by a fixed constant. All marks have the same expectation $m_R\ge m_*>0$. To see the uniform lower bound, on one ball project the derivative field onto a normalized spectral coordinate obtained by averaging over a sufficiently small symmetric disk at frequency zero. Its coefficient function is strictly positive on the ball since all cosines there exceed $1/2$. The independent continuous residual is bounded there with positive probability by some deterministic constant. A sufficiently positive coordinate therefore makes the entire field exceed 3.

For the Gaussian Ornstein–Uhlenbeck averaging operator $P_u B(y)=\mathbb E B(e^{-u}y+\sqrt{1-e^{-2u}}\xi)$ set
$$
 v_j(y)=\int_0^\infty e^{-u} P_u(\nabla B_j)(y)\,du.
$$
These vectors are bounded and smooth for each finite mesh. Differentiating the Gaussian formula gives $\partial_u P_u=(\Delta-y\cdot\nabla)P_u$ and $\nabla P_u B=e^{-u}P_u\nabla B$, hence
$$
 y\cdot v_j-\operatorname{div}v_j=B_j-m_R .
$$
Evolve the two finite vectors for time $\tau$ by
$$
 X_j'=m_R-B_j(Y),\qquad Y'=\sum_{j\in\Lambda}X_j v_j(Y). \tag{3}
$$
The vector field has at most linear growth and the flow exists in both directions. Its divergence relative to standard Gaussian density is zero: the $X$ part is $\sum X_j(B_j-m_R)$ and the $Y$ part is its negative. The Jacobian formula along the flow proves exact preservation of the joint product Gaussian law.

Use the original $X$ for $p$. At terminal time use the new $X$ in the same representation with the same $p_*$ for $f(\cdot,0)$ and the new $Y$ for the derivative mesh. These terminal data have the correct joint law. Complete to a full wave by Gaussian conditioning, or equivalently by adding the independent residual after orthogonal projection on those data. This completion ensures the original smooth sample law. We obtain
$$
 f(x,0)-p(x)=\alpha \int_0^\tau\sum_{j\in\Lambda}\psi(x-j)(m_R-B_j(Y(u)))\,du. \tag{4}
$$
The payment on the right only reduces the gain where a positive part of a bump coincides with an active mark. We next show that such a payment can always be covered by the vertical lift with high probability.

## Keeping the marks usable

The covariance of $D(x),D(y)$ is $-\kappa'(|x-y|)/|x-y|$ with a removable singularity at zero. It is $O((1+|x-y|)^{-(d+1)/2})$. More generally the covariance of any two jets of the wave of order at most two at separated points is $O((1+|x-y|)^{-(d-1)/2})$. To see the latter bound integrate the corresponding smooth monomial amplitude on the unit sphere. Away from the two stationary poles one can integrate by parts arbitrarily many times. Near each pole the phase in tangent coordinates has nonsingular Hessian and the stationary phase bound gives the stated power, uniformly in direction by rotations. Applying that estimate to one radial derivative and dividing by the separation gives the former.

At every deterministic time in (3), condition on the current $Y$. For each derivative mesh point $y$ the speed $d_y\cdot Y'$ is centered Gaussian with variance
$$
 \sum_j|d_y\cdot v_j(Y)|^2
 \le C\sum_{j\in\mathbb Z^2}\sup_{|w-j|\le L}|\operatorname{Cov}(D(y),D(w))|^2\le C_* .
$$
Here the gradient coefficient bound survives averaging in $v_j$. The last sum converges already in dimension three. This is a one-time conditioning statement, with no independence between times. Jensen's inequality for the time average of $\exp(\theta|\mathrm{speed}|)$ yields
$$
 \Pr\big\{\int_0^\tau |d_y\cdot Y'(u)|\,du>1/2\big\}
 \le 2\exp[-1/(8C_*\tau^2)].
$$
Take a union bound over $O(R^6)$ sample points. For the terminal full wave, the supremum of $|\nabla_x D|$ on the enlarged plane box and of $M$ on the target box are at most $C_m\sqrt{\log R}$ except with probability at most $R^{-m}/2$. For instance on each unit cube the smooth derivative supremum is bounded by a constant times a finite Sobolev norm using two more derivatives in three variables. The square of this norm has an exponential moment at small positive parameter by Jensen applied to spatial averages of squares of bounded-variance Gaussian derivatives. Union bound over the cubes.

Choose $\tau=\gamma r$ with $\gamma>0$ so small that $\alpha\gamma S\le1/4$. Then choose $b>0$ small enough to make the speed failure probability at most $R^{-m}/2$ and $b C_m\le1/4$. On the good event, if a mark is ever positive, every point of its mesh has terminal derivative at least $3/2$. Interpolation using the terminal gradient bound gives $D(x)\ge1$ throughout its ball. Thus wherever $\psi(x-j)>0$ for any active mark, $z_r(x)=r$. The total possible reduction in (4) is bounded by $\alpha\tau S\le r/4$ and is covered by $z_r/4$. At other points the marks only increase (4). This proves (1) with $c=\alpha\gamma m_* I$.

## From one large scale to percolation

Here are details of the conditional implication to keep separate two distinct uses of scale. Fix $m=2$ in (1). After choosing one large $R$ satisfying the seed estimate, **freeze $r$** in $g=g_r$ at all subsequent scales. The graph used at different crossings is therefore the same graph.

Use sup norm squares $B_L(x)$. Let $p_L(a)$ be the probability of a path in $\{g<a\}$ from the inner to the outer boundary of $B_{2L}(0)\setminus\mathrm{int}\, B_L(0)$. A path exiting through a given face gives a short-direction low crossing of the corresponding $4L$ by $L$ side strip. A long high crossing blocks it by planarity. Hence at $a_0=cr/2$,
$$
 p_R(a_0)\le4[1-P_R(-cr/2)+R^{-2}]. \tag{5}
$$

**Two-box estimate.** For two translated annuli with planar separation at least $L\ge1$, the probability of both low crossings at $a-\delta$ is bounded by
$$
 p_L(a)^2+C L^{-1}\delta^{-2},\qquad \delta>0. \tag{6}
$$
Indeed the bottleneck (infimum over paths of the maximum of $g$ along the path) is 1-Lipschitz in the uniform norm, and a strict low crossing means the bottleneck is strictly below its level. Ramp its indicator linearly from one at $a-\delta$ to zero at $a$. The resulting functions of the Gaussian inputs on each prism are $C/\delta$-Lipschitz in the sup norm, uniformly in $r$. This also holds for finite approximations by multilinear interpolation of the plane, derivative and second derivative separately, since interpolation is a contraction. One may use the bounding rectangular boxes when those are separated, as they will be below, or triangulate the annular prisms. For smooth finite approximations, interpolate cross-covariances from zero to the actual ones, leaving marginal laws unchanged. Differentiating the joint Gaussian expectation of the product gives the sum of cross-covariances times expected products of first partials, by Gaussian integration by parts. The sum of absolute partials on each side is at most $C/\delta$, and every cross-covariance is $O(L^{-1})$ by the jet bound. Integrate the derivative. Mollification, independent Gaussian regularization if singular, and then uniform convergence of the interpolants give (6). This argument uses the smooth ramp, so no assumption about atoms of the bottleneck is needed.

An annular path from radius $10L$ to $20L$ meets both radii $10L$ and $17L$. Round those points to the nearest $L\mathbb Z^2$ sites. The path continues far enough after each point to cross an annulus at scale $L$ about the rounded site. The two bounding squares are separated by at least $2L$. The number of possible ordered pairs is bounded by a fixed $A\ge1$, for example $41^4$. Thus
$$
 p_{10L}(a-\delta)\le A[p_L(a)^2+C L^{-1}\delta^{-2}].
$$
Set $L_n=10^n R$, $\delta_n=a_0\,2^{-n-2}$ and $a_{n+1}=a_n-\delta_n$. The limiting level is $a_0/2>0$. If $p_R(a_0)\le q=1/(4A)$, then for sufficiently large $R$ the error term including $A$ is at most $(q/4)(2/5)^n$, since $R a_0^2\to\infty$. Induction gives $p_{L_n}(a_n)\le q\,2^{-n}$. Condition (2) suffices by (5). It would already suffice to have $P_R(-cr/2)>1-q/8$ at an arbitrarily large scale.

For completeness, summability constructs an infinite path without any local uniqueness assumption. At each scale take the horizontal rectangle $[-10L_n,10L_n]\times[-2L_n,2L_n]$ and its rotation. Except for a summable family of failures both have long crossings in $\{g>a_0/4\}$. Indeed lack of a strict high crossing gives a transverse path with $g<a_0/2$ by planar duality with a strict gap. One elementary proof uses a fine square mesh: color cells good if their minimum exceeds $a_0/4$. A side-connected good crossing suffices, and in its absence a transverse corner-connected chain of bad cells exists by tracing the boundary of the side-accessible cells. Uniform continuity places that whole chain below $a_0/2$ on a sufficiently fine mesh. Such a transverse path starting at a short-width boundary gives a low annulus crossing at scale $L_n$ around one of boundedly many nearby grid sites by the same rounding argument.

To connect consecutive scales one must also cross the wider strip. At level $n$ require a horizontal crossing of $[-100L_n,100L_n]\times[-2L_n,2L_n]$. This costs only another constant times $p_{L_n}(a_n)$ by the same argument. It intersects the vertical crossings at scales $n$ and $n+1$, by restricting the paths to the common rectangles. By summability, all these connections occur eventually almost surely. Their lifts to the continuous graph give an unbounded connected set of $f>a_0/4$. This proves the reduction.

The unresolved step is the shrinking-window planar estimate. The unconditional gain tends to zero, and the single-square probability alone does not certify percolation at any fixed positive level.

## Research record

[PC-4151](https://openrsi.foundation/openrsi-physics/commons/p/PC-004151/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks the three-dimensional normal covariance, the divergence signs with a scalar Gaussian mark, a bandlimited periodization example, compensation constants and annulus recursion. These finite tests do not simulate or certify percolation.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
