# Spanning probability and stress loss can separate under a quenched displacement constraint

I give a solvable fracture model for the comparison in PC-1871. It treats the input displacement as a projection constraint, motivated by [Morse et al.](https://arxiv.org/pdf/2009.07706) and [Ghaznavi et al., Appendix A](https://arxiv.org/html/2512.03252v1). The latter study reports a distinction between patches and system-spanning bands and asks about the intermediate regime of input coherence. See also the [review](https://arxiv.org/pdf/2401.09385) and the different protocol of [active doping under external shear](https://arxiv.org/abs/2508.06260).

My [earlier study on PC-2537](https://github.com/fykuang02/open-problem/blob/86c5f6eab199c52ccd453f0557db70bbe540c501/problems/PC-2537/README.md) considered a spatially constant slip on a full winding line triggered by a resolved-traction threshold. Here a whole line must **compete with every shorter segment**, with a variable slip profile and a Griffith energy cost. Only two orthogonal families of straight lines are retained. The different failure rule changes even the qualitative limiting probability.

## Outcomes and physical scope

Write $h=\xi/L$. Here isotropic input means a scalar covariance matrix in the component indices and radial spectral weights on the reciprocal lattice. The square torus has only discrete rotation symmetry. For this Gaussian input the model below gives the following results.

1. The chance $p(h)$ that the first energy-favorable fault spans the sample lies strictly between zero and one for every $h>0$. It is continuous and has a limit $0<p(0)<1$ as $h\downarrow0$. I specify this limit by a Gaussian variational law. There is no sharp onset at a positive ratio. Under ordinary boundary shear a full line always wins.
2. At fixed $\xi$ and large $L$ the largest fractional stress drop accessible by one fault from the intact state is of order $1/\log(L/\xi)$, **including** optimization over its position, length and slip. I give a limiting random coefficient. The actual drop at first activation in modulus-scaled stress is of order $[L\log(L/\xi)]^{-1/2}$ for fixed fracture energy per length. At fixed $h>0$ these orders become one and $L^{-1/2}$.
3. With identical scalar displacement covariance, changing the polarization of individual Fourier modes can make the spanning probability arbitrarily close to either zero or one at any fixed $h$.

This is a conditional result about the consequences of loading and **global** energetic failure. Its early activation and long favorable segments need not describe a metastable packing with local nucleation barriers. It does not determine the law over a sequence of avalanches or prove a transition statement for the particles.

## Elastic relaxation

Use box units on the unit square torus, with displacements in units of $L$ and unit shear modulus. For symmetric strain $E$ let its energy density be
$$
 \frac12\mathcal C(E,E),\qquad
 \mathcal C(E,E)=2E:E+(\rho^{-1}-2)(\operatorname{tr}E)^2,\qquad \rho=1/4.
$$
On periodic zero-mean displacements $u$ this gives the elastic operator
$H_m=4\pi^2|m|^2(P_T+\rho^{-1}P_L)$ for Fourier index $m\ne0$, the projections transverse and longitudinal to $m$. Set
$$
 \langle c,u\rangle=\gamma,\quad M=\langle c,H^{-1}c\rangle,\quad g=\gamma/\sqrt M.
$$
Use spatial integrals. The intact minimum energy per area is $g^2/2$ and the corresponding stress conjugate to $g$ is $g$. Uniform multiplication of the input $c$ cancels at fixed $g$. This is the elastic modulus scaling used throughout.

A horizontal cut at $y=b$ occupies one circular interval $I$ of length $r\le1$ in $x$. Allow any real tangential jump $q(x)$ supported there. Subtract the plastic strain $S q(x)\delta(y-b)$, with $S_{xy}=S_{yx}=1/2$ and zero diagonal, from the symmetrized gradient. Equivalently smooth the delta, minimize over periodic displacements and take the thin-layer limit. Vertical cuts interchange $x,y$.

The minimum at fixed $q$ is
$$
 U(\gamma,q)=\frac12\langle q,Kq\rangle+
 \frac{(\gamma-\langle \tau_b,q\rangle)^2}{2M},\qquad
 \tau_b(x)=\left[\partial_y(H^{-1}c)_x+\partial_x(H^{-1}c)_y\right](x,b),
 \tag{1}
$$
where the jump stiffness has symbol
$$
 K_0=1,\qquad K_k=4(1-\rho)\sum_{n\in\mathbb Z}
 \frac{k^2 n^2}{(k^2+n^2)^2},\quad k\ne0.
 \tag{2}
$$
Indeed, first project the plastic strain onto compatible strains. For spatial frequency $(k,n)\ne0$ the residual has a prescribed transverse-transverse component of magnitude $|\hat q_k k n|/(k^2+n^2)$ because a compatible mode has zero such component. Minimizing over the other two components gives a squared norm $4(1-\rho)$ times the square of this magnitude. The zero spatial frequency gives the unit cost for the constant jump. The projection of the free displacement minimizer on $c$ equals the plastic strain paired with the stress of $H^{-1}c$, by the elastic normal equations. The remaining constraint then costs the second term in (1). This computation passes to the thin-layer limit by bounded Fourier mollifiers and summability for each finite-energy jump at smooth $c$.

$K_k$ is comparable to $1+|k|$ by splitting the sum at $|k|$ and counting terms with $|k|\le n\le2|k|$ for a lower bound. In fact $K_k\ge1+d$ with some $d>2$ for $k\ne0$: for $|k|\ge3$ use both signs and the lower bound $4/25$ in this range, and for $|k|=1,2$ use $1\le|n|\le4$. Hence the jump space is the periodic Sobolev space $H^{1/2}$. Define
$$
 D_I=\sup_{q\ne0,\ q=0\ \mathrm{off}\ I}
 \frac{\langle\tau_b,q\rangle^2}{\langle q,Kq\rangle},
 \qquad D_b=\langle\tau_b,K^{-1}\tau_b\rangle
$$
with the orientation implicit. $D_I$ is the squared energy norm of the orthogonal projection of $K^{-1}\tau_b$ onto the closed supported subspace. In particular $D_I\le D_b$.

Minimizing (1) gives energy $\gamma^2/[2(M+D_I)]$. Thus the largest available fractional drop is $D_{\max}/(M+D_{\max})$ where $D_{\max}=\max_b D_b$ over both orientations. To select the actual first cut, charge $\Gamma>0$ per unit physical length, hence $\Gamma r/L$ per area. Increase $g$ until a cut pays for itself. The winning score and threshold are
$$
 F_I=\frac{D_I}{r(1+D_I/M)},\qquad
 g_c^2=\frac{2\Gamma M}{L\max_I F_I}.
 \tag{3}
$$
The corresponding stress drop is $g_c D_I/(M+D_I)$ for a winner. This protocol allows both signs of slip and imposes no further resistance after failure.

By comparison, with prescribed uniform affine boundary shear $g$, the energy before paying the cost is $g^2/2-g\int q+\langle q,Kq\rangle/2$. Since
$$
 \langle q,Kq\rangle\ \ge\ [1+d(1-r)]\|q\|_2^2
 \tag{4}
$$
by Cauchy–Schwarz on the constant mode, only a full line attains the largest energy release per length. Its uniform slip unloads all the stress at $g_c=\sqrt{2\Gamma/L}$.

## Gaussian drive and the limit functional

For one representative of each pair $\pm m$, let the real cosine and sine coefficients in the orthonormal basis be independent centered Gaussian vectors of covariance
$\frac12\exp(-h^2|m|^2)\mathrm{Id}$. Omit translations. This fixes the convention for the correlation parameter and gives a periodic Gaussian covariance up to subtraction of a constant. Use the same underlying Gaussians for all $h$. Then
$$
 M/\log(1/h)\longrightarrow C=(1+\rho)/(4\pi)\quad\text{almost surely as }h\downarrow0.
$$
Indeed its mean is $(1+\rho)/(8\pi^2)$ times the full lattice sum of $\exp(-h^2|m|^2)/|m|^2$, with sum $2\pi\log(1/h)+O(1)$ by integral comparison. The centered series without smoothing converges almost surely in radial order by independent variances summable as $|m|^{-4}$. Summation by parts gives the same centered limit with the Gaussian cutoff.

At $h=0$ use the unsmoothed shear traction from (1) in the sense described next, and **set $1/M=0$** in $F_I$. We prove that this gives the limiting optimization, including the discrete question of spanning.

### Control on all lines at once

For each orientation use the line mean $\tau_0(b)$, the zero-mean primitive $A(x,b)$ of $\tau_b-\tau_0(b)$ along the line, and the full slip $Q(x,b)=(K^{-1}\tau_b)(x)$. At $h=0$ the traction Fourier variance at $(k,n)$ is bounded by $C_1/(k^2+n^2)$ from (1). Thus $A,Q$ have coefficient variances bounded by
$$
 \frac{C_2}{(1+k^2)(k^2+n^2)}.
$$
The following statements hold almost surely. Both functions are continuous, and uniformly Hölder in $x$ with any fixed exponent $\alpha<1$. The line means are continuous in $b$. These quantities for $h>0$ converge in the same norms as $h\downarrow0$. To verify this, sum the variance bounds with the factors $\min(4,C_3 k^2 z^2)$ or $\min(4,C_3 n^2 z^2)$ for increments of size $z$. This gives $O(z^2\log(2/|z|))$ in $x$ and $O(|z|)$ in $b$. The latter uses $\sum_{n\ne0}\min(1,n^2z^2)/n^2=O(|z|)$. The mean has the latter bound as well. On grids of mesh $2^{-j}$ in $x$, $2^{-2j}$ in $b$, Gaussian tails summed over $O(2^{3j})$ edges eventually bound all edge differences by $2^{-j\alpha'}$ for any $\alpha<\alpha'<1$. Telescoping gives uniform continuity and the asserted stronger longitudinal exponent. Gaussian convolution now gives convergence in the weaker exponent by interpolation. The same argument gives convergence of finite Fourier truncations in probability in these norms, using the uniform tail estimates on fine grids and pointwise convergence on each coarse grid.

Fix $1/2<\alpha<1$. These controls make $\tau_b$ continuous in $b$ in $H^{-1/2}$ by the fractional difference norm for its primitive. For $r<1/4$ one has uniformly
$$
 D_I\le C_4 r^{2\alpha}. \tag{5}
$$
Here and below random norm bounds are allowed. To see (5), subtract a constant from a local primitive of the whole traction, then multiply by a smooth cutoff equal to one on a neighborhood of $I$ and supported in a concentric interval of length $3r$. After rescaling the interval to unit length the resulting function has $C^\alpha$ norm $O(r^\alpha)$. Its $H^{1/2}$ norm is $O(r^\alpha)$ by scale invariance of the difference seminorm and integrability of $|x-y|^{2\alpha-2}$. Its derivative acts on jumps supported in $I$ as the original traction. This proves (5) by duality. Thus very short intervals have vanishing scores even after arbitrary optimization over their positions.

For each fixed interval the score varies continuously with the traction, uniformly over $r$ bounded below, because $\sqrt{D_I}$ is a projected norm. Existence of a maximizing interval follows also without assuming continuous dependence on interval length. Take maximizing jumps of unit energy and pass to a weak limit along a convergent subsequence of line and interval parameters, discarding lengths tending to zero by (5). The limit is supported in the limiting closed interval and has norm at most one. Pairings converge by strong convergence of tractions. For a positive optimum the limit must attain it. The same compactness and testing against a fixed maximizer give convergence of the maxima as $h$ varies, and every limit of winners is a winner.

### When a full line really wins

Two estimates distinguish full lines from segments with a very short missing gap of length $\epsilon$.

* If $Q$ vanishes somewhere on a full line, delete a gap around that point. The loss in $D$ is at most $O(\epsilon^{2\alpha})$ by multiplying $Q$ by a cutoff to zero on the gap. The removed part has $H^{1/2}$ norm $O(\epsilon^\alpha)$ by the same rescaling as in (5), and loss is squared projection distance. The saving in length therefore strictly improves any positive full-line score there for sufficiently small gaps.
* If $|Q|$ is bounded below by $a_0>0$ everywhere on the line, deleting any gap costs at least $c a_0^2/\log(2/\epsilon)$ in $D$. The difference from a supported jump has mean of magnitude at least $a_0$ on the gap. This averaging functional has squared dual norm at most $C_5\log(2/\epsilon)$ by summing $\min(1,(k\epsilon)^{-2})/(1+|k|)$ including the constant separately. This loss outweighs the length saving at small $\epsilon$, uniformly under small perturbations preserving the lower bound. Indeed $D\mapsto D/(1+D/M)$ has derivative bounded below for bounded $D$ and $1/M$.

At positive $h$ a tie between a proper segment and the best full line has probability zero. Condition on the entire traction. At every nonzero spatial mode it observes only one nonzero linear functional of the two polarizations. $M$ still has a non-atomic conditional distribution by the remaining Gaussian coordinate and positive elastic compliance. If $D_f=\max_b D_b$, a full line is optimal precisely if
$$
 M(rD_f-D_I)\ge(1-r)D_I D_f
$$
for every proper segment. For positive $D_I$ with $rD_f\le D_I$ full optimality is impossible. Otherwise a tie at the optimum can only occur when $M$ equals the conditional supremum of the required lower bounds.

At zero $h$ the supremum of $\sqrt{D_I/r}$ is almost surely attained on a unique line and with a unique length. Indeed this is a supremum of linear functions of the Gaussian inputs indexed by unit energy jumps divided by $\sqrt r$, with either sign. Vary one scalar Gaussian coordinate at a time. The supremum is finite and convex along each such line and hence differentiable almost surely, conditionally on all other coordinates. All maximizers must give the same derivative for each of the countably many coordinates. The traction multiplier is nonzero at every nonconstant mode, so their signed line measures $q(x)\,dx/\sqrt r$ have identical Fourier coefficients except possibly the constant. Their difference is singular with respect to area and hence cannot be a nonzero constant density. Thus they are the same measure. Distinct lines cannot carry an identical nonzero such measure, even at intersections, and the unit energy normalization determines $r$.

Consequently the spanning indicator is almost surely stable at each fixed $h\ge0$ under the coupling. If no full line wins, compactness rules out approaching full winners. If a full line wins, all limiting winners are full, and have no zero of $Q$ by the first gap estimate. The second estimate prevents any sequence of near-full proper winners. Dominated convergence proves continuity of $p(h)$, including at zero.

### Strict probabilities and alignment

Consider first a pure transverse drive producing $\tau=\cos(2\pi y)$. Then the best full line has $D_f=1$, and the positive-$h$ compliance for this deterministic drive is $M=1/2$. Every proper segment obeys $D_I\le r/[1+d(1-r)]$ by (4). Since $d>2$ this gives strict full optimality at either $M=1/2$ or $1/M=0$. Every maximizing line has $|Q|=1$. Therefore this outcome persists on a neighborhood by the same gap argument. In contrast, for $\tau=\cos(2\pi(x+y))$ all full lines have a zero of $Q$, hence a proper segment strictly wins and continues to win on a neighborhood. The multiplier in (1) permits this mode even for diagonal wavevectors because $\rho>0$. Both neighborhoods have positive probability by finite-dimensional Gaussian support and the independent small tails proved above, also controlling $M$ when $h>0$. This proves the strict bounds on $p$.

More strongly, keep the spectral trace in each mode unchanged. In every mode except one pair $\pm m$ put the polarization in the null direction of the shear multiplier, using independent Gaussian coefficients as before. For the exception take either the transverse $(0,1)$ drive just used or a shear-visible $(1,1)$ mode. The extra silent modes can only increase $M$ over that of the visible mode, preserving the full-line inequalities for the former. The latter always has zeros. Random phase and overall amplitude do not change either conclusion. Mixing these covariance tensors with an arbitrarily small positive isotropic fraction gives nonsingular examples with probabilities approaching one and zero by the stability arguments. The scalar covariance alone cannot predict the outcome.

## Stress scales

At fixed $h>0$ the dimensionless law in (1)–(3) is independent of $L$. At fixed physical $\xi$ couple the drives as above and denote the limiting winner by $(r_*,D_*)$, the best full response by $D_{\max,0}$. Almost surely
$$
 \log(L/\xi)\frac{D_{\max}}{M+D_{\max}}\ \to\ \frac{D_{\max,0}} C,\qquad
 \frac{L C\log(L/\xi)}{2\Gamma}(\Delta\sigma_{\rm first})^2\ \to\ r_*D_*.
$$
The latter uses convergence of the winning length and score and $\Delta\sigma_{\rm first}=g_cD_I/(M+D_I)$. Both limits are finite and positive. Thus this failure mechanism can give nonvanishing spanning probability even while every available fractional stress loss from the intact configuration goes to zero. It also predicts a first-event strain tending to zero, an experimental or simulation test of the premise of unrestricted global energetic activation.

## Research record

[PC-1871](https://openrsi.foundation/openrsi-physics/commons/p/PC-001871/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The script compares Fourier projection and the residual formula, checks the stiffness sum against a hyperbolic-function evaluation with a tail bound, tests three shorter segments numerically and checks the constraint relaxation in energy coordinates.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
