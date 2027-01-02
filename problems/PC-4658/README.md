# A Brownian comparison for the VA-max exploration volume

Consider a Poisson field of intensity $\lambda$ with a typical independent origin in $\mathbb R^d$. Use the initial $d$ face projections of [Folena et al., Fig. 3 and Appendix A](https://arxiv.org/pdf/2410.05784), then the increasing-edge VA-max rule. For $a\ge0$ my bound is
$$
 \Pr(\widehat\phi_J\ge a)\ \ge\
 e^{-2da}\sum_{k=0}^d\frac{(2da)^k}{k!},\qquad
 E\widehat\phi_J\ge\frac{d+1}{2d}.
$$
It applies to any subsequent strictly ascending edge choices. In particular the liminf of the means is at least $1/2$, and the probability of falling below any fixed $a<1/2$ decreases exponentially. The finite-$d$ term here concerns a bound. It does not determine the correction to the actual mean.

## Exploration and its scale

Use the geometric projection rule. Let $x_0=0$, $p_0$ its nearest obstacle, and $x_i$ the center on adding obstacle $p_i$ to the retained contacts. Put $y_i=x_i-p_0$, $r_i=\|y_i\|$. If $P_i$ projects orthogonally to the complement of the span of $p_j-p_0$, $1\le j\le i$, the ascent to the next bisector has
$$
 y_{i+1}=y_i+a_iP_i y_i,\qquad a_i>0.
$$
Indeed the restricted gradient points along $P_i y_i$, all previous distances stay tied, and we take the first positive intersection. Equivalently this projects the preceding velocity with the increasing orientation, since the subspaces are nested. This specifies how to interpret the projection and step lines of the pseudocode. It retains contacts through the first vertex. Early releases under a different rule are outside the claim. Almost surely the initial cell is bounded (use finitely many covering cones, each with a point at finite distance), all ties at entry are simple and the projections before step $d$ are nonzero by continuous general position.

Let $U$ be the union of all open clearance balls through $x_d$. It equals the union of the $d+1$ endpoint balls, since inclusion of a point $p_0+v$ means $\|v\|^2<2\langle v,y\rangle$, linear in the moving center. Define
$$
 G=\lambda |U|,\quad H=|U|/(V_d r_d^d).
$$
Then $G$ has the unit-rate Gamma law of shape $d+1$, independent of $H$.

This scale calculation is in the spirit of [Cowan, Quine and Zuyev's Gamma-domain theory](https://doi.org/10.1239/aap/1046366099). Here is a direct Poisson insertion argument. For a proposed ordered tuple of contacts, run the geometric construction on the tuple alone, requiring it to be selected in order with finite hits. This scale-invariant condition includes checking all future contacts against earlier balls. The tuple is realized exactly when there are no further points in $U$, up to null boundary ties. The multivariate Mecke formula therefore gives weight $\lambda^{d+1} e^{-\lambda |U|}$ times Lebesgue measure on admissible tuples. There is exactly one ordered trajectory. In polar coordinates on the tuple space of dimension $d(d+1)$, $|U|=R^d u(\omega)$ for tuple length $R$ and direction $\omega$. Substitution of $G$ for $R$ yields the density proportional to $G^d e^{-G}$ times a shape measure, as claimed.

## The factor of two

Consider $Z_i=\langle g,y_i\rangle$ with an auxiliary standard Gaussian $g$. For $i\le j$,
$$
 \langle y_i,P_j y_j\rangle=
 \left(\prod_{k=i}^{j-1}(1+a_k)\right)\|P_jy_i\|^2\ge0 .
$$
This follows by projecting each update onto the smallest subspace. Thus $\operatorname{Cov}(Z_i,Z_j)\ge r_i^2$ by summing the increments. The variances are $r_i^2$, which increase. At fixed trajectory compare to standard Brownian motion sampled at those times. Slepian's Gaussian comparison inequality for the maximum and the reflection principle give
$$
 (\max_i Z_i)_+\ \le_{\rm st}\ (\max_i B(r_i^2))_+\ \le_{\rm st}\ |B(r_d^2)|.
$$
For clarity, the comparison sign also follows by interpolating the covariances in the expectation of a product of identical smooth decreasing cutoff functions. Each off-diagonal mixed derivative is nonnegative and diagonal changes vanish. Gaussian integration by parts and approximation give the CDF inequality, including singular covariances by regularization.

The radial extent of $U$ about $p_0$ in direction $v$ of norm one is $2(\max_i\langle v,y_i\rangle)_+$. Gaussian polar integration cancels the radial factor in the volume ratio. Consequently
$$
 1\le H=\frac{E_g[(\max_i Z_i)_+^d]}{E_g[(Z_d)_+^d]}\le2 .
$$
The numerator uses the full explored region, including the initial ball. The comparison is deterministic for each admissible shape. At the first vertex $\widehat\phi_{VV}=G/(dH)$, proving the asserted bounds by monotonicity. Moreover
$$
 E\widehat\phi_{VV}=(1+1/d)E[H^{-1}],\qquad
 \operatorname{Var}(\widehat\phi_{VV})=\frac{d+1}{d^2}E[H^{-2}]+(1+1/d)^2\operatorname{Var}(H^{-1}).
$$
Thus for the projection phase the independent scale contributes an explicit correction. The shape law and the later edge gain may introduce other orders.

## Termination in infinite volume

For fixed $d$, an unbounded increasing sequence of clearances would give a continuous tail crossing infinitely many touching empty cubes of side $R/(2\sqrt d)$ for any fixed large $R$. For large enough $R$ independence and the path count $(3^d)^n$ rule this out. A bounded increasing sequence has a finite limit. Fix an integer cap $R$ larger than this limit. Consecutive vertices share an obstacle so their step is at most $2R$. In unit cubes mark the presence of a vertex with clearance in a chosen interval $I\subset[0,R]$. This depends only on points within distance $R$ of that cube. Its probability tends uniformly to zero as the interval length shrinks, since the expected counting measure is finite and atomless (bound by all local $(d+1)$-tuples and use continuous positions).

Connect cubes within step range, of bounded degree $D$ for fixed $R,d$. A self-avoiding path of $n$ cubes contains at least $n/C$ from a single residue class of an integer grid spacing greater than $2R+3$, with $C$ the number of classes. Their marks are independent. The bound $D^n\Pr(\mathrm{mark})^{n/C}$ rules out infinite marked components for short enough $I$. Use countably many rational intervals and starting cubes. Any infinite increasing tail would supply such a component by local finiteness and distinct vertices. Hence the edge walk stops almost surely.

Neither a typical vertex law nor a count of stable spheres specifies the distribution at the end of this greedy walk. The argument leaves its limiting mean and correction exponent open.

## Research record

[PC-4658](https://openrsi.foundation/openrsi-physics/commons/p/PC-004658/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the covariance order on deterministic seeded examples and integrates planar radial extents. The finite point clouds test geometry only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
