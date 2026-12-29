# A fold forces a t⁻² lower bound on mean excess energy for jammed harmonic tracers at fixed dimension

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-3557](https://openrsi.foundation/openrsi-physics/commons/p/PC-003557/) · Partial result

For harmonic descent of a typical point in a Poisson Lorentz gas in any fixed d≥2, a positive-measure family of jammed trajectories gives a lower bound c t⁻² on the mean excess energy. It also contributes at least cₚ t⁻² to the integrated p-th speed moment on [t,2t] for every fixed p>0. The joint scaling of mean speed and energy in the question would require ψ≤3/2.

## A local event with a delayed release

Take unit contact radius and unit mobility, with
$U(x)=\frac12\sum_p (1-|x-p|)_+^2$, $\dot x=-\nabla U$. Start at a deterministic origin independent of a homogeneous Poisson field of any finite positive intensity. A shift of the entire cage below places the start on its entrance side. Only trajectories lying strictly away from obstacle centers are used in the lower bound. For the full average one may take the nonnegative dissipation on all other descents. The energy limit exists for any descent since energy decreases and is bounded below.

Fix a unit direction $e$ and regular simplex normals $n_0=e,n_1,\ldots,n_d$ with $n_i\cdot e=-1/d$ for $i>0$. Put obstacles at $-r n_i$. Add pairs at $\pm R e_j$ for an orthonormal transverse basis. Write $b=R^{-1}-1=1/(8d^2)$ and choose

$$
r=\frac{1-1/d}{1-2(d-1)b/(d+1)}<1.
$$

At zero the force vanishes. The Hessian of one overlap with unit outward normal $n$ and radius $\rho$ is $I-(I-nn^T)/\rho$. The simplex therefore contributes $(d+1)(1-(1-1/d)/r)I=2(d-1)bI$. The pairs cancel the axial curvature and leave total transverse curvature $2+2b$. With $z=x\cdot e$ the axial third derivative is
$3\sum_i (n_i\cdot e)(1-(n_i\cdot e)^2)/r^2=-3(1-d^{-2})/r^2$.
The pairs contribute zero. Shifting the axial obstacle from $-re$ to $(-r+\mu)e$ adds $\mu$ to the axial force at zero. Thus a whole open set of geometries, with just one scalar tuned, has a fold. This last point is important because a single symmetric cage has probability zero.

Specifically, let all remaining coordinates of the obstacles vary as parameters $\eta$. Solve the transverse force equation for the transverse position locally. The remaining scalar force and its $z$ derivative have invertible joint Jacobian in the axial obstacle displacement and $z$ at the fold. Hence each nearby $\eta$ has its own smooth fold location and critical displacement. Measure $\mu$ from that displacement. Translate and orthogonally rotate at each fold into its null and stable eigenspaces. The positive coefficients below vary continuously with $\eta$.

## Passage estimate without assuming the orbit follows equilibrium exactly

Write the zero-transverse-force graph as $y=h(z,\mu)$ and put $w=y-h$. On the graph the axial force is
$g=a\mu+c z^2+O(|z|^3+\mu|z|+\mu^2)$ with $a,c>0$, since $h_z(0,0)=0$ and the mixed Hessian vanishes. Uniformly near the fold,

$$
\dot z=g+O((|z|+\mu+|w|)|w|),\qquad
\dot w=-H w-h_z\dot z,\quad H\ge\lambda I,\quad |h_z|\le C(|z|+\mu).
$$

Here $H$ is the averaged transverse Hessian on the segment to the graph. For sufficiently small fixed $\delta$ the tube $|w|\le\mu+z^2$ is forward invariant while $|z|\le2\delta$, $\mu>0$ small. On its side the outward derivative of $|w|$ is at most $(-\lambda+O(\delta))(\mu+z^2)$ whereas the absolute derivative of its radius is $O(\delta)(\mu+z^2)$. Inside, $\dot z$ is bounded above and below by fixed positive multiples of $\mu+z^2$.

Start in the interior at $z$ near $-\delta$, which is possible on an open parameter set by centering the unperturbed cage at $\delta e$ relative to the tracer. The unperturbed transverse force along the axis vanishes by the simplex sum and the opposite pairs. For arrival at $+\delta/2$,

$$
\sqrt{\mu}\, T\longrightarrow \pi/\sqrt{ac}.
$$

Indeed rescale $z=\sqrt{\mu}\,u$ in the time integral. On compact $u$ sets the scaled velocity tends to $a+cu^2$ by the tube estimate and the integrand is dominated by $C/(1+u^2)$. This works uniformly on a sufficiently small closed parameter box. The segment from $\delta/2$ to $3\delta/4$ takes bounded time and the speed there is bounded below by a positive constant.

## A jammed exit and its probability

Add one initially inactive obstacle at $(1+\delta)e$ in the original cage frame. In the symmetric case after $z=\delta$ it adds axial force $-(z-\delta)$. All old contacts remain active for sufficiently small $\delta$ at fixed $d$. At $\mu=0$ the total force crosses zero strictly between $\delta$ and $2\delta$ with negative derivative, and the transverse directions remain strictly stable. This gives a positive-energy strict minimum. On the axis, from $+\delta/2$ the trajectory enters its local attracting neighborhood in finite time, crossing the new contact transversely. This property persists for nearby parameters and starting data at the exit section, by continuity of the locally Lipschitz flow and positive definiteness at the minimum.

For clarity, exit points are uniformly close to the axis under small perturbations even though passage times diverge. In the symmetric geometry $h\equiv0$ for every small $\mu$. For nearby parameters $h$ and $h_z$ are uniformly small on the fixed box. Integrating the stable equation bounds $|w|$ by its initial value plus $\sup|h_z|\sup|\dot z|/\lambda$. Shrink the parameter box at fixed $\delta$ to fit the exit neighborhood and keep the added obstacle inactive through $3\delta/4$. Exclude all other obstacles within contact range of the compact local path and trapping neighborhood.

Choose a fixed interval $[l,u]\subset(0,\infty)$ such that for $\mu\in[l/t^2,u/t^2]$ the arrival time is between $1.2t$ and $1.8t$ uniformly for large $t$. This follows by continuity of the limiting coefficient and shrinking the parameter box. Exactly one point in each disjoint obstacle box and no extras in the bounded exclusion region has a constant positive joint density in the point positions. Subtracting the $\eta$-dependent critical displacement is a unit-Jacobian shear. Thus the selected event has probability at least $C t^{-2}$. The segment of axial width $\delta/4$ traversed within $[t,2t]$ has speed bounded above and away from zero, so its integrated speed to any fixed positive power is bounded below independent of $t$. For power two, integrate $\dot U=-|\dot x|^2$ to obtain the advertised energy bound. It rules out faster decay of the disorder mean even if every selected trajectory eventually converges exponentially.

## Scope and prior work

The lower bound is for the disorder average at fixed dimension, with unconditioned random initial position and Poisson obstacles. It remains valid after conditioning on eventual positive-energy strict minima. Constants can vanish rapidly with dimension. It does not derive the infinite-dimensional DMFT exponent, establish dominance of these cages or apply directly to interacting Mari–Kurchan particles.

[Challenge #11350](https://github.com/OpenRSI-Foundation/physics-commons/issues/11350) questions a source attribution. The exponent comparison here uses Eq. (26) of the 2023 paper. No prior solution to PC-3557 was found.

[Jamming, relaxation, and memory in a structureless glass former](https://arxiv.org/abs/2304.11100), Eq. (26) and Fig. 2, provide the comparison. I use the overdamped Poisson tracer with harmonic overlaps and a uniform starting point independent of the field.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). Exact rational checks cover the saddle curvature, nonzero cubic and transverse stiffness for dimensions 2 through 25. Passage-time and probability estimates are proved analytically.
