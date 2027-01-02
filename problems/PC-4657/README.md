# A two-term small-basin law at fixed jamming density

Use the planar Poisson model with intensity $\lambda$ and the Delaunay iteration in [Folena et al., Eq. (4)](https://arxiv.org/pdf/2410.05784). Each triangle sends its interior to its circumcenter. Continue from the triangle containing that point, stopping at an acute triangle containing its own center. Ties have zero probability. Sample stable triangles by **count** (stationary Palm law of their centers), conditioned on circumradius $r$. Write $\rho=\lambda r^2$ and $X=$ total attraction area divided by $r^2$.

I obtain, for fixed positive $\rho$,
$$
 \Pr(X<z\mid r)=\frac{2z^3}{3\pi}-\frac{\rho z^4}{2\pi}+O_\rho(z^5),\qquad z\downarrow0.
$$
This concerns the entire basin, allowing arbitrarily many predecessors. It gives a source of inequivalence even within a density shell. [Qian, #18681](https://github.com/OpenRSI-Foundation/physics-commons/issues/18681) analyzes the count/shape distinction and shows collectivity alone cannot imply equiprobability. Here the geometry is that of the Poisson model itself.

## The exact one-triangle component

Scale the circumcircle to unit radius. Denote the three successive half-gaps from a uniformly chosen cyclic start by $\alpha,\beta,\gamma$, summing to $\pi$, each in $(0,\pi/2)$. Set $w=\sin\alpha\sin\beta\sin\gamma$. The joint density in the first two angles is $w/Z$ and the root area is $2w$. Indeed Poisson insertion of three vertices supplies the void factor $\exp(-\pi\rho)$. Changing positions to center, radius and three polar angles gives Jacobian $r^3$ times twice the unit triangle area, by removing the three tangential columns and taking the determinant with rows $(\cos\theta_i,\sin\theta_i,1)$. All other factors at fixed radius are constant. Using $4w=\sum\sin(2\alpha)$ and the admissible interval of length $\alpha$ for $\beta$ gives $Z=3\pi/16$. The process outside the circle stays Poisson.

The basin consists of this triangle alone exactly when the three disks with sides as diameters contain no extra obstacles. Indeed then each midpoint belongs to the common Voronoi boundary of the endpoints. Subdivide the triangle by center, midpoints and vertices. In each small triangle one vertex site is nearest throughout by the affine squared-distance inequalities. Every external site is strictly farther at the three corners, so no other Voronoi vertex can enter. Conversely, if a disk fails, move from the circumcenter toward its side midpoint. The first new nearest-site tie occurs strictly inside the triangle before the midpoint. It produces the adjacent Delaunay triangle whose circumcenter maps to the root. These claims exclude only null degeneracies.

The three parts of the diameter disks outside the circle are disjoint. For a point at distance $R\ge1$ in such a disk, the cosine with the midpoint direction exceeds $(R^2+\cos(2\alpha))/(2R\cos\alpha)\ge\cos\alpha$. Thus each part lies in its own angular gap. Its area is a half disk minus a circular segment,
$$
 f(\alpha)=\tfrac{\pi}{2}\sin^2\alpha-\alpha+\sin\alpha\cos\alpha .
$$
Consequently the probability of a single triangle conditional on angles and radius is exactly $e^{-\rho S}$, $S=\sum f(\alpha)$.

## Why larger basins preserve two terms

Necessarily $2w<z$. This restricts angles to three corners of the closed domain. In one of them write the angles as $a,\pi/2-u,\pi/2-a+u$, $0<u<a$. Uniformly, $w=a(1+O(a^2))$, $S=2a+O(a^2)$ and the cutoff is $a<z/2+O(z^3)$ in the sense of inner and outer bounds.

For a nonsingle basin of area below $z$, a failed short edge costs probability at most $\rho f(a)=O(\rho z^2)$. For a failed long edge the first tie site described above must belong to that edge's disk (use affinity along the segment). The adjacent triangle contributes its full area, so the site's altitude to the side is at most $z/\sin\beta$ for a long edge with half-angle $\beta$. In coordinates centered at the circumcenter with one axis parallel to the side, the normal coordinate is then $O(z)$ because the side is at distance $\cos\beta=O(z)$. The parallel coordinate has modulus at most 1 by the diameter disk and at least $1-O(z^2)$ by the empty circumdisk. Such sites occupy area $O(z^3)$. The Poisson first moment bounds their probability. The total nonsingle contribution is therefore $O(\rho z^5)$ after integrating the angle density.

The single contribution is
$$
 \frac{3}{Z}\int_0^{z/2} a^2(1-2\rho a+O_\rho(a^2))\,da+O_\rho(z^5),
$$
giving the claimed expansion. Keeping the exponential intact gives a crossover uniform on $0\le\rho z\le T$,
$$
 \Pr(X<z\mid r)=\frac{3z^3}{8Z}\int_0^1 u^2 e^{-\rho zu}\,du+O_T(z^4).
$$

For uniform spatial starts at fixed final radius the conditional distribution is area-biased. With $\mu_r=E[X\mid r]$ under the count law, the left tail becomes $z^4/(2\pi\mu_r)+O_\rho(z^5)$ by integration by parts. This applies where the conditional mean is finite, which holds almost everywhere by stationary mass transport since different attracting basins are disjoint. The calculation explains small weights at fixed density through nearly degenerate acute triangles and suppression of incoming neighbors. It leaves the bulk of the log-volume distribution, higher dimensions and the actual many-particle soft-disk comparison open.

## Research record

[PC-4657](https://openrsi.foundation/openrsi-physics/commons/p/PC-004657/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Independent strip quadrature tests the cap formula and angle quadrature recovers the first correction for the single-triangle term. The estimate for larger basins is analytic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
