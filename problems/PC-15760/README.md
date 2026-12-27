# PC-15760 · A finite-itinerary estimate and local Hölder continuity of the flow diffusivity

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015760/) · [Dettmann survey](https://arxiv.org/abs/1402.7010) · [Demers and Zhang, Theorem 2.6 and Remark 2.7](https://arxiv.org/abs/1210.1261)

**Partial result.** Fix a triangular lattice of spacing one. On any compact interval $I\subset(\sqrt3/4,1/2)$ the physical diffusion coefficient is Hölder in the disk radius with a positive exponent uniform on $I$. I prove an explicit exponential-in-length bound on the probability that two radii change a finite lattice itinerary. This avoids treating a moving jump observable as a fixed smooth observable of the collision map. The exponent obtained by balancing this bound against uniform mixing is not expected to be sharp. Neither differentiability nor a logarithmic modulus is settled.

## 1. Coordinates and uniform geometry

At a collision use the outward radial angle $\theta$ and the signed outgoing angle $\varphi$ relative to the normal, in $[-\pi/2,\pi/2]$. The invariant collision probability is $d\mu=(4\pi)^{-1}\cos\varphi\,d\theta\,d\varphi$, the same at every radius. Write $T_r$ for the map and $J_r$ for the lattice vector from the current center to the next.

There is a common gap between disks and a uniform finite-horizon bound, also in the stronger sense of an interior crossing with incidence bounded away from grazing on each sufficiently long straight segment. Indeed every ray on the torus meets the interior of a disk at the smallest radius. An irrational direction is dense, while parallel lines of lattice points along a primitive lattice vector $w$ have separation $\sqrt3/(2|w|)\le\sqrt3/2$. Openness and compactness of the initial state space give uniform length and interior margin. The same conclusion for the whole interval follows by the common inner disks. In particular all next-center candidates lie in a fixed finite set $\mathcal C$.

Set $\alpha=\theta+\varphi$, $u=(\cos\alpha,\sin\alpha)$ and let $u^\perp$ be the positive quarter-turn. For a candidate $C$ the impact parameter is
$$
 y=-\sin\varphi-C\cdot u^\perp/r.
$$
A hit on the forward ray requires and, aside from tangencies, is equivalent to $C\cdot u>0$, $|y|<1$. In fact $|C|/r>2$ and $|C\cdot u^\perp|/r\le1+|\sin\varphi|$ then imply $C\cdot u/r>\cos\varphi$, with the starting point outside the target. The projected collision distance is
$$
 \tau/r=C\cdot u/r-\cos\varphi-\sqrt{1-y^2}.
$$
The candidate with smallest such distance wins. Distinct hits cannot exchange order continuously because the disks are disjoint. With consistent angle lifts,
$$
 \varphi'=-\arcsin y,\qquad \theta'=\alpha+\pi-\arcsin y .
$$
For the union of all candidate tangencies thickened to $||y|-1|\le b$ the measure is $O(b)$ uniformly. At fixed $\varphi$, the absolute $\theta$ derivative of $y$ there is $|C\cdot u|/r$, uniformly separated from zero by $|C|/r>2$ with uniform slack. Each trigonometric equation has bounded multiplicity. Changes of the forward sign with $|y|\le1$ are impossible. Outside these strips the next-center label is locally constant on a ball of radius $c b$ in state and parameter.

## 2. Integrating angular amplification

For $\varphi_j$ the angle after $j$ collisions I claim there is $A_0>1$ such that
$$
 \int\prod_{j=1}^n(\cos\varphi_j)^{-1}\,d\mu\le A_0^n. \tag{1}
$$
The proof counts even putative forward hit sequences in which nearer blockers are ignored. Work along a fiber of fixed initial $\theta$, varying initial $\varphi$. On a branch where both angle derivatives with respect to this variable have the same weak sign and the heading derivative is nonzero, differentiation gives
$$
 dy=\cos\varphi\,d\theta+(\tau/r+\cos\varphi')\,d\alpha .
$$
Thus both next angle derivatives have the opposite weak sign, and
$|d\varphi'|\ge (\tau/r)|d\alpha|/\cos\varphi'$.
The initial fiber meets these conditions including its zero radial-angle derivative. Every putative flight length is bounded below by the disk gap.

To bound branch count, the initial heading range is $\pi$. For each candidate intersect the heading with its forward intervals, each of width $\pi$. In each such piece the condition $|y|<1$ gives at most one interval: the derivative of $y$ throughout the closed target band has a fixed strict sign by the same formula, including at a grazing endpoint by continuity. A second visit to the band would require crossing a boundary in the wrong direction. The resulting next heading $\alpha+\pi-2\arcsin y$ has range at most $3\pi$. Hence at most a fixed number of forward pieces per candidate occur at each step. The number of proposed branches is at most $B^n$ for fixed $B$.

On each final branch the absolute derivative of $\varphi_n$ is at least $c_0^n\prod_{j=1}^n(\cos\varphi_j)^{-1}$, where $c_0=\inf_{r\in I}(1-2r)/r>0$. Its integrated absolute derivative is at most $\pi$ by monotonicity. Summing and integrating the initial radial angle proves (1), because actual itineraries are included in this cover. No independence of near-grazing collisions is needed.

## 3. Coupling the lattice jumps

Put $d=|r-s|$ and start both collision processes at the same angle pair. For a sufficiently large constant $C_1>1$ the bad event
$$
 C_1^n\prod_{j=1}^n(\cos\varphi_j)^{-1}>d^{-1/4}
$$
has probability at most $(C_1 A_0)^n d^{1/4}$. Here all angles refer to radius $r$. Also discard trajectories entering a Section 1 strip with $b=d^{1/2}$ in the first $n$ steps, at cost $O(nd^{1/2})$ by invariance. Otherwise the orbit separation plus $d$ at step $k\le n$ is at most
$$
 d C_1^k\prod_{j=1}^k(\cos\varphi_j)^{-1}\le d^{3/4}.
$$
Indeed at each earlier step this error is much smaller than $b$. The candidates and their ordering stay unchanged along the short interpolation. The square root $ \sqrt{1-y^2}$ for the winning candidate stays comparable to its initial value on the interpolation because the distance from tangency was at least $b$. The derivative bound for the next pair is therefore $C/\cos\varphi_{k+1}$, including radius variation. This closes the induction. Enlarging constants gives
$$
 \mu\{\exists\,0\le k<n:\ J_r(T_r^k x)\ne J_s(T_s^k x)\}\le A^n d^{1/4} . \tag{2}
$$

## 4. From lattice labels to flow diffusivity

For the correlation tail use [Stenlund, Young and Zhang, Theorem 3](https://arxiv.org/abs/1210.0011), the uniform exponential covariance bound for Hölder observables on static dispersing tables in their controlled class. Here the curvature and smoothness bounds, minimum flight and uniform finite horizon hold by compactness and Section 1. Use the fixed flat torus given by the triangular lattice. Its planar charts are Euclidean translations. The disk family has a fixed number of components and uniform curvature and derivative bounds. Apply the theorem to the static table at each radius within this common geometric class, without composing maps at different radii. Normalized arclength and the radial angle are uniformly equivalent on $I$. The covariance estimate can be applied with bounded Hölder norms and then rescaled by bilinearity.

The bounded label $J_r$ is constant away from its jump curves on balls of radius $c b$ outside the strips of measure $O(b)$. Mollify in the angular chart at this scale, reflecting at the angular endpoints. The approximation has uniformly bounded sup norm, Lipschitz norm $O(b^{-1})$, and $L^1(\mu)$ error $O(b)$ (the boundary strip costs at most this much). Thus for $C_r(k)=\int J_r\otimes J_r\circ T_r^k\,d\mu$, using zero mean by inversion symmetry,
$$
 |C_r(k)|\le C(b+b^{-2}\vartheta^k)\le C'e^{-\kappa k}
$$
by taking $b=\vartheta^{k/3}$ for large $k$, with uniform $0<\vartheta<1$. Equation (2) meanwhile gives $|C_r(k)-C_s(k)|\le C A^{k+1}d^{1/4}$.

For clarity about time normalization, use [the finite-horizon Green–Kubo theorem, Theorem 1 and (1.3)–(1.4)](https://math.umd.edu/~dmitry/LorLog3.pdf). Its one-step physical displacement is the lattice jump plus the coboundary of the radial position on the disk. The two partial sums differ by a uniformly bounded vector. The lattice sum has second moment $O(n)$ by the preceding covariance bound, so dividing the second moment by $n$ removes this coboundary by Cauchy–Schwarz. The Green–Kubo sums agree by the variance identity, since the physical-displacement series converges by the cited theorem. The time-normalized Brownian covariance is therefore
$$
 \frac{C_r(0)+\sum_{k\ge1}(C_r(k)+C_r(k)^T)}{\bar\tau_r},
 \qquad \bar\tau_r=\frac{\sqrt3/2-\pi r^2}{2r}.
$$
The scalar diffusivity uses half the variance rate per coordinate. Split at $\lfloor\log(1/d)/(4(\log A+\kappa))\rfloor$. The geometric bounds above and smooth positive clock give exponent $\kappa/[4(\log A+\kappa)]$. The same local estimate holds in area fraction, a smooth coordinate with positive derivative. Varying the lattice scale at fixed radius also introduces the smooth linear spatial scaling factor for a unit-speed flow.

[Code](check.py) · [Output](check_output.txt). The check tests the angular derivative with nontrivial radial-angle variation, the forward-hit convention and the bounded telescoping correction. It does not estimate the sharp exponent.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
