# Opposite-edge cancellation and transport of spherical defects

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-90793](https://openrsi.foundation/openrsi-physics/commons/p/PC-090793/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the derivation, source comparison, drafting and checks. This is a research note for review.

Consider the unit sphere. Triangulate the hull faces and project radially, writing $k_i$ for the resulting degrees, $q_i=6-k_i$, and $dA$ for area. In the regime of [#6864](https://github.com/OpenRSI-Foundation/physics-commons/issues/6864) I get
$$
 \left|\frac{\pi}{3}\sum_i q_i w(x_i)-\int w\,dA\right|
 \le C\left(\|\nabla w\|_\infty+N^{-1/4}\|\nabla^2w\|_\infty\right) . \tag{1}
$$
This replaces a growing $O_w(N^{1/4})$ bound for fixed smooth weights in [the local argument, (P)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90793/blob/29b1e91ba86dc282e9beaba716bdf416ad25e73e/local.md). A consequence is a matching of opposite unit charges with **mean distance $O(N^{-3/8})$**, after reserving twelve positive charges. This is weaker than matching at the lattice spacing.

The estimate is geometric. Its application to every Thomson minimizer uses the conditional strain theorem of #6864, including the computer-assisted triangular Gaussian input there. [#6877](https://github.com/OpenRSI-Foundation/physics-commons/issues/6877) gives a related strain argument at a different energy accuracy. For physical context see [Influence of Dislocations in Thomson's Problem](https://arxiv.org/abs/cond-mat/9701090). We do not infer a particular arrangement of scars.

## Geometric hypothesis and proof

Put $h=(8\pi/\sqrt3 N)^{1/2}$, $e_{ij}=|x_i-x_j|/h-1$. Suppose the triangulation covers the sphere once, all chord lengths are comparable to $h$, all planar face angles stay away from $0,\pi$, and
$$ E=\sum_{ij\ {\rm edges}} e_{ij}^2\le C/h. $$
These are precisely the types of bounds used in [#6864, lower proof §4.3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90793/blob/29b1e91ba86dc282e9beaba716bdf416ad25e73e/lower.md), since $|z-1|\le|z^2-1|$ for $z\ge0$. No energy assumption enters below. All constants may depend on these mesh constants.

For a triangle $\tau=ijk$ with spherical angle $\theta_i$ at $i$, write $b_\tau^2=\sum_{e\subset\tau}e_e^2$, indexing its three sides. Taylor expansion gives
$$
 \theta_i-\pi/3=(2e_{jk}-e_{ik}-e_{ij})/\sqrt3+O(b_\tau^2+h^2).
$$
Indeed the cosine rule in the chord triangle gives the displayed linear term, uniformly quadratic near the equilateral shape. Outside a fixed neighborhood the remainder follows by boundedness. Projecting unit chords to the tangent plane and normalizing changes their mutual cosine by $O(h^2)$ since each normal component is $O(h)$, and the angle bounds allow inversion.

The sum of the three remainders is exactly the spherical area of $\tau$ since the linear terms sum to zero. Therefore weighting the remainders by $w_i=w(x_i)$ gives the integral over the triangle up to $O(h\|\nabla w\|_\infty(b_\tau^2+h^2))$, by subtracting the mean value of $w$ on the triangle. Summed over faces the error is $O(h(E+1)\|\nabla w\|_\infty)$. The left angle sums yield $(\pi/3)\sum_i q_i w_i$.

For each edge $jk$ with opposite vertices $i,l$, the two linear terms together give
$$
 \frac{2e_{jk}}{\sqrt3}(w_i+w_l-w_j-w_k). \tag{2}
$$
Set $b=b_{ijk}+b_{ljk}$. In normal coordinates at $j$ write $p_m=\exp_j^{-1}x_m$. Then
$$ |p_i+p_l-p_k|\le Ch(b+h^2). $$
To verify it, scale the coordinates by $1/h$ and align $k$ with the first axis. The three scaled lengths on either side differ from one by $O(b+h^2)$ because the normal-coordinate metric differs from Euclidean by $O(h^2)$ on this disk and chord-to-arc errors are relative $O(h^2)$. For small $b$ the two opposite vertices have coordinates $(1/2,\pm\sqrt3/2)+O(b+h^2)$ by subtracting squared distances and then taking square roots. The signs are opposite by the triangulation. For $b$ bounded below the diameter estimate suffices. Taylor expansion of $w$ along the radial geodesics now bounds the parenthesis in (2) by
$$ Ch(b+h^2)\|\nabla w\|_\infty+Ch^2\|\nabla^2w\|_\infty . $$
Each face occurs a bounded number of times. Thus $\sum|e_{jk}|b\le CE$ and $\sum|e_{jk}|\le Ch^{-1}\sqrt E$. Summing (2) proves (1), using $h^2\sum|e_{jk}|=O(h^{1/2})$.

## From smooth tests to a matching

The same shape hypotheses imply $\sum |q_i|=O(h^{-1})$. Indeed degrees are bounded by the angle bound. At each nonzero charge, angle deviations sum to a nonzero multiple of $\pi/3$, so their squared sum there is bounded below. Globally that sum is $O(E+Nh^4)$.

By Euler's formula the positive unit charges outnumber the negative by twelve. Remove any twelve positives and form the two equal-mass counting measures. For any geodesic 1-Lipschitz test $w$, subtract its value at a basepoint. Smooth on scale $\delta<1/10$ to obtain $w_\delta$ with uniform error $O(\delta)$, gradient $O(1)$ and Hessian $O(\delta^{-1})$. For instance extend by radial projection to a fixed annulus, convolve there with a smooth compactly supported unit mollifier, then restrict. The Lipschitz bound gives these derivative estimates by subtracting the central value under the derivative integrals. By (1), the absolute pairing of the two measures' difference with $w$ is
$$ O(1+h^{1/2}/\delta+\delta/h). $$
The constant covers the area term and removed charges. Take $\delta=h^{3/4}$. Finite transport duality for a metric and integrality of the assignment problem give a bijection of the units of total geodesic length $O(h^{-1/4})$. If there are $\gtrsim h^{-1}$ charged sites, as in the conditional theorem of #6864, the mean distance is $O(h^{3/4})$.

The charges are triangulated degrees. When the faces are triangular they use the actual Voronoi side counts. With nonsimplicial faces, added diagonals can change both signs and their balance, so no matching for unmodified Voronoi charges is asserted. The Python check tests (2), including its factor of two, and the quadratic scaling of the weighted chord-angle residual.
