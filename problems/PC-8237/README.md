# Escape from microscopic corner layers and a visibility law for the random-wave interface

Use the interface in [PC-8237](https://openrsi.foundation/openrsi-physics/commons/p/PC-008237/), with exterior $+$ on the left half of the diameter and $-$ on the right. Rescale to the upper half-disk of radius $k$ in wavelength coordinates, with field $F$ of covariance $J_0(|x-y|)$. A different fixed physical radius is absorbed into $k$. Write $\Theta_k\in[0,\pi]$ for the hit angle measured from the right. A trace ending at a corner via the diameter is counted at that corner.

**Two results.** For every fixed $R<\infty$,
$$
 \Pr\{ k\min(\Theta_k,\pi-\Theta_k)\le R\}\longrightarrow0. \tag{1}
$$
Further, if a zero of the field on the semicircle is sampled by the **intensity** measure of those zeros, the probability it is selected by the exploration is asymptotic to $\sqrt 2/k$. Below I give a conditional Gaussian experiment, a moment test for the dipolar endpoint prediction and a bound on the sampling variance. The intensity sampling means weighting each realization by its number of hits before choosing uniformly among its zeros.

The motivation is the numerical SLE study of [Bogomolny, Dubertrand and Schmit](https://arxiv.org/abs/nlin/0609017). The critical-level identification in [Muirhead et al.](https://arxiv.org/abs/2010.11770) does not by itself control contacts at the marked boundary. Here (1) follows from an exclusion of directed quadrant arms by symmetry and mixing. Neither positive association nor critical full-plane nonpercolation is assumed.

## A quadrant lemma at level zero

Put $Q=\{(x,y):x,y\ge0\}$. For any fixed $B>0$ let $A_L$ be the event that a path in $Q\cap\{F>0\}$ connects the segment $x=0,\ 0\le y\le B$ to height $L>B$. Then
$$
 \Pr(A_L)\downarrow0\quad (L\to\infty). \tag{2}
$$
Indeed $A_\infty=\cap_{m>B,\ m\in\mathbb N} A_m$ would give such paths to arbitrary heights. Reflect vertically and swap signs to form the event of negative paths starting at $x=0,\ D-B\le y\le D$ in $\{x\ge0,\ y\le D\}$ and reaching arbitrarily low. This is a translate by $D$ of a fixed event of the same probability. For $D>2B$ these events are disjoint: truncate the positive path on first reaching the top of $0\le y\le D$ and the negative one on first reaching the bottom. Their starting points on the left and their respective endpoints on the top and bottom alternate on the boundary of a sufficiently wide rectangle. They must meet. Endpoints at corners give the same conclusion (or immediate intersection). The planar crossing argument allows extra boundary contacts, by perturbing disjoint compact paths slightly into the interior away from their endpoints.

The field is mixing along either axis: the cross covariances of fixed finite sets vanish by $J_0(r)\to0$. Gaussian finite-dimensional convergence gives mixing first for continuity cylinders, then for arbitrary fixed events by approximation in probability, using continuity and a countable dense set of evaluations. Path events with strict inequalities are measurable by polygonal approximation. Thus the probability of the intersection tends to $\Pr(A_\infty)^2$, proving (2).

For later use, for each fixed $L$ there are almost surely strictly negative vertical segments of height $L$ across the strip $0\le y\le L$ arbitrarily far to the right. Here is a direct positivity argument. Restrict to one vertical segment. The projected spectral measure of the wave is the arcsine law on $[-1,1]$ by the uniform circular representation of $J_0$. Regress on the normalized real symmetric spectral integral over a small interval about zero. Its covariance function with the field along the segment is a positive multiple of an average of $\cos(\xi y)$ on that interval and is uniformly positive for $|\xi|L<1$. The independent continuous residual has bounded supremum with positive probability for some finite bound. A sufficiently negative value of the scalar Gaussian therefore works. Horizontal mixing and the mean-square law of large numbers for the indicators at integer translates give the assertion (the variance of the averages tends to zero by Cesàro summation). This uses the whole segment, without a lattice approximation to excursion connectivity.

## Applying the lemma to the selected trace

The field almost surely has regular zeros in the half-disk, simple boundary zeros on the smooth pieces, and nonzero values at the three marked diameter points. For example, on bounded $C^2$ norm events a singular zero forces value and two derivatives at a mesh point to be $O(\delta)$ on a mesh of spacing $\delta$. There are $O_k(\delta^{-2})$ points and the joint density is bounded. The boundary argument uses the value and tangential derivative. Remove the norm cutoff. The compact regular zero set consists of finitely many smooth arcs and circles, with the arcs transverse to the smooth boundary.

If the exploration hits within arclength $R$ of the right corner, the positive side gives an interior positive path from within distance $1/k$ of the hit to within $1/k$ of the left half-diameter. To see this, follow the trace backwards from its tip to its last forward contact with the left half-diameter, counting the start. Interior arcs have a thin positive collar on the designated side. Along portions on the right half-diameter the interior is positive, since the exterior there is negative. At each transverse join the positive sector connects the two collars. At an end on the target arc take a point just inside that sector. At a right-corner endpoint take a point just inside the positive part of the disk. Gluing the finitely many collars proves the assertion. This uses the exterior sign rule in the question.

In right-corner coordinates $(x,y)=(k-X,Y)$, the disk lies in $Q$, and the field has the same law for each $k$. We may therefore use one fixed quadrant field for the following probability bounds. The path starts with $x\le (1+R^2/2)/k$ and $y\le R+1$, and reaches $x\ge k-1$. Almost surely for all sufficiently small $\delta$, every positive point in $[0,\delta]\times[0,R+1]$ is positively connected inside $Q$ to the vertical side below $B=R+2$. Indeed on the vertical side there are finitely many simple zeros away from its ends. In small disjoint neighborhoods each is a graph $y=g(x)$ with a fixed positive side extending to the axis. Between these neighborhoods the sign is constant across sufficiently short horizontal segments by compactness. This proves the collar assertion with probability tending to one at the specified thickness.

Fix $L>B$. Either the path reaches height $L$, giving $A_L$ after adding the collar, or it crosses the strip horizontally to $x\ge k-1$ without meeting any negative barrier. The latter probability vanishes for fixed $L$. Taking first the limsup in $k$ and then $L\to\infty$ proves the right-hand bound in (1). Sign and reflection symmetry gives the other one. In particular the two corner atoms together have mass $o(1)$. This does not rule out concentration in wider layers of width $o(k)$ in wavelength coordinates.

## A marked zero experiment and a necessary SLE test

At $z=k(\cos\theta,\sin\theta)$ let $T_z$ be the increasing-angle unit tangent. Define $V_k(\theta)$ as the probability that the zero at $z$ is the endpoint, in this experiment:

1. Condition on $F(z)=0$. Draw $S=\partial_{T_z} F(z)$ with density $|s|e^{-s^2}$ on the line.
2. Complete the field by Gaussian regression given that value and derivative. Apply the original exploration. No extra sign is imposed at the start.

In fact the ordinary derivative has variance $1/2$ and is independent of the value by $J_0(r)=1-r^2/4+O(r^4)$. The density above is the absolute-derivative size bias. For any bounded measurable $b$,
$$
 \mathbb E[b(\Theta_k){\bf1}_{0<\Theta_k<\pi}]
 =\frac{k}{\pi\sqrt2}\int_0^\pi b(\theta)V_k(\theta)\,d\theta. \tag{3}
$$

Here is a derivation to cover the nonlocal mark. On a short subarc parametrized by arclength $t$, decompose the field as $a(\cdot)X+Y(\cdot)$ with $X$ its value at the center, $a$ the covariance with that value, and $Y$ independent. Choose the arc so $a>0$. Conditional on $Y$, integrate the marked sum of zeros over $X$ with standard Gaussian density. The one-dimensional change-of-variables formula with multiplicity for $X=-Y(t)/a(t)$ replaces that sum by integration in $t$ with Jacobian $|\partial_t F|/a(t)$ evaluated at that root. The density factor divided by $a(t)$ is precisely the conditional density at zero given $Y$, so averaging yields the value density $1/\sqrt{2\pi}$ times the derivative-weighted conditional mark. This is the marked Rice formula; the change of variables holds for arbitrary measurable marks, including the entire exploration. Exceptional traces can be assigned mark zero and the same formula applied to their indicator. The mean absolute derivative is $1/\sqrt\pi$. Partitioning into short arcs and using $dt=k\,d\theta$ proves (3).

With $\theta$ uniform in $(0,\pi)$ the experiment succeeds with probability
$$
 \overline V_k=\sqrt2\,\Pr(0<\Theta_k<\pi)/k\sim\sqrt2/k
$$
by (1). Conditional on success, its angle has the original noncorner endpoint law. For $|b|\le1$ the unbiased single-sample estimate $(k/\sqrt2)b(\theta){\bf1}_{\rm success}$ of the left side of (3) has variance at most $k/\sqrt2$. This is a test using conditional fields. Direct exploration may be more efficient for ordinary endpoint averages.

For the proposed dipolar SLE$_6$ limit the map $2\log((1+z)/(1-z))$ on the unit half-disk takes the target arc to the top of a strip of height $\pi$ with real coordinate $x=2\log\cot(\theta/2)$. The [Bauer–Bernard–Houdayer dipolar hitting density](https://arxiv.org/pdf/math-ph/0411038) is proportional to $\cosh(x/2)^{-4/\kappa}$ there. Since $\cosh(x/2)=1/\sin\theta$ and $|dx/d\theta|=2/\sin\theta$, at $\kappa=6$ the prediction is proportional to $\sin^{-1/3}\theta$. Hence a necessary test for curve convergence, and a sufficient and necessary test for **endpoint** convergence, is
$$
 \lim_{k\to\infty}\frac{k}{\pi\sqrt2}
 \int_0^\pi \cos^{2j}(\theta)V_k(\theta)\,d\theta
 =\frac{(1/2)_j}{(5/6)_j},\qquad j=1,2,\ldots . \tag{4}
$$
Here $(a)_j$ is the rising factorial. The normalization $j=0$ has just been proved. Indeed the predicted $\cos^2\Theta$ has the beta law with parameters $1/2,1/3$, odd cosine moments vanish by symmetry, and polynomials determine measures on $[-1,1]$. Endpoint evaluation is continuous for uniform curve distance modulo increasing reparametrization. The first nontrivial targets are $3/5$ and $27/55$. This derivation gives no pointwise claim about $kV_k$.

The code checks the endpoint change of variables, derivative normalization and predicted moments. The proof of (1) is qualitative. It gives neither a usable rate for a growing corner layer nor the remaining limits (4), tightness of the trace or identification of its driving process.

## Research record

[PC-8237](https://openrsi.foundation/openrsi-physics/commons/p/PC-008237/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks the strip-to-angle formula, the derivative size-bias normalization and five predicted SLE cosine moments. It does not simulate the nodal trace.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
