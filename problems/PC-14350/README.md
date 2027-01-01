# A Brownian subsequence forces exact interpolation of a missing displacement

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14350](https://openrsi.foundation/openrsi-physics/commons/p/PC-014350/). Related threads include [#14572](https://github.com/OpenRSI-Foundation/physics-commons/issues/14572).

Use unit axis-parallel squares with stationary centers, positive free probability, sup norm separation $d>1$ and local ordered factorial measures giving zero mass to every proper affine hyperplane. Start free at the origin, with fixed nonzero absolute velocity components and four equiprobable signs. Let $X$ denote the two-sided trajectory. Suppose along even one sequence $T_j\to\infty$ the paths $X(T_j\,\cdot)/\sqrt{T_j}$ converge weakly on $[0,1]$ to a process whose range has zero planar Lebesgue area almost surely.

**Consequence.** For every fixed $h>0$, almost surely the two records

$$
\{X(t)-X(0):t\le0\},\qquad
\{X(t)-X(h):t\ge h\}
$$

indexed by their times jointly determine $X(h)-X(0)$ by a measurable rule independent of the table. The joint record law is mutually singular with the product of its marginals. Thus the absolute regularity coefficient of full continuous path increments is maximal at every gap (total variation normalized to 1). Equivalently, absolute regularity at even a single lag in the sense of a coefficient strictly below 1 would exclude a Brownian subsequence under these assumptions.

A planar Brownian range has zero area. Indeed any fixed nonzero point is polar by stopping the logarithm of distance on a shrinking inner circle and fixed outer circle, then exhausting the plane. Apply Fubini, or an invertible linear transform for general positive definite covariance. For a reflection-invariant gas, weak Brownian convergence for **one** prescribed sign implies the zero-area premise for the uniform mixture by coordinate reflections, without any need for a common covariance. This covers the reference Matérn gas of [Huai-Ming Yu, Section 1](https://github.com/hmyuuu/OP/blob/e0227a5a4d0f75f175d369ec1fb4fd7f16a4343d/problems/pc-014350-brownian-limit-planar-random-wind-tree-gas-fixed-density/proof.md), whose factorial measures are dominated by Poisson ones. Yu's Section 9 gives a lower estimate on strong mixing using confinement. The conclusion here uses a different coefficient and is conditional on a subsequential limit.

## Marked returns by packing

The observed environment and velocity are stationary. As in Section 9 of the linked proof, fixed-time evolution preserves area times uniform signs by unfolding finite reflection words. Separation prevents accumulation and corner hits have zero mass by the same unfolding. Integrating starts over a large square, translating the table and then changing to final states gives invariance since the boundary strip of fixed width has vanishing relative area. In particular the joint law of future displacements and velocity relative to any fixed starting time is stationary. Time reversal with reversed velocity preserves the starting law.

Fix $\epsilon>0$. Write $S_T$ for the area of the union of open radius-$\epsilon$ disks centered at $X(k)$ for integer $0\le k\le T$. Along the given subsequence,

$$
\mathbb E[S_T]/T\longrightarrow 0.
$$

Indeed use a Skorokhod representation of the rescaled paths on the continuous path space. The rescaled disks lie in a neighborhood of the compact limiting range with radius tending to zero. Their union has area tending to zero by continuity from above for these neighborhoods and the area hypothesis. The bound $(\lfloor T\rfloor+1)\pi\epsilon^2/T$ permits expectations.

Call integer $k$ isolated to the right if at **no** later integer time is the tracer within $2\epsilon$ of $X(k)$ with the same velocity. Within each velocity class disks at such indices are disjoint. Their combined area counted with multiplicity is at most $4 S_T$. Hence stationarity yields

$$
(\lfloor T\rfloor+1)\pi\epsilon^2\,\mathbb P(0\text{ isolated to the right})
 \le 4\mathbb E[S_T].
$$

The probability is zero. This holds simultaneously at every integer for rational radii, and also to the left by reversal. In particular each integer admits arbitrarily late and arbitrarily early returns arbitrarily close with equal velocity. For clarity, iterate the existence assertion with successive tolerances summing to less than the desired accuracy. This includes possible exactly periodic returns. No ergodic decomposition or local central limit estimate is needed. For context on recurrence of displacement sums see [Schmidt's survey](https://www.mat.univie.ac.at/~kschmidt/Publications/keane061228.pdf).

## Reading face coordinates

Both axes must reverse infinitely often in each time direction, since eventual monotonicity with speed bounded away from zero contradicts marked returns. Choose two consecutive $x$ reversals strictly in the past, allowing intervening $y$ reversals. They are at different squares: after the first reflection the horizontal component points away until the next $x$ reversal. For a bounded segment containing these hits, start at an earlier integer. The segment has finitely many regular impacts and the same ordered faces are visited under a sufficiently small change of starting position at fixed velocity. This follows by strict interior contact on each face and positive clearance from the other finitely many nearby squares between collisions. By marked returns the same pair occurs arbitrarily far into the future, in the same order and on the same faces.

For each hit the horizontal coordinate of the square center relative to the record origin is the observed hit coordinate plus half the incoming horizontal sign. Thus for a pair one knows the signed difference of the second center and first center, independently of the record origin. Almost surely no two distinct ordered pairs of distinct centers have equal such differences: after identifying shared indices each nontrivial equality is a proper affine hyperplane on two to four centers. Exhaust by bounded windows. This reasoning also excludes equal coordinates of different centers and applies to the vertical axis.

Enumerate consecutive $x$-hit pairs on both records by distance in time from the corresponding gap endpoint. Search the two lists in increasing sum of indices for equal signed differences. A match exists and uses the same two centers. Subtract the first matched relative center coordinate in the right record from that in the left. This gives exactly $X_x(h)-X_x(0)$. Repeat vertically. Hit times, signs, enumerations and the countable exact-equality tests are measurable on regular polygonal paths (one can locate changes of slope using rational subintervals). Fixed endpoints almost surely are not impacts.

For independent records the same horizontal match has probability zero. Conditional on the first list, each of its countably many real differences has zero probability to occur among the second environment's center differences by the factorial assumption. This proves singularity. The argument uses exact records, not noisy positions or a coarsened symbolic process. It makes no assertion of maximal strong mixing coefficient, and does not decide whether the diffusive subsequence exists.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python standard library. Compare the [program](check.py) with its [recorded output](check_output.txt). The [research summary](log.md) describes what this check covers.
