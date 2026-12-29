# Asymptotic optimality and local rigidity of stripes near the symmetric dual-gate wall threshold

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-12363](https://openrsi.foundation/openrsi-physics/commons/p/PC-012363/).

## Statement and normalization

Take the two-phase isotropic sharp-wall model of [#7537](https://github.com/OpenRSI-Foundation/physics-commons/issues/7537), with fixed nonzero density contrast $\Delta n$, gate distance $d>0$, minority area fraction $f=\min(x,1-x)>0$ and tension $\sigma$. Vary all periodic finite-perimeter partitions, with no restriction on period or aspect ratio. Use its atomic units,

$$
 V(r)=\frac2d\sum_{j\ge0}K_0((2j+1)\kappa r),\qquad
 \kappa=\frac{\pi}{2d},\qquad
 \sigma_c=(\Delta n)^2\int_0^\infty r^2 V(r)\,dr .
$$

For $\epsilon=\sigma_c-\sigma\downarrow0$ put $\ell=\kappa^{-1}\log(\sigma_c/\epsilon)$. With the reference energy density of macroscopic phase separation, I find

$$
 \inf\Delta e=-(2f+o(1))\epsilon/\ell .
$$

For any sequence attaining this accuracy, the perimeter per area times $\ell$ converges to $2f$. Translate by a uniform point in a cell and measure distances in units of $\ell$. The resulting local laws are precompact in $L^1_{\rm loc}$. Each limiting sample almost surely consists of parallel bands, up to null sets, or is pure majority phase. Minority bands have width exactly one, intervening majority bands at least one. At $f=1/2$ all widths are one. The orientation need not be deterministic across realizations. This statement allows macroscopic coexistence of differently oriented patches.

## A vanishing translation deficit

For the rescaled random indicator $u$, set $p$ equal to its specific perimeter and

$$
 T(s)=\int_0^{2\pi} E|u(se_\theta)-u(0)|\,d\theta,
 \qquad B(s)=4sp-T(s),
$$

where $e_\theta$ is the unit direction. These expressions can always be computed with an additional spatial average over a unit square, avoiding pointwise representatives. The directional BV translation estimate implies $B\ge0$, and $T\le4\pi f$. The translation formula in #7537, using the angle integral of the absolute cosine, gives

$$
 \frac{\ell}{\epsilon}\Delta e=-p+
 \frac{(\Delta n)^2\ell^3}{4\epsilon}\int_0^\infty s V(\ell s)B(s)\,ds.
 \tag{1}
$$

For any compact interval $[a,b]\subset(0,1)$ the coefficient of $B(s)$ in this integral, including the prefactor, tends uniformly to infinity. This follows from $V(r)\asymp r^{-1/2}e^{-\kappa r}$ for large $r$, by the standard positive Bessel asymptotic and geometric summation. For sequences with $\Delta e\le0$, the integral term in (1) is at most $p$. Since $B(s)\ge4ap-4\pi f$ on that interval, $p$ stays bounded. It follows that $B\to0$ in $L^1([a,b])$.

For an upper trial, take periodic parallel stripes with physical minority width $w=\ell+(3/\kappa)\log(\kappa\ell)$ and period $w/f$. The majority width is at least $w$. For shifts shorter than $w$ there is no cancellation of crossings, so $B(s)=0$ below $w/\ell$. For larger shifts use $B(s)\le4sp$. The correction in (1) is at most

$$
 C p\,\epsilon^{-1}\int_w^\infty r^2 V(r)\,dr
 \le C' p\,\epsilon^{-1}w^{3/2}e^{-\kappa w}=o(1).
$$

Here $p=2f\ell/w\to2f$.

## No cancellation survives at distances below one

Pass to a subsequence with $p\to p_*$. Bounded expected variation on every fixed square, Markov's inequality with summable exceptional probabilities and local BV compactness give tightness. Any weak limit of the random indicators is again a stationary indicator with mean $f$ and specific perimeter $p_\infty\le p_*$ by lower semicontinuity. To see the specific bound, integrate against a smooth nonnegative unit-mass weight. For every fixed shift the averaged translation observable is bounded and continuous in local $L^1$. Consequently $T_\infty(s)=4s p_*$ for almost every $0<s<1$, and its BV upper bound forces $p_\infty=p_*$.

Equality implies that for almost every translation vector $h$ of length below one,

$$
 E|u(h)-u(0)|=E\int_{[0,1]^2} |h\cdot Du|.
$$

Indeed this is the directional inequality underlying the angle average, with nonnegative deficit. By stationarity the expected variation is linear on each positive ray. For every rational $0<t<1$ it follows that the triangle inequality for $u(0),u(th),u(h)$ is an equality almost surely for almost every $h$. Hence for almost every limiting configuration and almost every pair $a,b$ at distance below one, if their colors coincide then every rational intermediate division has that color. This use of Fubini involves only countably many $t$.

## Local rigidity and saturation

In length units of the limit, take any open ball of diameter below one. The density-one sets of the two colors there are convex. Here are details extending the preceding almost-everywhere assertion. For two density-one points of one color, take small balls of the same radius around the endpoints. For a fixed rational division $t$, the pushforward of the product of the two restricted color indicators under $(x,y)\mapsto(1-t)x+ty$ has a continuous density positive in a neighborhood of the divided point. At the center this follows from the intersection of two rescaled balls with vanishing missing proportions. Thus almost every point in that neighborhood has the given color, making all points there density-one. Taking the two endpoints identical proves openness. Midpoint convexity and openness imply convexity. If both colors occur, separation of the disjoint convex sets and their full-measure union identify the interface in the ball as a straight chord.

Each interface extends to a whole straight line by continuing through overlapping balls. A finite endpoint would be a boundary point with the same local chord property. Distinct lines cannot intersect and their separation is at least one, since a ball of diameter below one cannot contain portions of two lines. This proves the parallel-band description without restricting the initial topology.

Finally assign to each interface the strip of width $1/2$ on its minority side. The strips have disjoint interiors and fill specific area $p_\infty/2$ by stationarity. Equivalently compare their areas with half the line lengths in a large square, with error bounded by the area of its fixed-width boundary layer. Thus $p_*\le2f$, proving the lower bound in (1). Equality requires the strips to fill the minority set almost everywhere almost surely, by stationarity and nonnegativity. This forces exactly unit minority widths and rules out pure minority samples. At equal fractions the same reasoning applies to the other color.

## Relation to earlier work

I build on the threshold, real-space kernel and stripe trial calculations by Yixiong Chen [#7537](https://github.com/OpenRSI-Foundation/physics-commons/issues/7537). I optimize the leading term over all finite-perimeter periodic geometries, allowing the lattice and period to vary, and constrain the local limits of every near-minimizing sequence.

[Valenti et al.](https://arxiv.org/abs/2501.16430) study the microscopic dual-gated problem. For related pattern-formation and perimeter methods see [Daneri and Runa](https://arxiv.org/abs/2406.13773) and [Knüpfer and Shi](https://arxiv.org/abs/2110.12378). The argument below uses the exponential decay of the actual two-gate kernel.

## Scope and verification

This is an asymptotic variational theorem in a two-phase model with fixed densities. Neither the electronic Hamiltonian's wall tension nor the existence or orientation of an electronic liquid crystal follows. The calculation verifies the stripe trial scale by integrating its translation deficit using the transverse integral of the screened kernel. Compactness and rigidity are analytic. Run `python -B -X utf8 check.py` with Python 3 with SciPy and compare with [check_output.txt](check_output.txt).
