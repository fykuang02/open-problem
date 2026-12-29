# A signed face cancellation for the joint plate fluctuation

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-90146](https://openrsi.foundation/openrsi-physics/commons/p/PC-090146/).

On the even cubic torus of volume $V=L^3$, tile uniformly by square plates with four sites and head at the coordinatewise start (positive unit steps, taken modulo $L$). Put $S_i=\sum_{\rm heads}(-1)^{x_i}$, $F=S_1S_2S_3$ and $M_L=F^2/V^6$. I obtain

$$
\liminf_{L\to\infty,\ L\ {\rm even}} V^3\mathbb E M_L
\ \ge\ 8(2/3)^6(27/851)^3 =\frac{13824}{616295051}.
$$

[Issue #3659](https://github.com/OpenRSI-Foundation/physics-commons/issues/3659), especially [Section 3 of its proof](https://github.com/hmyuuu/OP/blob/0a99fddaae5cdd9abd0e0a2e53835ae2a9dd2b31/problems/PC-090146-cubic-plate-packing-order-bounds/proof.md), obtained $1/87552$ as an asymptotic lower coefficient using triple projections on overlapping cubes. I retain those projections and improve their second moment by a signed cancellation between the two ends of each face overlap. [Issue #13112](https://github.com/OpenRSI-Foundation/physics-commons/issues/13112) studies a spectral necessary condition.

This bound controls a joint fluctuation on the scale of three extensive sums of variance of order $V$. It does not establish any variance upper bound, nor the strictly positive unscaled limit inferior in the question. The physical setting is discussed in [Rakala et al.](https://arxiv.org/abs/2109.02619) and [Mandal et al.](https://arxiv.org/abs/2109.02611).

## Density of flippable cubes

A start $c$ denotes the eight sites $c+\{0,1\}^3$. It is flippable if tiled internally by two plates. The two must have a common normal. Among any fixed disjoint cubes, reveal the tiling except for the choices of normal in flippable cubes. Each such choice is independent and uniform on the three axes, since the replacements leave precisely the same sites covered. Write $W$ for the number of flippable starts over the whole torus and $w=\mathbb E W/V$. We work with sufficiently large even $L$ throughout.

At a fixed cut perpendicular to $i$, take a unit square of four transverse sites. Let $U$ indicate that no plate crossing the cut uses the square's sites and $X_-,X_+$ indicate full plates on that footprint immediately on either side. Both $X$'s imply $U$ and have mean $1/12$ by symmetry and the count $V/4$. We have for every real $d$

$$
\mathbb E (X_- -dU)(X_+ -dU)\ge0 .
$$

Indeed a cut state records the disjoint transverse dominoes from plates crossing it. For states $a,b$ on successive cuts, let $T_{ab}$ count square tilings of the layer sites left over, with zero weight for overlapping cut occupations. This real symmetric transfer matrix counts full tilings by $\operatorname{tr} T^L$. Fixing the central cut state $a$, the adjacent layer on either side gives the same vector $v_a(b)$ of counts weighted by $X-dU$. Its contribution to the numerator is $v_a^t T^{L-2}v_a\ge0$ by evenness. Optimizing gives $w/3\ge(1/12)^2/\mathbb E U$. Each plate crosses in two directions, using two transverse sites each time. Hence a single site is clear with probability $1-(4V/4)/(3V)=2/3$, so $w\ge1/32$.

To improve this, shift the test cube by each of the four transverse vectors $(\pm1,\pm1)$, keeping the cut fixed. The shifted cubes are disjoint, each meeting the footprint in just one corner at the cut. Reveal their exterior as above. If $k$ are flippable, the corresponding clear indicators are independent Bernoulli variables with parameter $1/3$. Suppose $j$ other corners are clear. The conditional mean fraction clear minus the probability all are clear is

$$
\frac{k/3+j}{4}-\mathbf1_{\{j=4-k\}}3^{-k}
\ \ge\ k(1/12-1/324).
$$

For $j<4-k$ discard the positive $j/4$ term. At $j=4-k$ this follows by checking $k=0,\ldots,4$. Since $\mathbb E k=4w$, we obtain $\mathbb E U\le2/3-4(1/12-1/324)/32=851/1296$ and hence $w\ge 27/851$.

## Matched overlaps as a permanent

Put $s_i(c)=(-1)^{c_i}$ and at flippable cubes with normal $n$ set $X_i(c)=s_i(c)(3\mathbf1_{\{n=i\}}-1)$, zero otherwise. The centered contribution of such a cube to $S_i$ is $-(2/3)X_i(c)$, since its two heads have opposite signs along the normal and equal signs otherwise. For unordered triples $T$ with pairwise cyclic maximum distance at least three, put

$$
H_T=(-2/3)^3\sum_{\pi\in\mathfrak S_3}
\prod_{r=1}^3 X_{\pi(r)}(c_r),\qquad H=\sum_T H_T .
$$

Exposing these three cubes as before, the part of $F$ using all three centered variables, one per cube, is $H_T$. The other terms have zero inner product with it, by independence and centering. Consequently $\mathbb E FH=\sum_T\mathbb E H_T^2$.

Let an overbar denote the empirical average over flippable starts in a tiling. Set averages to zero if $W=0$, when the matrices below carry zero weight. With $\mathbb E_n$ a fresh uniform choice of normal at one start, define $C_{ij}=\overline{\mathbb E_n X_i X_j}$. Then

$$
\mathbb E FH=(2/3)^6\mathbb E[W^3\operatorname{per} C]+O(V^2).
$$

Indeed after averaging over the three normals, we can include all ordered triples with replacement and divide by six. Only $O(V^2)$ bounded summands change, since a pair must be close. In the two permutation sums, each fixed first permutation gives the permanent after independent sampling of the rows from the empirical distribution.

For the second moment, let $z_i(c)$ count the plates normal to $i$ on this same transverse footprint in the two outer layers $c_i-1,c_i+2$. These counts in $\{0,1,2\}$ are known from the exterior. Define

$$
B_{ij}=\overline{\mathbb E_n
 [X_i X_j(1+z_n(1-2\mathbf1_{\{j=n\}}))]} .
$$

Then

$$
\mathbb E H^2=(2/3)^6\mathbb E[W^3\operatorname{per} B]+O(V^2).
$$

Here are the overlap details. For two triples to contribute, every cube in either must intersect one in the other. Otherwise resampling an isolated normal gives zero. Separation within each triple forces a unique matching because starts at distance at least three cannot both be within one of a common start. Only boundedly many partners are possible per triple. Discard first triples having any separation below five at total cost $O(V^2)$. For all others each matched choice can be made independently of the others' locations, preserving the required separation for the second triple.

Two distinct intersecting flippable cubes share whole plates, so must share a face with both normals perpendicular to it. Given the first triple flippable, each member of normal $n$ can match itself or any of $z_n$ adjacent cubes. A displacement reverses just sign $n$ in the matched row of the second permutation. Thus summing the partner choices gives exactly the factor in $B_{ij}$. The $z$ values are fixed when exposing the first triple's exterior. Averaging over its three normals and extending the ordered sum with replacement as before proves the formula, with no independence assumption on the empirical averages.

## Cancellation and comparison

Write $a_i=\overline{z_i}$ and $Z=\sum_i a_i$. For distinct $i,j,k$ direct averaging gives

$$
B_{ii}=d_i=2+(Z-5a_i)/3,\qquad
B_{ij}=\overline{s_i s_j(-1+(-2z_i+2z_j+z_k)/3)} .
$$

For $i\ne j$, the sum over flippable starts of $s_i s_j z_i\mathbf1_{\{n=i\}}$ vanishes identically. Each adjacent flippable pair along $i$ is counted once at each end with opposite signs. Thus

$$
W\,\overline{s_i s_j z_i}
=\sum_{\rm flippable} s_i s_j z_i(1-3\mathbf1_{\{n=i\}}).
$$

The right side has second moment $O(V)$. Each summand extended by zero is bounded, and for sufficiently separated starts the product has zero mean by exposing one cube, since even the other term's outer plates are unaffected. The same holds with $z_j$. Hence we can replace $B$ by the symmetric matrix $D$ with the same diagonal and off-diagonal entries

$$
D_{ij}=m_k=-\overline{s_i s_j(1-z_k/3)}
$$

at cost $O(V^{5/2})$ in the expected weighted permanent. Indeed the permanent is Lipschitz on bounded entries, $W^2\le V^2$, and the displayed centered sum has mean absolute value $O(\sqrt V)$.

Let $b_k=\overline{s_i s_j}$. The diagonal of $C$ is 2 and $C_{ij}=-b_k$ for positive $W$. As $|b_i|,|m_i|\le1$, three times the absolute product of either triple is at most its sum of squares by AM–GM. Therefore

$$
\operatorname{per} C=8+2\sum b_i^2-2\prod b_i
\ge8+(4/3)\sum b_i^2.
$$

At most one $d_i$ is negative. Two negatives would imply $5Z>12+2Z$, hence $Z>4$, which already forces all $d_i>0$ since $a_i\le2$. Thus $\prod d_i\le(2-2Z/9)^3$ by sign or AM–GM. The remaining permanent terms obey

$$
\begin{aligned}
\sum d_i m_i^2+2\prod m_i
&\le (8/3)\sum b_i^2+
\sum_i a_i\left[(16/9)|m_i|+2/3-(4/3)m_i^2\right]\\
&\le (8/3)\sum b_i^2+(34/27)Z .
\end{aligned}
$$

Indeed $|m_i+b_i|\le a_i/3$ implies $m_i^2-b_i^2\le2|m_i|a_i/3$, and each positive cross coefficient $\sum_{j\ne i} m_j^2/3$ is at most $2/3$. The bracket is maximized at $|m_i|=2/3$. On $[0,6]$ the convex cubic $(2-2Z/9)^3$ is bounded above by its chord $8-(104/81)Z$. Hence $\operatorname{per} D\le 2\operatorname{per} C-8$ whenever $W>0$.

Finally, $\mathbb E F^2\ge2\mathbb E FH-\mathbb E H^2\ge 8(2/3)^6\mathbb E W^3-O(V^{5/2})$. Jensen's inequality and the density estimate give the claim.

Run `python -I -B -X utf8 check.py` for exact local identities and constants. The asymptotic estimate uses the proof above.
