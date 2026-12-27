# Pair and charge profiles without a charge homogeneity assumption

Here the Hamiltonian is always the original zero-field Hubbard model. This is an exact characterization of limiting **expectations** in the low-energy windows specified in [the main note](README.md). The upper inclusion holds for the original exact canonical ground states. The realization argument uses the width of the window and does not give the reverse inclusion for the ground space.

## 1. Statement

Use the density energy $e(u)$, pair maximum $m(u)$, supporting slope $\mu$ at $r=5/6$ and contact interval $C_\mu$ of [INFINITE](INFINITE.md). In particular $e(r)=e$ and $m(r)=m$. Define
$$
 \mathcal D=\{(u,b):u\in C_\mu,\ b\in\mathbb C,\ |b|\le m(u)\}.
$$
This is a compact convex set. Indeed it is exactly the image under $\omega\mapsto(\omega(n_0),\omega(\Delta_0))$ of the compact convex set of translation-invariant even minimizers of $\omega(h_0-\mu n_0)$. At each density gauge rotations and mixtures fill the disk. Spin averaging preserves this image. In particular $m(u)$ is concave on $C_\mu$.

Use normalized Lebesgue measure on the unit two-torus. An admissible profile consists of measurable functions $(u(x),b(x))$ with
$$
 (u(x),b(x))\in\mathcal D\ \text{almost everywhere},\qquad
 \int u=r.
$$
Write $\widehat b_j=\int e^{2\pi i j\cdot x} b(x)\,dx$ and similarly for $u$. Use the [charge modes](DISTANCE.md) $Z_L(j)$ and pair weights $P_L(j)$, with $j$ a fixed integer pair.

**Profile theorem.** Along any exact-count sequence with $\langle H/V\rangle\to e$, take simultaneous limits $p_j,z_j$ of $P_L(j),\langle Z_L(j)^\dagger Z_L(j)\rangle$ on all fixed indices, passing to a subsequence if necessary. There is a single probability law on admissible profiles such that
$$
 p_j=\mathbb E|\widehat b_j|^2,\qquad
 z_j=\mathbb E|\widehat u_j|^2 \qquad(j\in\mathbb Z^2). \tag{P1}
$$
Conversely, every such family is realized by **pure vectors** in each sequence of unperturbed exact-count windows $[E_0,E_0+w_L]$ with $L\ll w_L\ll V$. The resulting limits of the uniform pair weight and connected annular average are
$$
 p=p_0,\quad
 q=\sum_j w(j)p_j
   =\frac1d\,\mathbb E\int\!\!\int
   \mathbf1_{\{|x-y|_{\rm tor}\ge1/(2\sqrt2)\}}\,
   \overline{b(x)}b(y)\,dx\,dy,\qquad d=1-\pi/8 . \tag{P2}
$$
The same pure sequence realizes the expectations for all fixed indices. This does not require the observables to commute in finite volume.

For topology one may take the weak topology on a bounded ball of the real Hilbert space $L^2(\mathbb T^2;\mathbb R^3)$ with the complex coordinate split into two parts. The admissible set is convex and norm closed (use an almost-everywhere converging subsequence), hence weakly closed by separation. It is compact and metrizable there, as seen by taking coordinates in a countable orthonormal basis and using the uniform norm bound. Each Fourier coordinate is weakly continuous. Formula (P2) follows from [the uniform Fourier tail and normal subtraction](DISTANCE.md), and from Parseval applied to convolution with the even annulus indicator. The sum is absolutely convergent since $\sum_j p_j\le1$. Its tail is uniformly small by the decay of $w(j)$.

## 2. Deterministic first moments at minimum energy density

Consider any sequence of even states $\rho_L$ with mean density tending to $r$ and energy per site tending to $e$. No small variance is required in this step. Any simultaneous limits of their **first** moments of $B_{2\pi j/L},Z_L(j)$ are the corresponding Fourier coordinates of a single admissible profile. It suffices to show this for any specified finite list, and one may also use countably many by a diagonal subsequence.

For each dyadic partition of the unit torus, group the sites according to the cell containing $x/L$. Within each cell average the translated states as functionals of any fixed local observable centered at those sites, using the actual torus neighbors. Pass to a common subsequence for all dyadic cells and all local matrix units on nested boxes. Each cell limit is an even translation-invariant infinite-lattice state. Positivity and consistency pass to the limit, and shifting the cell by any fixed lattice step changes a vanishing fraction of its terms. The average of the cell values of $h_0-\mu n_0$ equals $e-\mu r$ in the limit, with cell areas as weights. No cell can be below this minimum, so all attain it.

At each dyadic depth the cell density and pair means thus define a step profile taking values in $\mathcal D$ with mean density $r$. Take a weak limit along increasing depths. For every fixed Fourier index, replacing the phase by its value at a cell corner costs at most a constant times $|j|_1$ times the cell side, uniformly in $L$ for these bounded observables. At fixed depth the resulting sums converge by construction. The same approximation for the step profiles proves the first-moment assertion after sending the depth to infinity. This argument uses successive limits and never treats a microscopic seam as an independent physical boundary.

## 3. From noncommuting modes to a probability law

Fix a finite list of indices. Measure in succession the real and imaginary quadratures of all its $B_{2\pi j/L}$ and $Z_L(j)$ with the Gaussian instruments in [LOCALIZATION, Section 2](LOCALIZATION.md), each of width $1/L$. All measured operators are even averages of bounded local terms with fixed support sizes and phase coefficients of modulus one. Their mutual commutators and those with $H/V$ and $N/V$ are $O(1/V)$ in norm by counting overlaps. The product rule gives the same bound for commutators with the squared moduli.

For this fixed finite list the unconditional changes in energy density and squared moduli are $O(1/L)$. In the final branches the mean squared deviation of each measured quadrature from **its own recorded value** is $O(1/L^2)$. Indeed its root mean square is $1/L$ immediately after measurement, and commuting through each subsequent isometry adds $O(1/L)$ by the integrated commutator estimate. The corresponding root mean square for $N/V-r$ starts at zero and is also $O(1/L)$ at the end. This uses initial exact counts. All statements hold for mixed input by purification. For each measured complex variable $C=X+iY$, the branch average of $\rho_z(C^\dagger C)-|\rho_z(C)|^2$ is $O(1/L^2)$ by the two variance bounds and $\|[X,Y]\|=O(1/V)$.

The branch mean densities tend to $r$ in probability. For **all** states on the torus one has
$$
 \rho(H/V-\mu N/V)\ \ge\ e-\mu r-o(1)
$$
uniformly. Otherwise parity and translation averaging and local compactness would contradict the infinite-volume minimum. The branch average of the left side tends to $e-\mu r$, so the branch energies per site tend to $e$ in probability as well. The evenness of input and branches follows from the fixed-count input and even instruments.

Consequently the vector of branch first moments on this list has distance tending to zero in probability from the compact image of admissible profiles. Otherwise one could choose a sequence of branches with the two mean errors tending to zero but a fixed positive distance from that image, contradicting Section 2. Taking squared moduli and averaging shows that the limiting vector of pair and charge weights on this finite list belongs to the compact convex hull of the corresponding profile values. This is an elementary finite-dimensional hull, so a finite probability law realizes the list. Exhaust the indices by increasing finite lists and take a weakly convergent subsequence of the laws on the compact metric profile space. Continuity of all individual Fourier coordinates gives (P1) for the resulting common law.

## 4. Attainment and the charge-constrained triangle

The cell averages of any admissible profile on a regular grid are admissible by convexity. Their Fourier coefficients at any finite list approach the original ones by the phase approximation in Section 2. Approximate the law on a finite list of squared moduli by a finite convex combination, then approximate each profile by such a grid. For fixed grid and fixed profiles use [PROFILE_RECOVERY, Sections 1–5](PROFILE_RECOVERY.md) to make pure window vectors with vanishing variance about each target. Their finite convex combination of expectations is realized by a pure superposition as proved in Section 6 there. That proof controls cross terms by the commutators in the full space, without assuming the compressed matrices commute. For a growing list and decreasing tolerance choose the grid and mixture first, then choose a threshold in $L$ above which their recovery errors meet that tolerance for all admissible sizes. Taking these thresholds strictly increasing yields one sequence realizing all limits. Equation (P2) follows as before. The diagonal procedure applied to one deterministic profile at a time preserves the vanishing mean-square errors for each fixed mode, by including those errors among the finitely many requirements at each stage.

If [the charge condition (5) of DISTANCE](DISTANCE.md) holds, then $\widehat u_j=0$ for all $j\ne0$ almost surely by (P1) and countability. Fourier completeness gives $u=r$ almost everywhere, hence $|b|\le m$. Parseval now gives $\sum_j p_j\le m^2$, recovering the original triangle. Constant $b=m$ and plane waves at the extremal indices realize its three vertices. The pure superposition construction preserves all limiting charge weights, giving a second derivation of the triangle independently of the extra charge projection in [DISTANCE](DISTANCE.md).

## 5. Bounds without a charge assumption

For every admissible profile,
$$
 \int |b|\le\int m(u)\le m .
$$
For the last inequality average the points $(u,m(u))$ in the compact convex set $\mathcal D$. The upper boundary function is upper semicontinuous, hence measurable. Write $D(x,y)$ for the annular indicator. The two disjoint parts with kernels $D$ and $1-D$ have sum of absolute integrals at most $(\int |b|)^2$. Taking the expectation in (P2) proves
$$
 |d q|+|p-d q|\le m^2,\qquad
 \frac{p-m^2}{2d}\le q\le\frac{p+m^2}{2d}. \tag{P3}
$$
In particular saturated $p=m^2$ forces $q\ge0$ even with phase separation.

[PACKING](PACKING.md) proves a separate bound independent of $p$. The maximum possible number of mutually distant points on the square torus is eight. The ordered probability of a distant pair of independent draws from any probability distribution is at most $7/8$. Apply this to density $|b|/\int |b|$ when the denominator is positive, with the zero case immediate. Therefore
$$
 |q|\le \frac{7}{8d}\,m^2 . \tag{P4}
$$
For a nonnegative limiting $q$ this implies $|\sqrt q-m|\le m$ since $7/(8d)<4$. No numerical value of $m$ is inferred. See [COROLLARY](COROLLARY.md) for the sharper saturation identity. The [integer checks](verify_profiles.py) test local algebra and finite constants. The compactness, measurement and attainment arguments are analytic.
