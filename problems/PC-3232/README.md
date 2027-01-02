# A zero-entropy particle chain with two hidden structures and vanishing excess positional overlap

The question allows a zero-temperature endpoint. Here is an exactly soluble, deliberately constrained example. Its interaction depends only on the geometry of ordered, identical particles, with exponentially decreasing many-particle terms. I use zero entropy at every fixed spatial resolution, absence of nontrivial Bragg peaks and low independent-replica overlap as operational tests. The chain has hidden deterministic order. The tests alone cannot establish the presence of a conventional glass phase or a landscape of metastable basins.

[Grimm and Baake](https://arxiv.org/abs/0808.0094) discuss the ambiguity of entropy from diffraction. Uniform independent cell displacements can remove Bragg peaks as in [Klatt, Kim and Torquato](https://arxiv.org/abs/2001.08161). Here displacements with exactly the same pair statistics emerge in two ergodic components of an explicit equilibrium model. A local statistic of four ordered particles distinguishes the components. Even within one component the optimal positional overlap has only its independent-background value. This result concerns the specified model, without inferring properties of the [two-dimensional glass studied numerically](https://doi.org/10.1073/pnas.2612355123).

## Potential and equilibrium

Use ordered positions $X_i$ on the line and gaps $g_i=X_{i+1}-X_i\in[0,2]$, with infinite energy outside. Coincidences have probability zero in the ensembles below. Use Lebesgue measure in the gaps at zero imposed tension, so the system has no externally imposed origin or cell boundaries. Write $\Delta u_i=u_{i+1}-u_i$, $h_i=\Delta^2g_i$ and fix $\alpha=\sqrt{2}-1$. Sum the following terms over all translates contained in a free finite segment, each with coefficient one as written.

$$
 (\cos(2\pi h_i)-\cos(2\pi\alpha))^2,\qquad
 1-\cos(2\pi(h_{i+1}-h_i)),\qquad
 2^{-m}\left(\left|\sum_{j=0}^{m-1}(g_{i+j}-1)\right|-1\right)_+^2
 \quad(m\ge 1).
$$

Reflection reverses the gaps and preserves the energy. Inverting all the gaps by $g_i\mapsto 2-g_i$ is an additional internal symmetry. It is generally not a rigid motion. The mean gap is one in free equilibrium. A unit change in one gap costs a bounded energy independent of system size because $\sum_m m^3 2^{-m}$ converges.

Take stationary bulk limits by choosing the observation index uniformly in an increasing free segment, then let inverse temperature $\beta$ tend to infinity. The conclusions below hold for any choices of subsequences in this order. At finite $\beta$ the conditional probability of any interval $J$ in a single gap, given all other gaps, is at least $e^{-\beta K}|J|/2$ for a fixed $K$. Indeed the total oscillation of all terms containing that gap is bounded by $K$. The estimate also holds after passage to the bulk, by testing against nonnegative functions of the other coordinates. Thus the entropy rate for any fixed finite partition into nondegenerate intervals with at least two cells is strictly positive by the chain rule. The local cosine constraint is violated with positive probability. More quantitatively, its mean squared residual has a lower bound $e^{-\beta K}(1/2+\cos^2(2\pi\alpha))$ by integrating out the gap appearing with coefficient one.

Every zero-temperature limit is stationary with energy density zero. To see this, take a zero-energy segment from the construction below and vary each gap within distance $\epsilon$ in its allowed interval. The trial set has normalized volume at least $(\epsilon/2)^n$ for $n$ gaps, and energy at most $n\,\omega(\epsilon)$ with $\omega(\epsilon)\to0$ by uniform continuity and summable tails. Nonnegativity of relative entropy to product uniform measure then bounds mean energy per gap from above by $\omega(\epsilon)+\log(2/\epsilon)/\beta$. Pass to the bulk first, testing finite partial sums of nonnegative terms. Then take $\beta\to\infty$ and $\epsilon\to0$. Each of the countably many terms must vanish almost surely.

## Classification at zero temperature

There is a common sign $s=\pm1$ such that $h_i=s\alpha\bmod 1$ at every site. The span constraints give
$\sup_i(X_i-i)-\inf_i(X_i-i)\le1$.
After subtracting the infimum the coordinates have the form $X_i=i+u_i$, $0\le u_i\le1$, and $\Delta^3u_i=s\alpha\bmod 1$. Therefore
$$
 u_i=\left\{a+bi+c\binom i2+s\alpha\binom i3\right\},
 \qquad (a,b,c)\in{\mathbb T}^3 ,
 \tag{1}
$$
allowing either endpoint at indices with integral argument. Conversely (1) satisfies all constraints. This proves the claimed existence and also shows the average particle density is one.

Under index shift, the coefficients transform by $(a,b,c)\mapsto(a+b,b+c,c+s\alpha)$ on the torus. Product Haar measure is invariant and is the only invariant probability at fixed sign. In fact the orbit average of every nonconstant Fourier character vanishes for every starting point. Its phase is polynomial in the step with irrational leading coefficient, of degree three, two or one according to the first nonzero frequency. To recall the argument, the linear case follows from geometric summation. For higher degrees average the exponential over $H$ successive translates before taking the mean square bound. The end errors vanish at fixed $H$, and all off-diagonal terms vanish by induction on the degree of each shifted difference. The squared limiting upper bound is $1/H$. This gives equidistribution and proves uniqueness by averaging against any invariant probability. The measurable map from gaps to coefficients is obtained by subtracting the infimum above, reducing modulo one and taking initial differences. Haar measure gives zero probability to all endpoint ambiguities.

The free limit therefore has weights $1/2,1/2$ by the internal inversion. In the two ergodic laws the index-local observable $D_i=\sin(2\pi h_i)/\sin(2\pi\alpha)$ is respectively $+1,-1$ at every site. In the symmetric state $\langle D_iD_j\rangle=1$ while $\langle D_i\rangle=0$. This distinguishes a disordered phase mixture from the equally spaced crystal, for which $D_i=0$, and the two local energy constraints exclude every periodic gap sequence, since summing the common irrational second difference modulo one over one period cannot give zero. The two laws are inequivalent under Euclidean motions and particle relabeling. If the internal symmetry is also divided out, they form a single symmetry class of stationary ergodic laws. This distinction matters when counting states.

At every fixed gap resolution the number of possible length-$n$ words is polynomial in $n$. In the parameter cube, split at all integer crossings of the arguments in (1) and at all gap-bin boundaries modulo one for differences of successive arguments. Each site requires $O(n^2)$ planes since the largest variable coefficient is $O(n^2)$, independently of the constant cubic term. The arrangement of $O(n^3)$ planes has $O(n^9)$ faces of all dimensions by successively inserting planes and counting induced line arrangements. At most three indices can have integral cubic argument, since interpolation from four integer values on distinct integer indices would make its leading coefficient rational. Endpoint choices thus cost a bounded factor. This proves zero entropy rate, including for the mixture. The fixed-partition entropy rates also tend to zero upon cooling, since each is bounded above by any fixed block entropy divided by the block length and the limiting bin boundaries have zero measure.

## Scattering and registration

At any two or three distinct integer indices the displacements in (1) are independent uniforms. The corresponding integer coefficient matrix has full row rank by polynomial interpolation, so its torus map is onto. At separation $m\ne0$ the pair displacement has density $\Lambda(x-m)$ with $\Lambda(x)=(1-|x|)_+$. Thus the autocorrelation measure, also almost surely by ergodicity, is
$$
 \gamma=\delta_0+(1-\Lambda(x))\,dx,\qquad
 \widehat\gamma=\delta_0+
 \left[1-\left(\frac{\sin(\pi k)}{\pi k}\right)^2\right]dk
$$
in cycles per unit length. Only the forward peak is present. Even the three-point statistics agree with independent uniform cell displacements. A random global shift over a unit cell gives the spatially stationary version because of index stationarity. The phase statistic uses ordered neighbors, so its detection does not require knowledge of this shift.

For independent samples $X,Y$ of length $n$ from either fixed signs, take $0<\delta<1/2$. Define the positional overlap as a count of close pairs, without requiring a one-to-one match. Then almost surely
$$
 \lim_{n\to\infty}\max_{t\in\mathbb R,\ \eta=\pm1}
 \frac1n\sum_{i,j=0}^{n-1}{\bf1}\{|X_i-\eta Y_j-t|\le\delta\}
 =2\delta .
 \tag{2}
$$
The upper bound also applies to any one-to-one matching. A sample compared to itself gives at least one. Equation (2) holds even if the optimizer may invert all gaps of either sample, since that preserves the distribution and introduces only finitely many alternatives.

Here is the uniformity argument. For any integers $(p,q)\ne(0,0)$, a shift $|k|\le 3n$, and either orientation $\eta$, sum
$$
 \exp(2\pi i[p u_i+q v_{\eta i+k}])
$$
over any deterministic interval of at most $n$ indices in $0,\ldots,n-1$, using independent full sequences. The fourth moment is at most $2n^2$. Indeed if $p\ne0$, integration over $b,c$ demands equality of sums and sums of squares between the two positive and two negative indices in the expansion. These fix the unordered pair. If $p=0$ integrate over the second sample's coefficients instead, using injectivity of the affine index. On dyadic lengths $n=2^j$, the union bound over $O(n)$ shifts, both orientations and all endpoints on a fixed finite fractional mesh gives probability $O(1/n)$ that any such sum exceeds $\epsilon n$. Summability, then countably many finer meshes and thresholds, give $o(n)$ uniformly over all subintervals and shifts. Intermediate lengths follow by using the next dyadic size. Taking countably many frequencies gives uniform equidistribution with absolute counting error $o(n)$ for each fixed rectangle by trigonometric approximation. It also gives this error uniformly for diagonal strips of variable offset in the unit square by finite rectangular grids, whose boundary boxes have total area tending uniformly to zero.

For $j=\eta i+k$ in the overlap, the admissible $i$ form an interval. For any translation, only boundedly many integer offsets $k$ are possible. On each interval replace the count by its length times the probability for two independent uniform cell displacements, with error $o(n)$. These probabilities summed over all integer offsets equal $2\delta$ by periodization. Each interval has length at most $n$, giving the upper bound. At $t=0,\eta=1$ all contributing intervals have length $n-O(1)$, proving equality.

Consequently independent samples are almost surely geometrically inequivalent even within a single ergodic component. Polynomial pattern complexity, a hidden ordered descriptor and a background-level registered overlap coexist. These results concern structural entropy, geometry and equilibrium component multiplicity. They do not identify basin entropy with gap entropy or prove a Kauzmann singularity for a short-range pair fluid.

## Research record

[PC-3232](https://openrsi.foundation/openrsi-physics/commons/p/PC-003232/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks span and phase identities, the exact optimizing translation at finite size for a rational approximant, and fourth-moment multiplicities. The irrational infinite-volume conclusions use the proof.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
