# A fixed interaction geometry prescribing a contour-width power at all late times

**PC-8329, conditional partial result in either dimension.** Assume a spin Hamiltonian in the question has a single ballistic crossover with width $o(t^\alpha)$ on a chosen ray in the precise sense below, for some $0<\alpha<1$. A single fixed finite-range rearrangement then has two fixed contours separated by
$$
                           \Theta(t^\alpha)
$$
at **every sufficiently late time** on that ray, with the same finite-volume spectra on corresponding volumes. With a mild extra control of the seed position there is also an exact coefficient for the temporal mean.

[Qian and Yu #4324](https://github.com/OpenRSI-Foundation/physics-commons/issues/4324) give a subsequence obstruction for one of four arrangements. I use their spin reassignment, ray alignment and unequal-weight probe idea. Their [three passages](https://github.com/QingyunQian/OpenProblemHunter/blob/aebd1e7facc36596959657e092ca30c4d2be49b6/problems/PC-008329-front-geometry/proof.md) bring the contours close at block interfaces. The improvement uses overlapping sweeps with **exactly five visits to each column**, protecting the width also at all interfaces. The power is freely selectable above the seed width power. No independent copies of the dynamics are needed.

## Assumptions and observable

Write the ray as $(s,h(s))$, $h(s)=\lfloor bs\rfloor$ componentwise, with bounded real transverse slope vector $b$. Use a norm-at-most-one local Hermitian $W$ at the origin and a single-spin Hermitian $V$ of norm at most one at the ray sites. Suppose the normalized squared commutator lies above $c>0$ behind $R(t)-w(t)$ and below $\eta$ ahead of $R(t)+w(t)$ in a fixed fractional neighborhood of the front $R(t)=vt+o(t)$, $v>0$, with $w(t)=o(t^\alpha)$. We need this for a fixed sufficiently small $\eta$ specified below, with $c\le4$. This applies in particular to a conventional scrambling front with nonzero interior, arbitrarily small exterior and the proposed KPZ width at every fixed pair of such levels, choosing $\alpha$ greater than the predicted power. Width is measured between the two levels in the crossover. Where position is ambiguous, use the outermost crossing of each level in that neighborhood, linearly interpolating between adjacent ray samples.

## The walk assigning columns

Choose positive integer block lengths
$$
 m_j=\lceil(j+1)^{\alpha/(1-\alpha)}\rceil,\qquad
 a_j=\sum_{k<j}m_k,\qquad j\ge0.
$$
Read the new column index $u$ in order of increasing **old** first coordinate $s=0,1,\ldots$ by the following infinite list, with integer half-open intervals. Begin with $[0,a_1)$ forward then reversed, then $[0,a_2)$ forward then reversed. Thereafter for each $j=0,1,\ldots$ read
$$
            [a_j,a_{j+3})\text{ forward},\qquad
            [a_{j+1},a_{j+3})\text{ reversed}.
$$
Consecutive entries differ by at most one. Block $j\ge2$ occurs in three forward and two reverse sweeps. The initial pairs supply the four and two missing visits for blocks zero and one. For $s<0$ use standard groups of five with $u=\lfloor s/5\rfloor$.

Use visit order as a register index at each new column. Send $(s,z)$ to this register at $(u,z-h(s)+h(u))$. This is a bijection of spin factors with exactly five per new site. Unit steps have uniformly bounded images, hence the conjugated Hamiltonian is time independent, bounded in incident strength and finite range. The original interaction graph at the spin-factor level is unchanged, with identical normalized traces by finite permutation on corresponding finite volumes. Infinite-volume dynamics on the local probes agrees by finite-range locality. Nonintegrability in the spectral sense is inherited. The inverse bijection is not uniformly local. This last feature would be forbidden under a stronger hypothesis of homogeneous or uniformly well-connected geometry.

Write $F(u),G(u)$ for first and last old coordinates visiting $u$. They increase strictly on the positive tail. The starting old time of sweep $j$ is exactly $T_j=5a_j+4m_j+2m_{j+1}$ by counting. Therefore for $u=a_j+k$, $0\le k<m_j$, $j\ge2$,
$$
 F(u)=T_{j-2}+a_j-a_{j-2}+k,\qquad G(u)=T_j+k.
$$
The adjacent lengths have ratio tending to one and $m_j\sim K u^\alpha$ with $K=(1-\alpha)^{-\alpha}$ by summing powers. Uniformly in $k$,
$$
 F(u)=5u-2m_j-4k+o(m_j),\qquad
 G(u)=5u+6m_j-4k+o(m_j).                         \tag{1}
$$
In particular the two offsets from $5u$ have opposite signs and magnitude between $(2-o(1))m_j$ and $(6+o(1))m_j$. This is the interface property.

## From the walk to widths

At each new ray point use the same local observable $aV_{\rm first}+V_{\rm last}$ with $a=\sqrt c/8$, where the first and last registers correspond exactly to old ray points $F(u),G(u)$. Put $\eta=a^2c/64$ or smaller. Use levels $\ell=a^2 c/4$, $H=c/4$. Dividing the observable by $1+a$ is harmless if both levels are divided by $(1+a)^2$.

For the unscaled probe, write $C'$ for the new squared commutator. Its square root is the norm of a sum. When both points are behind, $\sqrt{C'}\ge\sqrt c-2a>\sqrt H$. When both are ahead, $\sqrt{C'}\le(1+a)\sqrt\eta<\sqrt\ell$. When the first is behind and the last ahead, $\sqrt{C'}$ is between $a\sqrt c-\sqrt\eta$ and $2a+\sqrt\eta$, strictly between $\sqrt\ell$ and $\sqrt H$. This uses no decorrelation assumption. Even when the first is in transition, if the last is ahead then $C'<H$. Similarly whenever the last is behind we have $C'>H$ regardless of the first.

Let $f(y)=\#\{u\ge0:F(u)<y\}$ and define $g$ similarly for $G$. Both inverse counts change by at most $|y-y'|+1$ over a change of threshold since the coordinates are distinct integers. All $H$ crossings are thus within $O(w+1)$ of $g(R)$. At any point near the last register's transition the first is already behind by (1), but an $\ell$ crossing there cannot be excluded by triangle inequality alone. Accordingly use the **outer boundary of the region above $\ell$**, i.e. the last $\ell$ crossing in the crossover towards the exterior. It is within $O(w+1)$ of $f(R)$, since throughout the interval with the first behind and the last ahead the signal exceeds $\ell$. For the $H$ level use the same convention. This specifies the standard outer contour even if the crossover has local dips.

If non-Hermitian probes are permitted, replacing $a$ by $ia$ makes the squared norm exactly the sum of the two squared contributions, since the Hilbert–Schmidt product of two anti-Hermitian commutators is real. Then every $\ell$ crossing in the crossover is within $O(w+1)$ of $f(R)$ as well.

Consequently the width is
$$
                       f(R)-g(R)+O(w+1).                         \tag{2}
$$
Taking $M=K(R/5)^\alpha$, (1) forces $F(u)<R<G(u)$ for every $|u-R/5|\le M/5$ at large times, and this inequality is impossible for $|u-R/5|\ge2M$. Indeed in the relevant interval $u\sim R/5$ by (1), so all $m_j\sim M$ there. The new speed is $v/5$ in ray steps and (2) has the claimed power. No bound on $R-vt$ beyond $o(t)$ enters this proof.

## A mean coefficient

If also $R(t)=vt+o(t^\alpha)$, let $W'(t)$ denote the width in (2). The inverse count estimate permits replacing $R(t)$ by $vt$ with error $o(t^\alpha)$. For $Y=vT$ the integral of $f(y)-g(y)$ from zero to $Y$ is the sum over $u$ of lengths of $[F(u),G(u)]$ clipped to $[0,Y]$. By (1), replacing these by the full lengths for $u<Y/5$ and zero otherwise costs $O(Y^{2\alpha}+1)$, since only $O(Y^\alpha+1)$ columns near the endpoint can differ. The lengths are asymptotic to $8K u^\alpha$. Thus
$$
 \lim_{T\to\infty} T^{-1-\alpha}\int_0^T W'(t)\,dt
          =\frac{8K v^\alpha}{(1+\alpha)5^{1+\alpha}}.
$$
Early widths may be assigned any bounded values.

The construction leaves the homogeneous Hamiltonian question and existence of a suitable microscopic seed open. For context see [Nahum, Vijay and Haah](https://arxiv.org/abs/1705.08975) and [Xu and Swingle](https://arxiv.org/abs/2202.07060). Run `python -I -B check.py` with standard Python for the overlapping visits, interface margins and inverse-area count.
