# A low-temperature exclusion test for Bravais crystals with stealthy interactions

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-5434](https://openrsi.foundation/openrsi-physics/commons/p/PC-005434/) · Partial result · Expert review requested

## Result

At $\chi=0.80$ a configuration with almost all particles in sufficiently small **fixed** balls around distinct sites of a perfect FCC reference has exponentially small canonical probability. This holds even if a small positive fraction of particles can be anywhere. The comparison uses a BCC trial ensemble in the **same** periodic box. At $\chi=0.58$ I get a weaker exclusion of very tightly localized SC and BCC configurations against an FCC trial ensemble.

Here and below fix the reference orientation and allow arbitrary common translation. Use thermodynamic limits along expanding commensurate copies of a fixed primitive cell of the reference, then take temperature to zero. More precisely, for suitable constants $b,c>0$ and all sufficiently small fixed $T$, the event below has probability at most $\exp[-cN\log(1/T)]$ for all sufficiently large cells at that $T$.

| $\chi$ | Reference | Fraction matched to distinct sites, at least | Maximum distance for the matched particles |
|---|---|---|---|
| 0.80 | FCC | 0.9999 | $b$ |
| 0.58 | SC or BCC | 0.9999 | $bT^{0.21}$ |

There is also an exact leading free energy for a restricted ensemble. When **all** sites have a particle within $bT^{1/4}$, the leading configurational free energy per particle, measured above the common energy offset, is $A T\log(1/T)$ with

$$
 A=\frac{3+r}{4},\qquad
 r=\text{mean linearized rank per particle}.
$$

Thus the restricted ordering by increasing free energy at 0.58 is FCC, SC, BCC. At 0.80 it is BCC, FCC among those two. The restriction can change the ordering. In particular the test at 0.58 permits competing states with larger excursions. Even the fixed-radius exclusion at 0.80 leaves possibilities such as different Bravais cells, structures with a basis, unbounded domain size with changing registration, or a population of defects. It does not prove BCC equilibrium or locate a thermodynamic phase boundary.

## 1. Model and linearized rank

Choose density units so $\rho=1$, fix an energy unit, and put $V=N$. Subtract the configuration-independent constant. With an inessential positive coefficient absorbed into $T$, write the energy as

$$
 E=\|F\|^2,\qquad F_k=V^{-1/2}\sum_j e^{ik\cdot x_j},\qquad 0<|k|\le K.
$$

Use the real norm from summing over all signed wave vectors and $Z=(N!)^{-1}\int e^{-E/T}\,dx$. The following argument requires a strict gap $K<\min_{0\ne G\in\Lambda^*}|G|$ for each reference or trial lattice $\Lambda$. This is satisfied in the comparisons. At a perfect filling $x_j=R_j$ we have $F=0$. Write $D=F'(R)$ for the real derivative. Fold each constrained $k$ to $q$ modulo the primitive reciprocal lattice, so $k=q+G$. The unitary discrete Fourier transform on sites sends $D^*D$ into blocks

$$
 H(q)=\sum_{G:\ 0<|q+G|\le K}(q+G)(q+G)^t .
$$

Conjugate pairs of non-real Fourier coordinates represent two real copies of the same block. This counts three degrees of freedom per site including the uniform translations. The limiting mean rank $r$ is the integral of $\operatorname{rank}H(q)$ with normalized primitive reciprocal volume. Almost everywhere this rank is $\min(3,\nu(q))$, where $\nu$ counts the covering reciprocal balls. Indeed three collinear centers in a ball would require a diameter at least twice the shortest reciprocal spacing. For any two different centers, dependence occurs only on a line in $q$. For three noncollinear centers the exceptional set is a plane. Boundaries have zero volume.

For every $\eta>0$ one can therefore fix $\sigma>0$ so that at least $(r-\eta)N$ singular values of $D$ exceed $\sigma$ for large cells. For example approximate the indicator of positive eigenvalues from below by a continuous ramp vanishing up to $\sigma^2$, use ordinary Riemann sums away from the sphere boundaries, then send the ramp threshold to zero. No uniform gap in the nonzero spectrum is needed.

## 2. Size-independent control of the nonlinearity

Write $\|u\|_\infty=\max_j |u_j|$, and $\|u\|$ for the full Euclidean norm. For $\|u\|_\infty\le h\le1$,

$$
 \|F(R+u)-Du\|\le C h\|u\|,\qquad
 \|F'(R+u)-D\|_{\rm op}\le C h .
$$

For the degree $m$ term Fourier transform the tensor $u_j^{\otimes m}$ on the sites, contract each coefficient with $k^{\otimes m}$ and divide by $m!$. The number of aliases per $q$ is bounded by a constant $L$ independent of cell size. Parseval bounds the norm of this term by $\sqrt L K^m h^{m-1}\|u\|/m!$. In the derivative replace one factor by a test vector, gaining a factor $m$ and the same norm estimate with the test norm. Sum from $m=2$. The argument remains valid for uniformly small strains, with a bounded density factor, and for the derivative on any subset of sites if only those displacements are small. Contributions from the other sites are constant in this derivative.

## 3. A trial lower bound on the partition function

First take a perfect commensurate trial with $M$ sites, $M=V$. Integrate in balls of radius $h=bT^{1/4}$ at each site. Distinct labelings have disjoint interiors for small $T$, canceling the factorial. By section 2 we have $E\le C\|Du\|^2+CM T$ there. For any fixed $a>0$ the integral of $\exp(-aE/T)$ on this labeled product is bounded below by

$$
 e^{-C_a M}\det\!\left(C'_a D^*D/T + I/\sqrt{T}\right)^{-1/2}.
$$

The extra positive precision decreases the integrand, preserving the lower bound. Each Cartesian variance is at most $\sqrt T$. The probability of the inscribed coordinate box of half-width $bT^{1/4}/\sqrt3$ is at least a constant to the power $3M$ by the Gaussian rectangle inequality. To see the latter, condition on one coordinate. The probability of a symmetric convex box in the rest is even and log-concave as a function of that coordinate by the log-concavity of Gaussian marginals on convex sets (Prékopa's theorem). It decreases in the absolute coordinate, hence is positively correlated with the corresponding interval indicator. Iterate on the remaining marginal.

At fixed $T$ the normalized log determinant has a Riemann limit. Dividing that limit by $2\log(1/T)$ gives $(3+r)/4$ as $T\downarrow0$. Each positive eigenvalue contributes $1/2$ and each zero contributes $1/4$ by dominated convergence, since the eigenvalues are uniformly bounded. This proves the upper bound on the restricted free-energy coefficient.

### Using a different trial lattice in the same finite box

Write the reference cell matrix as $nP$ with $\det P=1$, $N=V=n^3$. For a desired trial matrix $B$ of determinant one, round every entry of $(n+C)B^{-1}P$ to the nearest integer to obtain $J_n$. For a sufficiently large fixed $C$, $M=\det J_n\ge N$ with $M-N=O(n^2)$, by the determinant expansion with bounded rounding error. The primitive trial matrix $B_n=nP J_n^{-1}$ tends to $B$, has $M$ sites in the box, and preserves the strict gap for large $n$.

Use the preceding trial bound for all $M$ sites with normalization $1/\sqrt V$. The extra factor $M/V$ in the blocks tends to one. The reduced reciprocal grids still give Riemann sums, since their fundamental mesh in primitive reciprocal coordinates is $O(1/n)$ and only finitely many sphere boundaries move by $o(1)$. Delete $M-N$ specified sites. The Fourier amplitude of those sites alone has squared norm at most $C'(M-N)$ uniformly in the balls. This follows by the same Parseval argument, now with a site mask multiplying every term including $m=0$. Hence $E_N\le 2 E_M+C''(M-N)$. Average over the dummy displacements in their balls. The labeled $N$-site integral is at least the trial integral for $a=2$ times

$$
  e^{-C''(M-N)/T}\operatorname{vol}(B_h)^{-(M-N)} .
$$

For fixed $T$ the log cost per particle tends to zero. Only the unrestricted partition function needs this comparison. It yields

$$
 \limsup_{T\downarrow0}\limsup_{n\to\infty}
 \frac{-\log Z}{N\log(1/T)}\le (3+r_{\rm trial})/4 .
$$

## 4. An upper bound allowing mismatches

Let $Z_{\rm match}$ count configurations matching at least $(1-\delta)N$ particles to different reference sites within $bT^\alpha$, $0\le\alpha\le1/4$. Fix a translation for now. Choose a positive threshold $\sigma$ as in section 1 and take $b$ sufficiently small that the derivative error in section 2 is below $\sigma/2$. Suppose $s\le\delta N$ unmatched particles have fixed, arbitrary positions. The remaining $d=3(N-s)$ coordinates retain at least

$$
  p=\max(0,\lfloor(r-\eta)N\rfloor-3s)
$$

singular directions with singular value at least $\sigma$, by intersecting the original high singular subspace with the retained coordinate space. Choose $p$ right singular directions of this restricted derivative and project the output to their left singular directions. With the complementary input coordinates fixed, this square map has derivative within $\sigma/2$ of a fixed matrix of least singular value at least $\sigma$. It is injective on the convex slice of the product of balls, by integrating the error along chords. Its absolute Jacobian is at least $(\sigma/2)^p$. The energy bounds the squared norm of the projected output from below, including any fixed offset from the unmatched particles. Changing variables therefore costs at most $(2\sqrt{\pi T}/\sigma)^p$ in the integral.

The complementary projection lies in a ball of dimension $d-p$ and radius $\sqrt N bT^\alpha$. Its volume is at most $e^{O(N)}T^{\alpha(d-p)}$, by the unit-ball volume formula even for small codimension. Choosing sites, labels and a matching, integrating the unmatched particles, and dividing by $N!$ gives at most

$$
 \binom Ns\, V^s/s! \le 2^N e^V .
$$

Taking a translation net of mesh $bT^\alpha$ changes the radius by a constant factor and has subexponential cardinality for fixed $T$. Decrease $b$ in advance to accommodate this. Thus, for each $\eta>0$ and sufficiently small $b$,

$$
 \liminf_{T\downarrow0}\liminf_{n\to\infty}
 \frac{-\log Z_{\rm match}}{N\log(1/T)}
 \ \ge\ 3\alpha+(1/2-\alpha)(r-\eta)-3\delta/2 .
$$

When $\alpha>0$ any fixed $b>0$ works by taking $T$ small. For $\alpha=1/4,\delta=0$ let $\eta\downarrow0$. Together with section 3 this proves the claimed coefficient, with equal iterated upper and lower limits and without assuming that the fixed-$T$ restricted pressure converges.

## 5. Certified comparisons

For a cubic conventional direct cell containing $m$ sites, use reciprocal units $2\pi/m^{1/3}$. The covering radius parameter is $R=(9m\chi/(2\pi))^{1/3}$. The centers in these units are integer triples, unrestricted for SC ($m=1$), of even sum for BCC ($m=2$), or of equal parity for FCC ($m=4$). A period-two cube and reflections in each axis reduce the normalized integral to $[0,1]^3$.

[check.py](check.py) gives the following outward enclosures with integer operations (see [output](check_output.txt), endpoints scaled there by a million).

| $\chi$ | SC rank | BCC rank | FCC rank |
|---|---|---|---|
| 0.58 | [2.830845, 2.837661] | [2.846373, 2.852681] | [2.793922, 2.800248] |
| 0.80 | inadmissible | [2.991433, 2.992111] | [2.996918, 2.997309] |

The program brackets $\pi$ between 3.141592653 and 3.141592654 and bounds $R^2$ by cubing rational endpoints. It checks $R$ is smaller than the shortest reciprocal spacing. Only centers in $\{-1,0,1,2\}^3$ can contribute since $R<2$. Subdivide the horizontal square into $384^2$ squares. Use each center's largest and smallest horizontal squared distances on a square for inner and outer vertical intervals, with outward integer square roots. Each nonempty interval touches the left or right end of $[0,1]$ since the center height is integral. Sort their lengths on each side decreasingly, padding with zeros. The integrated capped count along the vertical is

$$
 \sum_{j=1}^3 \min(1,L_j+R_{4-j}).
$$

Indeed the left intervals occupy slots from 1 up and the right intervals from 3 down. A slot contributes the union length. Lengths above one have no effect on the formula. Horizontal interchange symmetry halves the work.

At 0.80 the FCC lower bound from section 4 with $\alpha=0,\delta=10^{-4},\eta=0.0005$ is $1.498059$, above the BCC trial upper bound $1.49802775$. At 0.58 the worse of the SC and BCC lower bounds with $\alpha=0.21$ and the same $\delta,\eta$ is $1.45065005$, above the FCC upper bound $1.450062$. Strict gaps give the probability bounds. The exponents and mismatch tolerances here are sufficient choices.

## Context

[Zhang, Stillinger and Torquato, part I](https://arxiv.org/pdf/1508.04749) report the Wang–Landau comparison at 0.58 (Fig. 16 and surrounding discussion). [Part II](https://arxiv.org/pdf/1508.04728) uses Hessian nullity and a feasible-volume argument for stacked sliders versus crystals. The extra steps here are the uniform nonlinear bounds, a trial construction across different commensurabilities, and an upper bound that allows a fraction of arbitrary particles. The comparison concerns specified neighborhoods in the full canonical ensemble. It leaves open the relative weight of the rest of configuration space.
