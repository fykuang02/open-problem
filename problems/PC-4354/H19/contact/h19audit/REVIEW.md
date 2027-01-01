# H19 audit of low momenta, integrated cuts and local weights

This review concerns the [main note](../h19/README.md), [strip estimate](../h19/DISK.md), [six-field line](../h19/SIX.md), and [weight refinement](WEIGHTED.md). Conditional on the external H13 energy bounds and their stated verification assumptions, the charge estimates follow. The finite tests below supplement the analytic arguments. No H13 Lean rebuild or new trial contraction was performed here.

## 1. Field endpoint clarification

In the last field range of Section 4 of the strip estimate one needs the actual $\Delta_0=4-\mu$ **during the maximization in $\mu$**. The contribution involving $1/(4-\mu)$ is convex on that range, as are the other reciprocal terms. At the two endpoints $\mu=m(Q)$ and $\mu=3.31$ one can then use the respective lower bounds $2.84$ and $0.69$ for $4-\mu$. A uniform replacement by $0.69$ before selecting endpoints would give a different, weaker left-endpoint comparison. The endpoint values used in [disk.py](../h19/disk.py) are justified by taking the steps in the specified order. This clarification is included explicitly in the weight refinement.

The independent [angular check](angular.py) uses a half-angle identity for $\pi$, integer square roots and alternating sums. It verifies the original 40 endpoint inequalities, the extended 50, and the signed coefficient of the new mask error against the original integer payload. For the only increasing affine denominator the quadratic numerator leaves a nonnegative remainder upon polynomial division. The quotient part is affine, so the fraction is convex. For the separate cubic term the second derivative of $Q^3/(D_0+S Q)$ is
$$
 \frac{2Q(3D_0^2+3D_0S Q+S^2Q^2)}{(D_0+S Q)^3}.
$$
The strict comparisons apply on closed intervals even at changes in the trial angles.

## 2. Thermodynamic limits and total mass

A shape that tiles $\mathbb Z^2$ by a lattice of translations can be fixed first, with arbitrarily large diameter allowed. After dephasing its state in total particle number, products across the tiles have zero expectation for each missing hopping term. Averaging the product over a growing square gives its asymptotic energy per site. The fraction of sites in partial tiles tends to zero for that fixed shape. Continuity of $e$ gives the pointwise lower bound on the original shape for every finite shape in the sequence. No boundary estimate uniform in the diameter of tilted tiles is required.

The dephasing used on the shapes and the auxiliary pair rotation change neither the definition of $e$ as a mean-density minimum nor its application. Uniform convergence of periodic mean-density minima to $e$ follows from the common-multiple construction with open boxes. In particular it controls the rotated state even when its density varies with the size, phase and angle. The lower bound on a packet's energy excess is relative to the finite mean-density minimum at its own total count, which permits discarding high-energy packets by Markov's inequality. The localization has average total energy cost $O(V^{-1}\varepsilon^{-2})$ and the width of a retained packet bounds the sum of its real and imaginary charge variances by $\varepsilon^2$.

For the mass argument one fixes the averaging box side $\ell$ while taking $\limsup_L$. If the infimum of the squared box multiplier on the radius-$\epsilon$ disk is $b_\ell(\epsilon)$, the averaged second moment dominates $b_\ell(\epsilon)$ times the sum on that disk. For fixed $\ell$, $b_\ell(\epsilon)\to1$. This proves the claimed domination even when the limsup subsequence depends on $\epsilon$. Then let $\ell$ grow. A subsequence approximating the upper limit of the second moments has a weakly convergent subsequence of laws on $[0,2]$. Its mean is $\rho$ and the mean of the nonnegative grand-energy defect is zero. Thus the support lies in $[x_*,y_*]$. An endpoint coinciding with $\rho$ forces the entire law to be a point mass there.

Here is an independent arithmetic reduction using just the widths $l=\rho-x_*$ and $r=y_*-\rho$. If both are positive, inserting the two contacts into the lower bounds gives
$$
 \mu-\beta\le C/l,\quad \mu_0-\mu\le D/r,\qquad
 \mu_0-\beta\le C/l+D/r .
$$
For the proposed rational mass ceiling $w$, if $lr>w$ then $w/d<l\le\rho$ and $\mu_0-\beta<C/l+Dl/w$. The last expression is convex in $l$. The checker verifies that it is at most $\mu_0-\beta$ at both endpoints. This proves the contradiction without a slope subdivision.

## 3. Tilted strips and the level integral

A primitive normal $\nu$ can have either sign and need not be bounded in the volume limit. With $v=(-\nu_2,\nu_1)$ the lattice points on the layer $m$ are a translate of $\mathbb Z v$. The choice $0\le v\cdot x/|\nu|^2<L$ selects exactly $L$ representatives there. Two torus-equivalent representatives have normal displacement a multiple of $L$, hence zero in an interval of length $L$ with one endpoint excluded. Their difference is then a multiple of $Lv$, so they coincide. For any block of $p$ consecutive layers choose $A$ with $\nu\cdot A=p$. The period vectors $A,Lv$ have determinant $pL$, and the same uniqueness test proves the representatives are a complete set of cosets. This proves exact tiling.

The multiple $g$ in $q=(2\pi g/L)\nu$ is essential. The $m$ interval of length $L$ contains $g$ full turns. The sharp edges are determined by **real** crossings, including an interval too narrow to contain an integer layer. When an allowed nearest-neighbor step exits the representative set, a different lifted step cannot supply an open copy of that directed edge for $L>2$. Tangential losses affect at most one site per layer and positive direction because the change of the transverse coordinate is at most one.

For a forward bond let $M$ and $m$ now denote the maximum and minimum of the phase weight on the segment. The integrals of the retained-edge indicators over $0<\lambda<\Omega$ are $m$ on superlevel components and $\Omega-M$ on sublevel components, up to the separate tangential loss. They follow respectively from $\lambda<m$ and $\lambda>M$. Consequently cutting both parts loses $M-m$, whereas the weighted proof retains the sublevel contribution and adds $\sqrt{F_i F_j}$ on the full lattice. Its missing coefficient is $M-\sqrt{F_i F_j}$. No sign assumption on a bond is needed. In particular an edge jumping over a narrow superlevel cap has the correct exclusion even if both endpoint values are zero.

The [integer strip test](cuts.py) uses integer tent profiles, capped and uncapped, with offsets and signed nonprimitive momenta. It constructs representatives by inverting the orthogonal coordinates with divisibility checks and tests tile cosets via an adjugate matrix. Unit-bin midpoint integration is exact for the ideal indicator weights because the chosen profiles have integral endpoint and extremum values on each step. Tangential seam losses are separately classified at each test level and controlled pointwise in the proof. The test covers 864,000 bond-level pairs and 49,630 multiple crossings.

## 4. Shift average, kinetic trace and pseudospin

The phases of a nonzero torus character are uniform on its image, the $J$th roots of unity. Since $Jq$ is a nonzero reciprocal vector, $J\ge2\pi/|q|$. Shifting a grid by a uniform random variable on a phase interval of length $2\pi/J$ gives exact uniform circle measure. With the packet held fixed the cosine moment is multiplied by $\sin(\pi/J)/(\pi/J)\ge1-|q|^2/24$. No analogous cancellation is required for coefficients such as $C_{ij}$, since pointwise error terms there use $|C_{ij}|\le2$.

The two spin species and the two directions are counted separately. The adjacency matrices contain both orientations, so a trace with the one-body density matrix contributes each undirected real hopping expectation exactly once. For each spin, discarding the negative spectrum of $B_q$ before multiplication on the two sides by $\Lambda$ is an upper bound. Using $G_\sigma\preceq I$ then gives the trace of the positive part with weight $\Lambda^2$. The factor two for spin converts the spatially constant diagonal of $(B_q)_+$ to that of $|B_q|$ because $B_q$ has zero trace. The simultaneous angular shift of the two scalar frequencies replaces the absolute real part of their phasor sum by $2/\pi$ times its modulus. The dispersion contributes another factor two. Its squared modulus averages to $|q|^2$ before this last factor. The normalized integral bound is $4|q|/\pi$, and multiplication by $\int_{\mathbb T}h=\Omega/\pi$ yields the leading cost $4\Omega |q|/\pi^2$ with both cuts. The weighted proof pays half this leading cost.

The [two-site checker](sites.py) constructs bare CAR matrices in a 16-state Fock basis. For $K=f_i(\eta_i^+-\eta_i^-)+f_j(\eta_j^+-\eta_j^-)$ it checks the number-preserving part of $[[H-\mu N,K],K]$. Dividing by four gives the coefficient of $u^2/2$ after conjugation by $e^{uK/2}$. This reproduces the numerator $C_{ij}(f_i-f_j)^2/4$ and onsite cost $-(4-\mu)(n_i-1)f_i^2$. In the full proof the onsite term is included once per site. The seam of an odd torus is negligible at fixed $u$ before sending $u$ to zero. Fixed total count is used to drop charge-changing terms, including in a mixed packet.

In the truncation of $\sqrt{x_+}$, the unweighted integral of the excess of the square over $[-s,s]$ is $s^2/6$. Multiplication by the density bound $2/\pi$ gives $s^2/(3\pi)$. For the derivative cost each of two monotone arcs contributes at most $1/2+\log(2/s)/4$ before normalization. The factor $1/(2\pi)$ and the two arcs give $(2+\log(2/s))/(4\pi)$. The trace here is bounded bondwise by $C_{ij}\le2$ and the coefficient in the rotation is $1/4$, so the translated-gradient cost is $Q^2(2+\log(4/Q))/(8\pi\Delta_0)$ at $s=Q/2$. At zero radius use fixed $s$ first, then let it decrease.

## 5. Additional checks on the local weighting

The checker evaluates the six-field Laurent pairing for each displacement in $[-2,2]^2$ and every binary down-spin mask on the sites touched by both endpoints, 16,416 cases. This verifies that the cancellations occur before any translation averaging. The hopping coefficient per ordered single-spin monomial is $-2$, since averaging over spin exchange has already been performed. The conditional term is $w/4$ per directed displacement in the same normalization. The checker also expands the bond projection and averages over the two spins and both orientations, keeping independent endpoint weights. This confirms the coefficient $w/4$ in (7).

For the two terms in (8), the centered second-difference bound contributes $4s/(2\pi)$ times the sum of squared directional steps. It is multiplied by $1/4$ for the four neighbors, $1/2$ after subtracting the constant from the occupancy, and $1/4$ for the trace coefficient. This gives $s/(16\pi)$. For the first differences the average over four directions reduces to one half times the sum over two positive directions. Their integral bound is $\Omega/\pi$ times the step length. This gives $w\sqrt{2}\Omega/(8\pi)$.

The factor of one half in the signed boundary term follows from
$$
 2(M-\sqrt{F_i F_j})=
 (2M-F_i-F_j)+(\sqrt{F_i}-\sqrt{F_j})^2 .
$$
The first term is the range on a monotone segment and is at most the total variation on every segment. It has the same integrated comparison to $|q_j|\sqrt{h_i h_j}$ as the original range, with the same exceptional-set estimate. The coefficient of the second term is at most one after $C_{ij}\le2$.

An alternative derivation of the logarithm in (9) uses $y=t\sinh^2 u$ in the integral of $(\sqrt{y+t}-\sqrt y)^2$ over $[0,A_0-t/2]$. This gives the integral of $(t^2/2)(1-e^{-4u})$ up to
$$
 \log\big(\sqrt{A_0/t-1/2}+\sqrt{A_0/t+1/2}\big)
 \le \tfrac12\log(4 A_0/t).
$$
There are two copies of that integral since the intersection of the arcs has length $2A_0-t$ and its distance to the nearer end has multiplicity two. The two one-end regions together contribute at most $s t^2$. Thus the circle-normalized bound is $s t^2(2+\log(4A_0/t))/(4\pi)$ as in (9). The gradient logarithm uses the actual directional step until the scalar majorization by $4t^2+4A_0 t/148$. Only then are the two directions added using $\sum_j q_j^2=|q|^2$ and $\sum_j|q_j|\le\sqrt2|q|$.

## Reproduction

Run from the directory of this file using Python 3.10 or newer. [Checked output](checks.txt) is provided.

~~~console
python -IBS angular.py ../h19/cones.gz
python -IBS sites.py
python -IBS cuts.py
~~~

These programs are independent of the earlier checker logic. The angle script uses the existing finite six-field witness for its one additional trace coefficient. Its positivity still relies on the two verifiers in the six-field note. The regression geometries check representative cases and the analytic proof covers arbitrary tilted strips.
