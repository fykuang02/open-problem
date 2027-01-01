# Extending the fourth field strip by a three-site estimate

The [main cooling proof](../h6/PROOF.md) and its [two refined corner bounds](../h6/peak.json) imply the following refinement for the same states and Hamiltonian, including every fixed pair of spin counts.
$$
 T\ge0.244707\quad\Longrightarrow\quad
 \big|\langle\Delta_x^\dagger\Delta_y\rangle\big|
 \le C(1+r)^{-0.2500002}.
$$
Here $r$ is the spatial separation and $C$ is uniform. Set $T_*=0.244707,\ t=0.245,\ u=0.319,\ \lambda=1.0000008$. Every decimal in an inequality denotes a rational number. The change is confined to $[T_*,t]$.

## 1. Why a different field boundary helps

At fixed $T$ in the lower interval, write $k_{i0},k_{i1}$ for the two endpoint costs in strip $i$, including the $(t-T)\gamma_i$ correction and both refinements of the base calculation. The left endpoint of strip 5 is more expensive than the right endpoint of strip 4 at the same field. We will allow strip 4 to cover an additional interval of the **common field**, leaving the spin imbalance unchanged.

Write $x=\mu_\uparrow,\ y=\mu_\downarrow$. The endpoint on the side $x-y=4$ moves from $(3.15,-0.85)$ to $(3.15+d,-0.85+d)$ with $d=647/10^6$. Reflect the same change in the other side of the strip. The old right endpoint of strip 5 has coordinates $(3.45,-0.55)$. Hence the new left cost for strip 5 is
$$
 k_{50}+(k_{51}-k_{50})d/0.30 .
$$
This holds by interpolation of the old identities, with their energy–entropy terms combined before invoking the test at the actual fields.

For a point in the extension of strip 4 let $0\le z\le d$ be the increase of the common field. Subtracting $(z,z)$ from the point places it on the old right boundary of strip 4. Denote that reference field by $\mu^0$. Use its identity with any requisite reflection and averaging. For an energy–entropy row let $P$ be the first vector, with its character projection and factor $1/\sqrt{|H_{\rm grp}|}$, and let $h=\pm1$ be its unit charge for the indicated spin, positive for annihilation. Since the charge coefficient is exact at the old vertices, passing to the actual field in the thermal expression adds $z h P^\dagger P$. The rounding error in the original expression at $t$ remains positive after multiplication by $T/t$. Thus, for a state $\omega$ satisfying the tests at its own temperature and fields,
$$
 \omega(Q)\le k_{41}+z\,\omega(Y),\qquad
 Y=\sum_{\rm rows}hP^\dagger P .
 \tag{1}
$$
This sign also follows by inserting $zY$ into the positive thermal expression on the right of the identity for $-Q$ and subtracting it back into the residual. Each product in $Y$ has spin at most one, so the signed spin projection leaves it unchanged. The reflection leaves the set of energy rows invariant up to spin relabeling. No spin invariance of $\omega$ is used.

## 2. Positive replacement of the derivative

The elementary inequality
$$
 Y\ \le\ Z=\sum_{h=1}\{P^\dagger,P\}
 \tag{2}
$$
costs no unknown constants. Indeed $Z-Y$ is the sum of the discarded negative-charge squares with sign changed and the reverse positive-charge squares. All first vectors in (2) are odd. The anticommutator of two of their monomials is zero on disjoint supports. Every retained union fits into a three-site line or a three-site right angle, as tested by the embedding algorithm.

In the pinned data the unprojected basis within block $b$ is $O_i$, and the coefficient in a first vector is an integer divided by $2^{34}$. Let $G_{ij}$ be the **integer** Gram matrix formed by adding the outer products of those first vectors, omitting the denominator, separately for each block and spin. Square symmetry of $\omega$ and the character property give each block's contribution to $\omega(Z)$ as
$$
 2^{-68}\sum_{i,j,g}G_{ij}\chi(g)
 \,\omega\big(O_i^\dagger g O_j+(g O_j)O_i^\dagger\big).
$$
The double sum in the character projections was reduced to one group sum by averaging the common transformation. This accounts for the group-size denominator. A down-spin block uses the spin-flipped polynomials with the same word order.

[field.py](field.py) forms both products in their original mode order, removes disjoint supports, and assigns the remaining words first to a three-site line if possible and otherwise to a three-site right angle. Its transformations are translations and signed permutations of the axes. [thermal.py](thermal.py) also averages a line word over all its fitting translations and reversals on that line. These preserve the expectation term by term. Hermitian parts are used after placement. In the resulting two real symmetric matrices $A$ and $B$ on six fermionic modes, the denominators are $12\cdot2^{69}$ and $2^{69}$. The factor two is for the Hermitian part, and 12 clears the line-placement averages. The direct Fock rule applies operators from right to left with the parity of occupied lower modes. Consequently
$$
 \omega(Z)=\omega(A)+\omega(B)
$$
where both local operators are embedded on the lattice. Separate spectral upper bounds may be added.

Already the diagonal plus absolute off-diagonal row sums of $A$ and $B$ give a total below $2.45514$. With $d=0.00030$ in §1 this proves the intermediate threshold $0.244709$ at the same exponent.

## 3. An extra on-site thermal inequality

Use the charge-one operator $X_\sigma=n_{0,-\sigma}c_{0,\sigma}$ and its scalar thermal test at argument $-1$. Write $D_0=n_{0\uparrow}n_{0\downarrow}$ and $n_0=n_{0\uparrow}+n_{0\downarrow}$. Direct mass is $D_0$ for each spin, reverse mass is $n_{0,-\sigma}-D_0$, and $e^{-1}<0.368$ by the degree-seven Taylor lower bound for $e$. Since $x+y\le2.30+2d<2.304$ in the extension, we may increase the sum of the two chemical coefficients to $2.304$. By the scalar tests their combined Hermitian expression $J$ satisfies $\omega(J)\ge0$ with
$$
 J=(2.304-16)D_0+0.368T(n_0-2D_0)
 +\operatorname{Herm}\sum_\sigma X_\sigma^\dagger[H_{\rm kin},X_\sigma].
$$
The on-site term uses $[8D,X_\sigma]=-8X_\sigma$. Direct expansion of the kinetic commutator gives
$$
 \sum_\sigma X_\sigma^\dagger[H_{\rm kin},X_\sigma]
 =2\sum_{\sigma,j\sim0} n_{0,-\sigma}c^\dagger_{0,\sigma}c_{j,\sigma}.
$$
Indeed the commutator with the annihilator gives one copy. The commutator with the opposite occupancy gives the second after multiplication by $X_\sigma^\dagger$ and exchanging the spin labels in the sum.

For the three-site line use the average of the diagonal term over all three sites. Represent the four oriented nearest neighbors in the last display by the four directed edges of the line, using translation and square symmetry. Taking Hermitian parts therefore gives one term for each **undirected** line bond $ij$ and spin,
$$
 (n_{i,-\sigma}+n_{j,-\sigma})
 (c^\dagger_{i,\sigma}c_{j,\sigma}+c^\dagger_{j,\sigma}c_{i,\sigma}).
$$
There is no further factor $1/4$ because the four neighbors were summed. Call the resulting line operator $J_{\rm line}$. [check_inputs.py](check_inputs.py) also builds this expression directly from $X^\dagger H X-X^\dagger X H$ and the two masses in all 64 occupations at both temperature endpoints. This guards the neighbor multiplicity and the fermion signs.

Since $\omega(J_{\rm line})\ge0$, (2) gives
$$
 \omega(Y)\le\omega(A+0.123J_{\rm line})+\omega(B).
$$
[verify_shift.py](verify_shift.py) checks exactly that
$$
 \lambda_{\max}(B)<0.0461,\qquad
 \lambda_{\max}(A+0.123J_{\rm line})<1.2458.
$$
It applies successive rational Schur complements to the proposed upper bound times the identity minus each matrix. All pivots must be positive. The second matrix is affine in $T$, so its two endpoint checks suffice. The sum is less than $1.2919$, and we use $1.292$ in (1).

## 4. Final inequalities

Replace $k_{41}$ by $k_{41}+1.292d$ as a uniform upper bound on the extension. No original portion of strip 4 is lost. Use the new left endpoint of strip 5 from §1. All remaining cells and the range $[t,u]$ are unchanged. At $T_*$ the new right cost of strip 4 is below $1.24628138$ and the left cost of strip 5 below $1.24628150$. The test value $16T_*/(3.14159266\lambda)$ is above $1.24628151$. The margin is small, which is why [the final check](verified.txt) uses exact fractions.

For strip 5 the interpolated bound is affine in the common field and in $T$. For the extension of strip 4, (1) is bounded by the old right cost plus $1.292d$ uniformly. Checking all field endpoints at both knots of each temperature interval therefore suffices. The band and quadrant argument of [the audit](AUDIT.md) gives the cover with the new shared boundary without extrapolating any squared Gram factor. Together with the base rotation and angular estimates this proves the stated refinement.
