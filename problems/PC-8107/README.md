# PC-8107 · A multiplicity obstruction to the proposed translation-twisted current

**Result.** A spin-one current ending the order-three translation line would require either an ordinary untwisted weight-one current, or a pair of charged Heisenberg oscillators after gauging translation. In the second case there must be **at least four independent states of weight three in the ordinary equal-boundary strip** and **at least two states of weight two in the ordinary mixed strip**. These are tests in different spectra. Neither requires identifying a velocity, assuming a torus realization, or extrapolating a single nearly integral weight.

Applied with the charge interpretation below, the low ranks in [Numasawa, De Vos, Watanabe and Ueda, Tables I and II](https://arxiv.org/pdf/2611.26257) fail both multiplicity tests by large margins. There is a separate obstruction for the particular $\rho_-$ assignment of [Huang et al., Fig. 7](https://arxiv.org/pdf/2110.03008). It requires simultaneous weight-one states in **all three** noninvertible mixed strips. I obtain a conditional exclusion and a test of the boundary interpretation. No controlled error bound on the measured strip spectra is known here. In particular neither a current nor its rigorous absence in the actual lattice limit follows just from the reported $0.990$.

## 1. Which strip has to contain a defect current?

Assume the scaling theory is a compact unitary bosonic CFT with unique vacuum and a genuine internal order-three translation line $t$. Assume ordinary conformal boundaries with a discrete open spectrum and the usual cutting and sewing of topological defects. Denote by $\mathcal H_b$ the circle with one simple defect $b$ and by $\mathcal B(A,bA)$ the open states changing boundary $A$ to the boundary obtained by fusing $b$ onto $A$. For any positive integer $n$,
$$
 \dim \mathcal B(A,bA)_{n}
 \ \ge\ \dim(\mathcal H_b)_{n,0}. \tag{1}
$$
Orientation can replace $b$ by its dual. There is an analogous bound for the other chirality. We use these one at a time, without adding the two right sides. For the noninvertible version the left side includes the whole fused boundary and its multiplicities.

Here is the argument behind (1). Insert a holomorphic endpoint and its adjoint in a half-plane with boundary $A$, joining them by their topological segment. The conjugate insertion is on the reversed line. A state of right weight zero has null $\bar L_{-1}$ by unitarity, hence matrix elements are holomorphic away from the other insertions. Move the segment freely with the endpoints. For a basis of fields at fixed weight $n$, holomorphicity, real translations and dilations fix the two-point matrix to a constant matrix times $(z_1-z_2)^{-2n}$. The coefficient is the plane matrix, by the short-segment identity term in the OPE and normalization by the boundary vacuum. Reflection positivity makes its rank the full dimension. This argument also works for descendants at a fixed grade.

Slide the segment parallel and adjacent to the boundary. In the boundary expansion of each endpoint a term with boundary weight $h'$ starts with power $y^{h'-n}$ at distance $y$. A first nonzero lower power is impossible by holomorphicity, or by finite two-point norm and reflection positivity after taking adjoints. Taking the limit gives an endpoint on the fused interval of boundary $bA$. All weights above $n$ vanish from this limit. The nondegenerate two-point matrix survives, giving the injection. In a folded picture the segment fuses onto just the interval between the change operators. No boundary preserving the current algebra was required. There is no reverse implication from an open state to a chiral bulk defect endpoint.

For the physical comparison I use the following **dictionary as a hypothesis**. The trimer boundary flows to a simple $A$ and its translate to $tA$. The label $x$ on a strip records an additional Haagerup line ending on the boundary interval, i.e. the strips are $\mathcal B(A,xA)$ and $\mathcal B(A,xtA)$, up to orientation. In particular the column $1$ is the strip with no extra line. This is the interpretation obtained by carrying the total anyon through a cut as a line and fusing it onto one side. It requires that the lattice projection and the continuum line fusion describe the same unprojected strip for that pair of physical boundaries. If the measured columns are instead partial projections of a strip, one must reconstruct the unprojected multiplicities before using (1). An independent check would compare the annulus with a spatial line $x$ in the crossed channel against this open column, including the location and multiplicity of the identity. Equality of a few fitted numbers is insufficient for this check.

## 2. A necessary untwisted tower and a necessary twisted tower

Suppose $\mathcal H_t$ contains a holomorphic weight-one field $J$. By the cyclic spin selection rule of [Lin and Shao, Eq. (2.6)](https://arxiv.org/pdf/2101.08343), the anomaly $k\in\mathbb Z_3$ would give spin in $k/9+\mathbb Z/3$. Thus $k=0$. In a nonanomalous cyclic orbifold, the action of the generating symmetry in its own twisted sector is a turn around the circle, up to orientation. The integral spin state survives projection. There is no cyclic discrete torsion ambiguity. I use the usual bosonic orbifold with one vacuum. Its sectors are
$$
 \mathcal H_{\mathrm{orb}}=\bigoplus_{j=0}^2(\mathcal H_{t^j})^{\mathbb Z_3},
 \qquad \widehat t=\exp(2\pi i j/3)\quad\text{on summand }j.
$$
Thus $J$ becomes an ordinary current of dual charge $1$, and its nonzero adjoint $J^\dagger$ has dual charge $2$, **of the same chirality**. A neutral holomorphic current of the orbifold is already an ordinary untwisted current of the original theory and contributes weight one in $\mathcal B(A,A)$ by (1).

Suppose there is no such neutral current. The simple pole in $J J^\dagger$ vanishes because it would be a neutral current. The simple poles in $J J$ and $J^\dagger J^\dagger$ vanish by antisymmetry of the current Lie bracket. Their double poles vanish by dual charge, while the mixed double pole is strictly positive by unitarity after normalization. Higher poles are impossible. Consequently the modes generate the rank-two Heisenberg algebra in a complex basis,
$$
 [J_m,J^\dagger_n]=m\delta_{m+n,0},\qquad
 [J_m,J_n]=[J^\dagger_m,J^\dagger_n]=0 .
$$
All its creation monomials on the vacuum are independent by the positive oscillator Gram matrix. They are holomorphic states even when there are more degrees of freedom in the orbifold. Their generating function with $u^3=1$ is
$$
 \prod_{r\ge1}\frac1{(1-u z^r)(1-u^2 z^r)}
   =\sum_{n\ge0}\sum_{j=0}^2 a_{n,j}z^n u^j .
$$
The double grading is important. The neutral states belong to the untwisted original theory and the charge-one and charge-two states to the two translation twists. By (1) the $a_{n,j}$ give lower bounds on ordinary open multiplicities.

| Grade $n$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $A,A$ | 1 | 0 | 1 | 4 | 6 | 12 | 23 |
| $A,tA$ or $A,t^2A$ | 0 | 1 | 2 | 3 | 7 | 12 | 21 |

For example at grade three the neutral monomials are the cubes of either current at mode $-1$ and the two products with opposite charges at modes $-1,-2$. Their squared norms are $6,6,2,2$. In the mixed strip the charge-one states at grade two come from $J_{-2}$ and $(J^\dagger_{-1})^2$, each of squared norm two. Counting only one descendant of a putative weight-one primary would miss the second state.

There is a central-charge test as well. The stress tensor of these oscillators has central charge two. Since the currents are weight-one primaries, the difference with the full stress tensor commutes with them and generates a unitary Virasoro algebra of central charge $z=c-2$. Its level-two vacuum norm gives $z\ge0$. On the grade-six vacuum descendants with partitions $(6),(4,2),(3,3),(2,2,2)$, the Gram determinant from the Virasoro commutators is
$$
 \frac34 z^4(2z-1)(5z+22)^2(7z+68).
$$
Therefore under the no-neutral-current hypothesis the twisted current requires either $c=2$ or $c\ge5/2$. Values slightly above two in short runs cannot be treated as reliable exclusions of exactly two.

## 3. Comparison independent of the near-one noninvertible level

Assume the bare-column dictionary in §1. Compare sorted open levels with the lower bounds of §2, allowing extra states. The bare equal-boundary column of Table I starts at zero then two, giving no weight-one state unless a level is missing or the error reaches one. In this column the sixth reported level is $3.751$. The oscillator bound requires at least six levels through weight three, giving a **minimum maximum error of 0.751** under complete low-level counting. Through weight four the twelfth level gives $0.756$. Some of these higher levels have explicit numerical convergence flags in the source.

The bare mixed column of Table II provides a lower-grade test. There must be at least three states through weight two. The third reported weight is $2.921$, so at least one discrepancy must reach **0.921**. The charge-one and charge-two bounds coincide, hence orientation cannot remove it. These inequalities use the normalization of the reported tables, including their choice of stress-tensor level. They assume the measured ranks include all low states with multiplicity. They are constraints on how much would have to change, not statistical error estimates.

## 4. Why the noninvertible label matters

There is a separate test for the neutral $\rho_-$ assignment of the periodic candidate. Assume the emergent translation line commutes coherently with the Haagerup category, so its defect Hilbert spaces carry the same Haagerup tube algebra, with no mixed modification. On spaces with a fixed translation seam take the direct sum over added lines $x$. The tubes commute with both Virasoro algebras. By [Lin, Okada, Seifnashri and Tachikawa, §4.4.3, Eq. (4.49)](https://doi.org/10.1007/JHEP03(2023)094) the simple tube representation with $\alpha=1$, $\rho=(3-\sqrt{13})/2$ in its unit component is $\pi_1$, with underlying object
$$
 F(\pi_1)=1\oplus\rho\oplus\alpha\rho\oplus\alpha^2\rho .
$$
Thus a current of this assignment has partners at the *same* weights in all four indicated defect Hilbert spaces. Equation (1) requires a weight-one state in each corresponding mixed column. Even without the tube assignment, a genuinely chiral endpoint on $\alpha^2\rho\,t$ would have partners on $\rho\,t$ and $\alpha\rho\,t$ by conjugation with the invertible $\alpha$, which shifts the exponent by two modulo three.

Table II gives a nearest weight to one of $1.235$ for the $\rho$ column and a lowest weight $1.239$ for the $\alpha\rho$ column. Under a common strict error below $0.235$ and complete low-level ranks, the $0.990$ level in the remaining noninvertible column cannot be the restriction of this chiral multiplet. The result is insensitive to interchanging $\alpha$ and $\alpha^2$. A failure of the charge dictionary could invalidate this particular comparison even if the uncharged oscillator test remains applicable.

## 5. A periodic prediction independent of any boundary dictionary

In the range $c<5/2$ a stronger test avoids the strip assignments altogether. Assume the usual modular covariance on bosonic tori with equal left and right central charges and no untwisted holomorphic current. Suppose first that a holomorphic translation-twisted current exists. By §2, $c=2$. The difference of stress tensors has zero norm, hence is zero as a local operator in the unitary theory. This equality of operators holds also in sectors twisted by the dual symmetry. An ordinary periodic state of the original chain with **nonzero internal translation charge** must satisfy
$$
 h\in\tfrac19+\tfrac13\mathbb Z_{\ge0}. \tag{2}
$$
If it is the antiholomorphic current that exists, use $\bar h$ instead, with the corresponding absence assumption.

To see the sector correspondence, let $Z_{a,b}$ denote spatial twist $t^a$ and temporal insertion $t^b$ in the original theory. Write $\omega=e^{2\pi i/3}$. With compatible orientations the dual torus amplitudes are
$$
 \widehat Z_{j,k}=\tfrac13\sum_{a,b=0}^2\omega^{ak-bj}Z_{a,b}.
$$
Thus projecting the dual twist $j$ to dual invariants gives the original untwisted sector of charge $j$ by summing over $k$ and dividing by three. This is cyclic orbifold inversion as in [Bhardwaj and Tachikawa](https://arxiv.org/pdf/1704.02330). The twisted oscillator modes of the two currents have fractional parts $\theta$ and $1-\theta$ with $\theta=1/3$ or $2/3$, and neither has a zero mode. On a state annihilated by all positive oscillators the mixed contraction at $z,w$, with $x=w/z$, is
$$
 \frac{x^\theta}{zw}\left(\frac{\theta}{1-x}+\frac{x}{(1-x)^2}\right).
$$
This follows by summing the positive frequencies. Subtracting $1/(z-w)^2$ and taking the coincident limit gives the stress coefficient $\theta(1-\theta)/(2z^2)$. Equivalently, the twisted $L_0$ is $1/9$ plus the sum of frequencies times oscillator occupations. Repeated annihilation on any eigenstate must terminate by positive energy and the minimum mode $1/3$. This gives (2) without a lattice velocity assumption.

**Exact two-chirality test.** If neither chirality has an ordinary current and both have twisted currents, then in each of the two nonzero original charges there must be **exactly three** lowest states, all with $(h,\bar h)=(1/9,1/9)$. This statement concerns the ordinary periodic Hilbert space, not the translation-twisted one. A symmetry exchanging the two chiralities and permuting the two nontrivial twists would suffice to get the second current from the first. I keep the condition explicit.

Indeed both stress tensors are now exhausted by their oscillator pairs. In the untwisted orbifold, diagonalize the two real zero modes of each pair. They are commuting Hermitian charges. The dual symmetry rotates each charge plane by a nontrivial third root, with no fixed vector except zero. All nonzero momenta therefore give zero trace with a nontrivial dual insertion. On a highest oscillator state both weights are half the squared lengths of the corresponding momenta, since the stress tensors are precisely the free ones. The zero-momentum highest space consists only of the unique vacuum. There are no missing states in this oscillator decomposition. In a discrete positive-energy module any orthogonal remainder to the Fock towers would contain another oscillator highest vector at its lowest energy. Thus with $q=e^{2\pi i\tau}$, $j=1,2$ and Dedekind eta function $\eta$,
$$
 \widehat Z_{0,j}(\tau)
 =\left|q^{-1/12}\prod_{n\ge1}
   \frac{1}{(1-\omega q^n)(1-\omega^{-1}q^n)}\right|^2
 =\left|\frac{\eta(\tau)}{\eta(3\tau)}\right|^2 .
$$
Exchange cycles by the modular $S$ transformation. Since $\eta(-1/\tau)=\sqrt{-i\tau}\,\eta(\tau)$, the full dual twisted character is
$$
 \widehat Z_{j,0}(\tau)
 =3\left|\frac{\eta(\tau)}{\eta(\tau/3)}\right|^2
 =3\left|q^{1/36}\prod_{n\ge1,\ 3\nmid n}(1-q^{n/3})^{-1}\right|^2 .
$$
Projection to invariants in either primitive twist keeps precisely the integral-spin part, because a turn acts by the corresponding generating dual element. In particular the three scalar ground states survive. More generally, with $A_r$ the number of partitions of $r$ into parts not divisible by three, the multiplicity at $(1/9+r/3,1/9+s/3)$ in each original nonzero charge is $3A_r A_s$ for $r\equiv s\pmod3$ and zero otherwise. For example the next allowed dimension is $8/9$, again with multiplicity three per charge. This prediction uses no classification of toroidal CFTs. It tests the current conjecture via level counts in the neighborhoods of the two nonzero translation momenta on ordinary rings whose lengths are multiples of three. It does not assert that finite chains already realize these counts.

## 6. Interpretation and checks

[The periodic overlap analysis of Liu, Zou and Ryu, §§V.A.3 and V.B](https://arxiv.org/pdf/2203.14992) already favors a noncurrent. The multiplicity obstructions here use independent boundary data and a separate periodic prediction, leaving the microscopic scaling limit open. The [check](check.py) verifies the oscillator counts by two generating functions, recomputes the grade-six determinant symbolically, tests the necessary errors against the published ranks and compares the modular transform to the dual twisted oscillator product. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
