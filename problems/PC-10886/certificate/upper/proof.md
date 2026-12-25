# An upper certificate for the simple cubic nearest-neighbour Ising model

## Claim and reproducibility

Write $K$ for the dimensionless positive coupling per **unordered** nearest-neighbour bond, with zero field, spins $\pm1$, and $r=e^{2K}$. For the simple cubic lattice the following bound holds, subject to the cited results below.

$$
e^{2K_c}\le\frac{79107}{50000}=1.58214 .
$$

The proof certifies positive order at that rational value of $r$. The geometric change is to integrate three further spins on each of the 24 links around a two-step ball. This gives a different decomposition of the same shell marginal. A 25-site comparison centred on a corner controls the probability of flipping its auxiliary sign. Both estimates concern the same mixture. We check its inequalities directly at the stated coupling.

Run `python -B check.py` from this directory with Python 3.10 or later and NumPy, with assertions enabled. Only `rows.py` and `weights.json` are additionally required. The checker uses only local data, integers and rational arithmetic. A typical run in this session took about 6 seconds. The complete expected output is in `check_output.txt`. No sampling, spectrum fitting or finite-size extrapolation enters.

## External inputs and discovery

We use Zhongpu Qiu, [Upper and lower bounds for the critical point of the three-dimensional Ising model](https://arxiv.org/pdf/2611.31872), hereafter Q. In particular we take the periodic-to-plus comparison in Proposition 2.4, the infrared inequality in Proposition 6.1, its limiting form in Lemmas 6.4–6.5, and the test polynomials of Table 4. The [analytic note](../analytic.md) supplies the thermodynamic and infrared arguments. The [independent integration](green.md) checks all five bounds in Certificate 6.6 without a table of lattice Green functions. The ferromagnetic Griffiths inequalities and monotonicity in boundary fields used below are the usual GKS and FKG comparisons. The latter also follows directly by coupling single-site heat-bath updates with the same random numbers. We describe all finite tests so that the older shell certificate need not be rerun. Run the top-level replay to include the independent Green check. The analytic implications are mathematical arguments for review.

The finite test family follows Q §§6–7. The starting integer data came from the pinned [multipliers](https://github.com/whyihaveyou/ising3d-critical-interval/blob/48988e69d5c3886df5563d9d11387dd3f0163446/upper/STAGE21_ORDERED_780_493.json), [reflection tests](https://github.com/whyihaveyou/ising3d-critical-interval/blob/48988e69d5c3886df5563d9d11387dd3f0163446/upper/physical/verify_improved_phase_bound.py), [additional cuts](https://github.com/whyihaveyou/ising3d-critical-interval/blob/48988e69d5c3886df5563d9d11387dd3f0163446/upper/STAGE20_ORDERED_price_791_500.json) and [active-row conventions](https://github.com/whyihaveyou/ising3d-critical-interval/blob/48988e69d5c3886df5563d9d11387dd3f0163446/upper/STAGE21_ORDERED_active_rows.py). We also read [Physics Commons #4746](https://github.com/OpenRSI-Foundation/physics-commons/issues/4746) and its [proof](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/Ising3D-Track2-betac/proof.md), which improves the source comparison and controls changes from Q's base point. Our comparison uses a different neighbourhood and keeps the full local ferromagnetic interactions there.

We first evaluated alternative link geometries on Q's [base residual](https://github.com/whyihaveyou/ising3d-critical-interval/tree/48988e69d5c3886df5563d9d11387dd3f0163446/upper/new_endpoint). After reproducing that residual we evaluated the rows at the new rational endpoint. Using SciPy linear programming in discovery, we adjusted the translation, spectral and reflection multipliers and auxiliary class shifts against successively added high-valued fields. We rounded these witness coefficients to integers. Their origin affects efficiency only. All claimed signs are rechecked for all fields with rigorous rounding. The new witness does not use the archived residuals or their orbit indexing.

## 1. A necessary lower inequality

Take periodic even tori of side $L\ge 16$. Write $G(x)=\langle\sigma_0\sigma_x\rangle$, $g=G(e_1)$, $q_L=L^{-3}\sum_x G(x)$, $s=1/r$ and $c_0=2+4/(r^2-1)$. Along a subsequence where the shell law and $q_L$ converge, denote the limits by $\mu$ and $q$. Let $I$ be the seven sites at $\ell^1$ distance at most one from the origin and $B$ the 18 sites at distance two. For a word $b$ on $B$, let $Z_I(b)$ be the sum over $I$ of the product of the 36 incident bond weights, each $1$ on agreement and $s$ on disagreement. Conditional expectations given $b$ follow this law exactly. Use averages over all 48 signed permutations of coordinates. Spin reversal preserves the even observables.

The local residual $R$ in `rows.py` is a weighted sum of the following conditional tests. The integer weights in `weights.json` have common denominator `den`, except the source shifts defined separately below. Site order on $I\cup B$ is first by $\ell^1$ norm, then lexicographic. A bit mask represents a spin product with the lowest bit at the first site. A word has bit one for a minus spin. For deletion tests the masks index only $B$.

* Each `tr` triple $(a,b,v)$ contributes $v$ times the difference of the monomials indexed by $b$ and $a$, divided by the denominator. The two supports coincide after a signed coordinate permutation and translation, checked explicitly. Their unconditional difference has mean zero.
* For the `spectral` rows take the nonnegative trigonometric polynomials $P_i$ in Q Table 4, with each numerator averaged over coordinate permutations and normalized by the stated coefficient norm. The routine `spectral` builds the polynomials, checks these norms, and uses the upper endpoints $J_i^+$ from the table for the integrals of $P_i/[2\sum_j(1-\cos k_j)]$ in normalized Brillouin-zone measure. The indices are 29, 32, 33, 35, 69, with weight zero for 29. Expand every cosine power by the binomial formula. For each displacement $x$ use any pair in $I\cup B$ separated by $x$, using the constant 1 at $x=0$. For the resulting weighted spin sum $X_i$ with coefficients $\widehat P_i(x)$, Q's spectral bound gives
$$
\lim\langle J_i^+(c_0-2g)-X_i\rangle+P_i(1,1,1)q\ge0.
$$
  Here $g$ is implemented by a nearest-neighbour product. Rotation averaging permits sorted cosine exponents. The zero-mode coefficient of the combined inequality is $Q_0=\sum_i v_i P_i(1,1,1)/\mathrm{den}>0$.
* Each `refl` row is a bond-reflection square as in Q §7.2, divided by the squared Euclidean norm of its integer vector. The plane is $x_1=1/2$ with reflection $\theta$. Use ordinary monomials of degree 1, 3, 5 on the six right sites whose reflections are present, followed by monomials of degree 0 or 2 there with one spin transported from one of the five $x_1=0$ sites with a reflected partner. Loop first over transported sites, then degrees and lexicographic combinations in site order. In a matrix entry multiply the first monomial and the reflected second, including transported spins. When both transport the same site $p$, replace the pair $\sigma_p\sigma_{\theta p}$ by $c_0-\sigma_p\sigma_{\theta p}$. Indeed the crossing matrix is $M=\left(\begin{smallmatrix}r&1\\1&r\end{smallmatrix}\right)$. Splitting it as two square roots and using $M^{-1/2}\mathrm{diag}(1,-1) M$ for a transported factor gives the stated single insertion. With columns indexed by the spin in the same half, put $D=\mathrm{diag}(1,-1)$, $U=M^{1/2}$ and $T=M^{-1/2}DM$. Then $U^\top T=DM$ inserts the opposite spin and $T^\top T=MDM^{-1}DM=M^3/(r^2-1)$. Dividing the latter entrywise by $M$ gives the replacement. Summation over crossing indices leaves a sum of squares, so each mean is nonnegative.
* For `deletion` let $D$ be the graph with $I$ removed and $\Gamma$ the free induced graph comprising sites at radii 2 and 3 and coordinate types $(3,1,0)$ and $(2,2,0)$ up to signed permutations. For a triple $(A,T,w)$ use the test
$$
32\frac{\min Z_I}{Z_I(b)}
\left[\chi_{A\triangle T}(b)-\langle\chi_T\rangle_\Gamma\chi_A(b)\right],
\qquad \chi_A(b)=\prod_{i\in A} b_i .
$$
  Dividing the shell law by $Z_I$ gives an unnormalized marginal on $D$. GKS on $D$ and comparison with $\Gamma$ give nonnegativity after averaging. For each required correlation, `free` sums all 150 bond factors on the 92 vertices by exact variable elimination. Each tensor has axes in lexicographic order. Multiplying all factors incident to a vertex and summing that spin preserves the partition sum, including any inserted signs.

Except for translations all row weights are nonnegative. Thus
$$
0\le \mu(R)+Q_0q,\qquad Q_0=
\frac{69557405743047146274327818123}{70164788638405222951000000000}<2. \tag{1}
$$

## 2. The modified mixture

Write $F(x)=(s+x)/(1+sx)$. Summing a spin with sign odds $x$ across one bond transmits odds $F(x)$, increasing in $x$. A positive two-component vector whose smaller-to-larger ratio is at least $a$ is a nonnegative combination of $(1,a)$ and $(a,1)$, by inversion of this two-by-two matrix.

Keep the eight corners $(\pm1,\pm1,\pm1)$ and 24 disjoint groups of four sites exterior to $I\cup B$. The groups are the signed permutations, applied simultaneously to the four displayed sites, of
$$
t=(2,1,0),\quad u=(3,1,0),\quad v=(4,1,0),\quad w=(3,2,0).
$$
Condition on every other exterior spin, including the six axial sites of radius three. In the retained exterior graph each group is a star centred on $u$ and the corners are isolated. Only $t$ touches the shell in its group, at one axial and one face site. Each corner has three shell neighbours. These incidences are checked by `geometry`.

The three outward bonds at a corner give a mixture of the columns with parameter $s^3$ and label $c_z$. Tracing the corner gives the factor $s^{k_z}+s^{6-k_z}$, where $k_z$ counts disagreements of its three shell neighbours with $c_z$. In a group, the two leaves $v,w$ transmit odds bounded below in either orientation by $F(s^5)$. Site $u$ has three more fixed neighbours. Together with the three fixed neighbours of $t$, the exterior field on $t$ therefore admits the two-column decomposition at
$$
X=176488/10^6 < s^3 F\left(s^3 F(s^5)^2\right).
$$
For either column with preferred sign $a$, tracing $t$ gives, up to a constant, $\xi^{\mathbf1_{b_i\ne b_j}} h^{(\mathbf1_{b_i\ne a}+\mathbf1_{b_j\ne a})/2}$, with
$$
h=\frac{s^2+X}{1+s^2 X},\qquad \xi^2=\frac{s^2(1+X)^2}{(1+s^2X)(s^2+X)} .
$$
This follows by evaluating the three cases of zero, one and two disagreements with $a$. There are four links per axial shell site and two per face site. Including the fixed radius-three axial neighbour, the resulting one-site factors admit a final decomposition with labels $f_j$ and parameters
$$
\rho_A=3069791/2^{24}<s h^2,\qquad
\rho_F=9026880/2^{24}<h.
$$
Thus for each torus the law on $B$ is a convex combination of the normalized laws
$$
\nu_{c,f}(b)\propto Z_I(b)(\xi^2)^{d(b)/2}
\prod_z(s^{k_z}+s^{6-k_z})
\prod_{j\in B}\rho_j^{\mathbf1_{b_j\ne f_j}}, \tag{2}
$$
where $d$ counts disagreeing shell links. All degrees are even, so $d$ is even. The combination follows by distributing nonnegative factors, summing over exterior variables and normalizing. All choices are equivariant under cubic symmetries and simultaneous sign reversal. Summing (2) with its actual mixture weights over the field labels gives precisely the $(b,c)$ marginal of the original spin law augmented by the corner decomposition. Indeed the nonnegative expansions preceding (2) are identities at each fixed exterior configuration, before normalization. Thus to estimate source probabilities we may return to the original spin variables, retaining only the corner decomposition. No field label is conditioned on in the next step.

## 3. Source odds from a 25-site ferromagnet

Fix seven source labels and compare an eighth label at $z=(1,1,1)$, from $+$ to $-$. Let $m$ count minus spins among the three outward neighbours of $z$. In the augmented spin law, the weight replacing the three outward bonds for source $+$ or $-$ respectively is
$$
A_+=\frac{s^m-s^{6-m}}{1-s^6}s^{3\mathbf1_{\sigma_z=-}},\qquad
A_-=\frac{s^{3-m}-s^{3+m}}{1-s^6}s^{3\mathbf1_{\sigma_z=+}}.
$$
The sum restores the original product. In the partial order $-<+$, $A_+$ is nonnegative increasing and $A_-$ nonnegative decreasing.

Use the 25-site ball of radius two about $z$, with all spins outside fixed. The other seven sources' outward neighbour triples are outside this ball, so their decomposition coefficients are constants. Three other corners lie on this ball's shell and each has a source field in place of three outward bonds. Omit the factor at $z$ temporarily, leaving the three outward bonds there absent. The remaining conditional measure is a ferromagnet with fields. It is stochastically dominated by the one obtained with all exterior spins and other corner fields positive. This holds even though the actual exterior law can have complicated dependencies. For any fixed exterior with nonzero weight, the numerator expectation of $A_-$ is therefore at least its all-plus counterpart, and the denominator expectation of $A_+$ is at most its all-plus counterpart. Zero weights cause no difficulty in the corresponding unnormalized inequality.

To evaluate that one worst ratio, enumerate the central spin and six neighbours, then sum each of the 18 outer spins independently. If $n$ adjacent first neighbours are minus, its factor is $s^n+s^{6-n}$, including all fixed plus bonds. The three inward bonds at $z$ and the matching $A_\pm$ finish the two sums. The floor of $10^9$ times the resulting ratio is $78616624$. Summing over exteriors proves a probability ratio at least $\omega=78/1000$ for a single source flip. Symmetry handles the reverse sign and every corner. The argument is for source labels **after summing out all field labels**, as required by (2).

Let $p_C$ be the probability of a source class under signed coordinate permutations and global reversal and $n_C$ its size. Identify it by the least integer in its orbit using lexicographic corner order. For a single-flip transition $C\to D$,
$$
p_D/n_D-\omega p_C/n_C\ge0.
$$
For each `shifts` triple $(C,D,w)$ add $w/(10^9 n_D)$ to $S_D$ and subtract $\omega w/(10^9 n_C)$ from $S_C$, starting from zero. The checker verifies the transitions and positive weights. Consequently $\sum_C p_CS_C\ge0$.

## 4. Error budget and conclusion

Conditional moments of the seven inner spins are computed by conditioning on the central sign and then multiplying the independent arm sums. The 18-bit word orbit map is built from scratch by minimizing over the 48 signed permutations and global reversal. There are 3,236 representatives. All monomials are even after including their shell factors. Their conditional versions are averaged over coordinate symmetries. Both modules use the same shell order and verify the agreement. The rounded residual is evaluated only at the least representative of each orbit and copied to the words in each orbit. Exact residual invariance makes its error bound valid on the entire orbit.

The checker aggregates the non-deletion coefficients by monomial orbit before rounding. It truncates each such coefficient $a$ towards zero and rounds each conditional moment down to the mesh $2^{-44}$. The error of one product is at most $(1+|a|)2^{-44}$ because the rounded moment still has absolute value at most one. The deletion terms involve only shell monomials, exactly represented on this mesh, and use rational partition-function ratios. Thus the computed residual $\widetilde R$ satisfies
$$
\|R-\widetilde R\|_\infty\le 28287\cdot10^{-15}<10^{-9}.
$$
The checker uses the looser bound $10^{-9}$. The integer moment sums have magnitude at most $48\cdot2^{44}$ before conversion to arbitrary precision for coefficient multiplication.

For every source-class representative $c\in C$ and every field $f$, check
$$
\nu_{c,f}(\widetilde R)<H_C,\qquad H_C=-2\cdot10^{-7}-S_C. \tag{3}
$$
Subtract $H_C$, multiply by $2^{40}$ and the first two factors of (2) divided by their maximum over shell words, and round upward. Multiply by the corner product divided by $(1+s^6)^8$ and round upward again. The remaining transform is the tensor product of the two-by-two matrices having diagonal 1 and off-diagonal $\rho_i$. At each step on a pair $(u,v)$ use the simultaneous update
$$
(u,v)\longmapsto(u+\lceil\rho_i v\rceil,\ v+\lceil\rho_i u\rceil).
$$
All coefficients are nonnegative. Hence each output is an upper bound on the corresponding positively rescaled signed numerator in (3), including when the numerator is negative. Before the signed 64-bit cast the checker verifies the actual bounds using arbitrary-precision integers. With $M$ the largest current magnitude and $\rho_i=p/q$, the checker verifies $\max(pM,2M+1)<2^{63}$ before each step. All $14\times2^{18}=3,670,016$ signs are strictly negative. The largest resulting upper integer is $-42131$.

Averaging (3) over the actual mixture gives $\mu(R)\le-2\cdot10^{-7}+10^{-9}$. By (1), $q\ge1.99\cdot10^{-7}/Q_0>9\cdot10^{-8}$. The periodic-to-plus comparison gives $m_+(K)^2\ge q$, proving the upper endpoint. No claim of optimality is made for the truncation family or the multipliers.
