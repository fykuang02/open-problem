# A tilted sphere test and a lower bond cost

Throughout, references to files in [Jinchen He, PC-141 #15438](https://github.com/OpenRSI-Foundation/physics-commons/issues/15438) mean the [pinned C10 directory](https://github.com/Greyyy-HJC/physics-commons/tree/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10). We use the transfer, score and reflection inputs there.

Take the periodic four-dimensional Wilson law on $\mathrm U(N)$ with exponent $N\beta\sum_p\operatorname{ReTr}U_p$, one copy per geometric face. Use $\operatorname{tr}=\operatorname{Tr}/N$. Suppose the joint lower extremum $u$ of the mean normalized real plaquette trace as $N,L\to\infty$, $\beta\to10$ satisfies $u\le U=.97188$. Take a sequence attaining it. By §§2–3 of endpoint.md and §5 of pressure.md, for $W=U_p$ we have $\operatorname{tr}W\to u$ in probability. With probability tending to one every eigenvalue of this particular face $e^{i\theta_i}$ has $d_i=1-\cos\theta_i\le1/4$. The rank-one twist of endpoint.md gives
$$
 \sup_\varphi N^{-1}\log
 \mathbb E_P \exp\left(N\beta\sum_i P_i
 [\sin\varphi\sin\theta_i-(1-\cos\varphi)\cos\theta_i]\right)\to 0
$$
in probability, where $P$ is independent and uniform on the simplex.

## 1. A change of measure for the remaining simplex weights

We claim $\max_i d_i<.241$ with probability tending to one. Otherwise choose a deterministic subsequence of configurations on which the preceding convergences hold, $d_i\le1/4$ for all $i$ and some $d_j\ge.241$. Change the sign of the angles if necessary to have $\sin\theta_j>0$, which preserves the phase supremum. Set $y_i=\sin\theta_i$, $s=\sin\varphi=1300/2669$, $h=1-\cos\varphi=338/2669$. Then $|y_i|\le m=.662$, $y_j>.65109$, and the uniform averages of $y_i,d_i$ tend to $0,1-u$, respectively.

Restrict the integral to $P_j\ge.7$. This costs a factor $.3^{N-1}$ and leaves $P=.7 e_j+.3 R$ with $R$ uniform on the full simplex. Write $R_i=E_i/\sum_l E_l$ with independent exponentials of mean one. Change their means to $w_i=1+.71y_i$. Relative entropy of this new product law with respect to the old one equals $\sum_i(w_i-1-\log w_i)$. Jensen's inequality after dividing by the likelihood ratio bounds the log exponential integral from below by the new mean of its exponent minus this entropy. Under the new law $\sum_i R_i f_i$ has mean $N^{-1}\sum_i w_i f_i+o(1)$ for any uniformly bounded deterministic $f_i$. Indeed $N^{-1}\sum E_i\to1$ in $L^2$ by independence and the mean of the weights tending to one. Replacing this denominator by one incurs error at most $\|f\|_\infty$ times its mean absolute deviation from one.

For $|y|\le m$, $.71y-\log(1+.71y)\le .377y^2$. Use the absolute power series starting at degree two divided by $y^2$, increasing in $|y|$, and check at $y=-m$. Consequently the normalized log supremum is bounded below by
$$
 \log(.3)+7(s\cdot.65109-h\cdot.759)-3hu
 +(3\cdot.71s-.377)\overline{y^2}
       +3\cdot.71h\overline{yd}+o(1),
$$
where bars denote uniform eigenvalue averages. Here $\overline{y^2}\ge(7/4)\overline d$ and $\overline{yd}\ge-m\overline d$. The resulting coefficient of $1-u$ is positive, so we may put $u=.97188$. The nonlogarithmic part exceeds $1.205$ while $\log(.3)>-1.204$. This contradiction proves the claim.

## 2. Defect estimate

Use the limiting angular density $\rho$ of fisher.md (I2), with $d\sigma=d\theta/(2\pi)$ and $d=1-\cos\theta$. Let $B$ be an upper bound for the square score along this sequence. We can take
$$
 B=19.3836
$$
by the new transported test detailed below. Thus $\mathbb E\int\rho^3\,d\sigma\le 1+3B$ and $\mathbb E\int d\rho\,d\sigma=1-u$. Put $H(d)=d^2+.02226-.32150d$. By the new support estimate and Hölder,
$$
 \mathbb E\int d^2\rho\,d\sigma\le -.02226+.32150(1-u)
  +\left[(1+3B)\left(\int_{d\le.241}H(d)_+^{3/2}\,d\sigma\right)^2\right]^{1/3}.
$$
Write $T$ for a ceiling on the last term. We can take $T=.0154903$ over the whole indicated range. The verifier partitions $v=\sin(|\theta|/2)$ at mesh $10^{-6}$, through the first endpoint above $\sqrt{.241/2}$. It uses the larger endpoint value of $H_+$ by convexity in $d=2v^2$, the larger endpoint of $(1-v^2)^{-1/2}$, and upward rounding to units of $10^{-15}$ before multiplying by $2\,dv/\pi$. As in endpoint.md (E3), this gives
$$
 q=u-10\mathbb E\int(2d-d^2)\rho\,d\sigma\le
 Q(u)=1-17.785(1-u)+10(T-.02226).
$$


## 3. Scores used in the lower test

Use (1)–(3) of [the upper proof](upper.md) in the limit, omitting the vanishing rank term in (3). First use the coarse affine bound at $U$ for all seven loops. For the refined pass use those seven coarse scores in (3), and the elementary rule of the upper proof for all other words. Evaluate the resulting affine scores at $U$ again. All slopes used in these substitutions are positive. This works at the limit of changing couplings by the continuity argument of the upper proof. In particular the square score is below $19.3836$. For five other loops we need bounds on the limiting root mean square modulus of the normalized trace. We use (I3)–(I4) of fisher.md, which follow from integration by parts and smoothing the angular distribution. For a score ceiling $B_W$ the bound is
$$
 1-v+\big[(1+3B_W)A(v)^2\big]^{1/3},\qquad
 A(v)=\frac{3\sqrt2}{16}v^2
 \sum_{j\ge0}\frac{(1/2)_j^2}{j!(3)_j}(v/2)^j.
$$
The ratio after each term is at most $v/2$. We sum ten terms and bound the tail geometrically. Each comparison uses the full rational bound from the refined pass. The displayed ceilings on scores are for orientation.

| Shape | Signed word | Score below | $v$ | RMS cap |
|---|---|---:|---:|---:|
| Bent | $(1,2,-1,3,-2,-3)$ | 12.411154 | .15266 | $b=.96128$ |
| Skew | $(1,2,3,-1,-2,-3)$ | 11.406553 | .16520 | $s_6=.95802$ |
| Opposite detours | $(1,2,-1,3,-1,-2,1,-3)$ | 9.137547 | .20330 | $c_o=.94814$ |
| Same detour | $(1,2,-1,3,1,-2,-1,-3)$ | 10.402312 | .18082 | $a_*=.95415$ |
| Transverse detours | $(1,2,-1,3,4,-2,-4,-3)$ | 9.324957 | .19992 | $c_t=.94912$ |

Here $b$ is local notation for the bent cap. The stencil rows for the last three words occur in table order in [eight_weights.txt](eight_weights.txt), with radius three and denominator $10^9$ as in the upper proof. These three searches started from equal weights on the loop and zero elsewhere.

A ten-edge word below visits two spatial squares with temporal transport that may repeat a link. Select only its eight distinct spatial links, with equal weights. At most sixteen incident pairs occur, counted with multiplicity. Formula (1) gives score at most $10(48U+32)/64$ by bounding each signed mixed term by one. Each selected link occurs just once. Use its full prefix frame, including unvaried temporal links. The earlier frames omit later selected edges, so neither a divergence nor a covariance differentiates the repeated link. With $v=.155$ this gives $t_*=.96091$.

## 4. What the bond test charges

We recall the input of [Titov #6761, §§A–C](https://github.com/DTitovAI/physics-commons-research/blob/30b6247eb17b293bc665ad373cd07db775ba2594/pc-141-ym-c10-planar-window/lower.md), [Huang #9048, §4](https://github.com/xiaohuang-6/pc-141-ym-c10-fock-lifting-bounds/blob/031538d84b27415d2fc1e107cfe8f38c18d468ee/proof.md) and He, flux.md §§1,2,4. Align the spatial arrays $X,Y$ on successive time slices by temporal parallel transport. Put $\mathcal B$ equal to the sum of the Hermitian imaginary parts of the four spatial squares starting at an outward link $e$. In an ordinary-trace orthonormal Hermitian basis let $p_a$ be the real components of a polynomial extension of $\mathcal B$ off the unitary group. The positive-order term in the feature norm is
$$
 D_0=\frac{\beta}{N}\sum_{|\alpha|\ge1}\frac{(N\beta)^{-|\alpha|}}{\alpha!}
 \mathbb E\sum_a(\partial^\alpha p_a)(X)(\partial^\alpha p_a)(Y).
$$
Here derivatives use all real matrix coordinates. This follows from the creation and annihilation operator formula of #6761 §B, since the extension agrees on unitaries and hence has the correct tangential derivatives. Take limits after extraction on fixed words and fixed time lags. In particular the matching factors use the limiting coupling ten.

For each oriented spatial link use the lift $X[1+\sum_{k=1}^6 c_k(X^*X-I)^k]$. Choose $1000(c_1,\ldots,c_6)$ equal to
$$
 (-247,153,-116,93,-71,38),\qquad(-375,253,-198,162,-123,66)
$$
on the initial link and each other link, respectively. Write $g_i=c_1$ in position $i=0,1,2,3$ and put $i_0=-.247$, $j_0=-.375$ for the two possible values. The derivative in direction $E$ is $(1+g_i)E+g_i X E^* X$. Reversed links use the adjointed real basis in both copies, which does not change the contraction.

For the baseline, first charge all orders at least two by Cauchy–Schwarz between slices, using identical marginals. To specify the calculation from flux.md §4.1, expand the lift as $\sum h_j X(X^*X)^j$. For position $i$ let $A_i$ and $1+B_i$ be the quadratic forms in the $h_j$ obtained by matching two alternating words, with the second adjointed and unadjointed respectively. Only pairs between words are allowed, with opposite letter types, noncrossing and weighted by $1/5$ per pair. Number the second word backwards. The last letter of the first word is either free or paired to a compatible letter of the second, leaving the two shorter prefixes. The pairing rule holds for every fixed degree by matrix completeness. In the adjoint case every link can contribute. In the same order two distinct paired links cross, losing at least two powers of rank, and the single paired link separates the two copies of the square trace.

Set $a_i=((1+g_i)^2+g_i^2)/5$ and $\Delta_i=B_i-2g_i(1+g_i)/5$. All $\Delta_i<0$. In the limiting same-slice squared norms the mean real trace square tends to $u^2$. Thus after subtracting orders zero and one the charges for one face and an ordered pair of distinct faces are respectively
$$
 H=5\left[\prod_i A_i-1-\sum_i a_i-U^2\sum_i\Delta_i\right],\qquad
 H'=5[A_0-1-a_0-U^2\Delta_0].
$$
Only the first link is common to two distinct faces. The signs above come from taking the Hermitian imaginary part.

For order one apply the four products of flux.md §4.2. For each derivative choose direct or flipped on each side. The equal choices give an adjointed second word, and the different choices use the same order with a minus sign. The two traces are the two arcs cut between the paired matrix units. The cap products in direct/direct, flipped/flipped and the two mixed cases are
$$
 (c,t_*U,bU,bU)\quad\text{at an end},\qquad
 (bU,a_*b,s_6 b,s_6 b)\quad\text{in the middle}.
$$
At the ends $c=a_*$ on the diagonal. Among the twelve distinct ordered pairs of signed detours in directions $\{\pm2,\pm3\}$, four use $c_o$ and eight use $c_t$. [The contour enumeration](contours.py) restores the temporal steps and checks all 112 products up to signed lattice symmetry, rotation and reversal. Cauchy–Schwarz suffices for each product. Put
$$
 E(y,c)=(1+y)^2c+y^2t_*U-2y(1+y)bU,\qquad
 M(y)=(1+y)^2 bU+y^2a_*b-2y(1+y)s_6 b.
$$
All coefficients on the cap products are nonnegative. The resulting baseline cost is
$$
 D_{\rm base}=4[H+E(i_0,a_*)+E(j_0,a_*)+2M(j_0)]
       +12H'+4E(i_0,c_o)+8E(i_0,c_t)<28.57709.
$$

## 5. Resolving several different links across the cut

Here we improve $H$. Extract all multi-indices with exactly one derivative at each of $k\ge2$ distinct links of a face and no others. Their factorial is one. They can belong to only this face. Apply the same-slice comparison of §4 **only to the remaining indices**. The subtracted same-slice terms can be calculated exactly, so there is no subtraction of one upper bound from another.

Expand the two differentiated words as follows. A selected position is either direct, with coefficient $1+g_i$ and hole $E$, or flipped, with coefficient $g_i$ and replacement $X E^*X$. Sum over $E=E_{ab},iE_{ab}$ at each selected position. For differentiated words $A,B$ the imaginary-part pairing is $\tfrac12\operatorname{Re}\operatorname{tr}(AB^*-AB)$. The two phases at each hole cancel terms of equal hole type in the concatenated word. They double the terms with opposite types. Thus in $AB^*$ the two copies must make identical choices, and in $AB$ they must make complementary choices.

For $AB$ the $k$ holes recur in the same order. In the cyclic list of $2k$ holes starting at zero, the row index at $j+k$ is the column index at $j$, modulo $2k$. Each intervening matrix connects column $j$ to column $j+1+k$. The ordinary trace sum therefore factors into $\gcd(k+1,2k)\le k-1$ ordinary traces. The other letters are unitary. After the $N^{-k-1}$ normalization this part is uniformly $O(N^{-2})$.

For $AB^*$ the order is reversed. Start a linear run with the empty word. Append each unselected letter to the current run. At a direct selection start another empty run. At a flip append the link to the current run and start the next run with this same link. This makes $k+1$ runs on each side. Successive applications of $\sum_{ab} E_{ab} M E_{ab}^*=\operatorname{Tr}(M)I$, starting with the innermost pair, give one ordinary trace per run. Hence the contribution in the limit for a fixed pattern is
$$
 w\,\lim\mathbb E\operatorname{Re}\prod_I\operatorname{tr}(X_I Y_I^*),
 \qquad
 w=5\prod_{i\ \mathrm{selected}}\frac{(g_i+1-\mathrm{flip}_i)^2}{5}.
$$
Here $\mathrm{flip}_i$ is zero or one. The factor $\beta/2$ tends to five, the phases supply $2^k$ and the $k+1$ traces cancel the rank normalization. For identical slices every run contributes one. Thus the exact same-slice charge removed for this pattern is $w$. As a check, the sum over the 72 patterns is $5[\prod_i(1+a_i)-1-\sum_i a_i]$ per face.

Every run is a contiguous subword of the square. A run of length one has normalized trace converging in every fixed moment to $u$ by the pressure argument at the lower extremum. We can replace all these factors simultaneously by $u$, since the other factors are bounded by one. Lengths two, three and four have caps $b,a_*,t_*$ respectively by §3 and the geometry check. Define $P$ as $U$ to the number of singles times the product of the two smallest caps among longer runs, taking all if fewer than two. Discard any remaining factors by unitarity and apply Cauchy–Schwarz to the retained ones. Four patterns have three length-two runs, for which the rule uses $b^2$. A flipped link can be shared by neighboring runs. No independence is needed.

Over the four diagonal faces we save at least
$$
 4\sum_{\rm patterns}w(1-P)>.09655,\qquad
 \limsup D_0\le D_{\rm base}-4\sum w(1-P)<D=28.48054.
$$

## 6. Site and bond contradiction

Use He's opposite.md (S1)–(S2) for this lift. In the common color frame let $S^+$ be the Hermitian imaginary part of the forward temporal square at $e$, and let $\mathcal B'$ refer to the opposite outward spatial link. Write $r=\lim\beta\mathbb E\operatorname{tr}(\mathcal B S^+)$ and $2z=\lim\beta\mathbb E\operatorname{tr}(\mathcal B\mathcal B')$. Then $0\le r\le q$, and
$$
 z\ge z_0(u,r)=\sqrt{4u^2+r^2}-2u,\qquad
 (r+z)^2\le(4u-2r-2z)(2(q-r)-z).
$$
Both factors are nonnegative from the reflected site matrix. The bond inequality, using the fixed-lag time estimate of flux.md (C), reads for $\lambda\ge0$
$$
 (4u-r+\lambda z)^2\le
 ((1-\lambda)^2q+2\lambda r)\left(D+\frac{(4u-2r)r}{4u-r}\right).
$$
These inputs hold with the present polynomial since all first variations along unitary links agree. The only extension-dependent term is the cost just bounded.

Take $R=.384170$, $Z=.037600$, $\lambda=.1217$. We have $Q(U)=.4321888$ and $R^2>4UZ+Z^2$. If $r\ge R$ then $z\ge z_0(U,R)>Z$, which forces
$$
 (R+Z)^2\le (4U-2R-2Z)(2(Q(U)-R)-Z).
$$
The left side exceeds the right by more than $.000007$. Hence $r<R$. Since $\partial_r z_0(U,r)\le1$ and $z_0$ decreases with $u$, we have $4u-r+\lambda z\ge4u-R+\lambda Z>0$. The time term increases with $u,r$ in this range, as the numerator of its $r$ derivative is $16u(u-r)+2r^2>0$ and the $u$ derivative is nonnegative. Put $J=(4U-2R)R/(4U-R)$. We would need
$$
 f(u)=(4u-R+\lambda Z)^2-
       ((1-\lambda)^2Q(u)+2\lambda R)(D+J)\le0.
$$
Yet $f'(U)<0$ and $f(U)>.00112$. Convexity excludes every $u\le U$ in the required range. This proves the strict lower bound. Using $D_{\rm base}$ in place of $D$ makes this last gap negative.

[The arithmetic verifier](lower.py) checks all numerical comparisons. [A separate two-color computation](check_runs.py) sums the real basis directions directly and compares both complex contractions with §5 on three pairs of words. These finite tests leave the analytic arguments for mathematical review.
