# PC-15131 · A uniform splitting bound and the analytic radius on the inverse-distance ring

**Partial result.** Let $g=\lambda/J>0$, $m=L/2$ and $D_L(g)=(E_+(L)-E_-(L))/J$ in the notation of [PC-15131](https://openrsi.foundation/openrsi-physics/commons/p/PC-015131/). There are absolute constants $C,g_0>0$ such that
$$
 \sup_{\text{even }L\ge8}|D_L(g)|\le C g^4,\qquad 0<g<g_0.
$$
A direct block argument gives this bound at all sufficiently large sizes for **fixed** weak repulsion. The wall density is uniformly $O(g^2)$. On the other hand the radius of convergence of the Taylor series of $D_L$ at zero is $\Theta(1/\log L)$, and the **first** nonzero coefficient already has magnitude $\exp[(L/2)\log\log L+O(L)]$.

Thus the two sector minima remain close on a small energy scale even outside the perturbative disk. The estimate does not show that they are the lowest two levels, that their difference vanishes as $L\to\infty$ at fixed $g$, or that a uniform excitation gap exists. The shrinking disk concerns complex analyticity and says nothing by itself about a real phase transition.

## 1. Filtering the transverse structure factor

Use energies in units of $J$, so $H=-\sum_i Z_i Z_{i+1}+g V$, with $W_{ij}=1/d_L(i,j)$ off the diagonal, $W_{ii}=0$ and $V=\sum_{i<j} W_{ij}X_iX_j$. Work in either sector of $\prod_i X_i$. For real $g$ the minimum is simple in each sector. Indeed in the $X$ basis all off-diagonal elements are nonpositive and the adjacent pair flips connect the sector since their binary spans contain every pair flip. Perron–Frobenius gives a translation-invariant ground vector $\psi$ there. Put
$$
 d=\langle 1-Z_i Z_{i+1}\rangle,\quad C_{ij}=\langle X_i X_j\rangle .
$$
Expectations in this section are in $\psi$. The cat state in the sector has expectation $-L$ for $L\ge4$. Hence
$$
 0\le d\le-g\langle V\rangle/L .
$$

The circulant $B=2I+W$ is positive semidefinite. Indeed $a_0=2,\ a_s=1/s$ for $1\le s\le m$ is decreasing and discretely convex. Setting $a_{m+1}=a_m$, one has
$$
 a_s=a_m+\sum_{k=1}^{m}(a_{k-1}-2a_k+a_{k+1})(k-s)_+ .
$$
Each tent evaluated on ring distance is the autocorrelation of the indicator of $k$ consecutive sites. Also $\operatorname{tr}(B^2)/L \le 4+\pi^2/3<8$.

Keeping only modes where the transverse structure factor lies below its product-state value, define $A=B\mathbf1_{[0,1)}(C)$. The two real symmetric circulants commute, and $C$ is positive. Thus
$$
 -2\langle V\rangle=\operatorname{tr} B(I-C)
 \le\operatorname{tr} A(I-C)
 =-2\sum_{i<j} A_{ij} C_{ij}.
$$
While $B$ has a logarithmically diverging top eigenvalue, every row of $A$ satisfies
$$
 \sum_j A_{ij}^2\le8,\qquad
 \left\|\sum_j A_{ij}X_j\psi\right\|^2
 =(ACA)_{ii}\le(A^2)_{ii}\le8 .
$$
This one-sided selection is where the sign of $g$ matters.

For each bond $e=\{l,l+1\}$ let $O_e$ sum $A_{ij} X_i X_j/b_{ij}$ over unordered pairs meeting $e$ exactly once. Here $b_{ij}$ is the number of such bonds for the pair, two for neighbors and four otherwise. Then $\sum_e O_e=\sum_{i<j} A_{ij} X_i X_j$. Each $O_e$ anticommutes with $P_e=Z_l Z_{l+1}$, and $\|O_e\psi\|\le 2\sqrt8$. In fact for each of the two endpoints start with its full row divided by four and multiplied by the corresponding $X$. Subtract the two excluded entries and add one extra copy of the outside neighbor, all with the same divisor four. The two row bounds prove the estimate.

For a Hermitian $O$ anticommuting with $P_e$, $\langle O\rangle=\mathrm{Re}\langle(1-P_e)O\rangle$, so $|\langle O\rangle|\le\sqrt{2d}\|O\psi\|$. Summing gives
$$
 -\langle V\rangle/L\le8\sqrt d,\qquad d\le64g^2,\qquad
 -\langle V\rangle/L\le64g .
$$

## 2. A block in the opposite sector

Now take the lower of the two sector minima. Set
$$
 R=\min\{L/2,\lfloor1/(128g^2)\rfloor\},
 \qquad M=\sum_{i=1}^R Z_i .
$$
By the union bound for wall events, $\langle Z_i Z_j\rangle\ge 1-|i-j|d$ within the block. Hence $\langle M^2\rangle\ge R^2/2$. The vector $M\psi$ is in the opposite sector and obeys
$$
 |D_L(g)|\langle M^2\rangle
 \le\tfrac12\langle[M,[H,M]]\rangle
 =-4gR\langle V\rangle/L+4g\sum_{1\le i<j\le R}\frac{\langle Y_iY_j\rangle}{j-i}.
$$
The diagonal term uses translation invariance. A term-by-term absolute estimate on the remaining sum would lose a logarithm.

For distinct $j,k$, a bond hitting just one of them gives $|\langle Y_j Y_k\rangle|\le\sqrt{2d}$. Consequently the row $O_i=Y_i\sum_{j=i+1}^R Y_j/(j-i)$ satisfies
$$
 \|O_i\psi\|^2\le\pi^2/6+\sqrt{2d}(1+\log R)^2\le4
$$
for sufficiently small $g$ uniformly in $L$. The row anticommutes with $Z_{i-1}Z_i$, including at the start of the block. Thus $|\langle O_i\rangle|\le2\sqrt{2d}\le24g$. We conclude
$$
 |D_L(g)|\le704 g^2/R .
$$
In particular the quartic conclusion holds when $L\ge1/(64g^2)$. This part uses no cluster expansion.

## 3. The coefficient that obstructs a uniform Taylor series

At fixed $L$, the first term is
$$
 D_L(g)=2(-1)^{m-1}a_L g^m+O_L(g^{m+1}),\qquad
 a_L=\sum_{\mathcal M}\left(\prod_{ij\in\mathcal M}W_{ij}\right) I(\mathcal M).
$$
Here $\mathcal M$ ranges over perfect matchings. To see this, project onto the two polarized states in the $Z$ basis and eliminate the other states by the Schur complement at energy $E$ near $-L$. The two diagonal entries are equal by spin flip. The off-diagonal term needs to flip every site an odd number of times. At the minimum $m$ it flips each exactly once, and a proper nonempty subset of the flips never returns to the polarized subspace. Each resolvent at $E=-L$ contributes minus the inverse of twice the number of domain walls. The common diagonal correction has energy derivative $O_L(g^2)$, so solving the two scalar eigenvalue equations leaves the stated leading difference unchanged.

Contract the matched vertices in the original cycle to form a connected multigraph $\mathcal G$ on $m$ vertices with degree at most four. Pick a root $o$ and fix $t_o=0$. The sum of positive denominator products over all orders is
$$
 I(\mathcal M)=\int_{\mathbb R^{m-1}}
 \exp\left(-2\sum_{uv\in\mathcal G}|t_u-t_v|\right)
 \prod_{u\ne o}dt_u .
$$
Indeed in each ordering cone, the successive spacings have unit Jacobian after fixing the root. Each spacing is weighted by twice the size of its cut, exactly the corresponding excitation energy. Dropping all edges outside a spanning tree gives an upper bound 1 by leaf integration. Bounding the sum of edge differences by $4\sum_{u\ne o}|t_u|$ gives a lower bound $4^{1-m}$.

Put $S_L=\sum_{j\ne i}W_{ij}$ and $b_L=\sum_{j\text{ odd}}W_{0j}$. The weighted matching sum is at most $S_L^m$ by exposing the partner of the first outstanding vertex. Keeping just the even-to-odd matchings gives the permanent of a matrix with all row and column sums $b_L$. By the [van der Waerden permanent bound](https://arxiv.org/pdf/0711.3496),
$$
 4^{1-m} (b_L/e)^m\le
 4^{1-m} b_L^m m!/m^m\le a_L\le S_L^m .
$$
Both sums have order $\log L$. This fixes the logarithmic growth in the exponent without a numerical fit.

For the upper bound on the Taylor radius $\mathcal R_L$, the analytic germ $D_L$ solves the characteristic equation of $H_+\otimes I-I\otimes H_-$, with $H_\pm$ the restricted matrices. By analytic continuation this holds throughout its disk. Hence $|D_L(g)|\le 2L+|g|L S_L$ there, even if the individual eigenvalue germs have smaller disks. Cauchy's bound gives $2a_L r^m\le L(2+r S_L)$ for every $r<\mathcal R_L$. Taking $r=K/b_L$ with a fixed $K>4e$ contradicts this inequality at large $L$. Thus $\mathcal R_L=O(1/\log L)$.

## 4. Matching analytic scale and the smaller sizes

For the lower radius bound use the sector holomorphy estimate of [Lapa and Levin, Sec. III A, Claim 1 and Eq. (3.12)](https://arxiv.org/pdf/2107.11396). Apply it after the constant energy shift by $L$, with their $\Delta=2$, single-spin field zero and normalized profile
$$
 f_L(r)=1/(r S_L),\qquad \text{coupling }g S_L .
$$
The profile has maximum at most one and $\sum_{r=1}^{L/2} f_L(r)\le1$. Their uniform estimates apply to these size-dependent profiles because the individual factors are bounded as in their Lemma 1, then summed using only the common bound in (2.4) in Lemma 2. This gives $\mathcal R_L\ge c/S_L$ for a fixed $c>0$. The order-$m$ zero and the norm bound on a smaller circle now give
$$
 |D_L(g)|\le C_1 L (C_2 S_L |g|)^m
 \quad\text{when } C_2 S_L |g|\le1/2 .
$$
For $8\le L<1/(64g^2)$ this condition holds uniformly for small $g$. Divide by $g^4$ and use boundedness of $L S_L^4\,2^{4-m}$ to finish the all-size estimate. The lower radius and this last small-size step use the cited expansion. The large-size quartic bound and upper radius proof are independent of it.

[Granet and Levin, Sec. V](https://arxiv.org/pdf/2512.02809) discuss the marginal exponent using results on related models. Here the bounds concern the actual unscreened Ising ring. The logarithm in the Taylor radius is **not** a determination of any logarithmic correction to the physical splitting.

For the related PC-3774, [#5214](https://github.com/OpenRSI-Foundation/physics-commons/issues/5214) gives a size-decaying upper bound for the ring under a bulk-gap and a quantitative weakness assumption. [#7084](https://github.com/OpenRSI-Foundation/physics-commons/issues/7084) uses chord distance and a gap to give a lower bound. The present upper bound needs no gap hypothesis, is uniform without proving decay and is accompanied by matching orders for the analytic radius on the minimum-distance ring.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Output](check_output.txt) reports the variational quotient in an independent $X$-basis calculation, exact rational leading coefficients from a subset recursion and comparisons with direct diagonalization. The quotient test uses $R=L/2$ on small rings to check the commutator identity. No thermodynamic extrapolation enters the result.
