# Integer check of the two orderings and the phase crossing

Run `python -B certify.py` in this directory. The input to the check is the 12 arrays in [cert](cert/). The first three lines of each group give energy centres. Decimal printing is for orientation. Every acceptance test uses integers or Python fractions. The hypotheses and error estimates below are part of the argument. The code checks the hypotheses for the supplied arrays. It does not certify the optimizer, the floating-point variance, the structure factors or the pair correlations.

## Claims for the frozen states

Let $S,C,D$ label the initial stripe, coexistence and uniform paired runs. Write $e=\langle H\rangle/V$. The arrays define **fixed, exactly specified** trial states, obtained by rounding the saved numerical orbitals as described below. Each has $N_\uparrow=N_\downarrow=112$ on the same periodic $16\times16$ torus with $t=1$, $U=8$.

- At steps 12 and 15, $e_C-e_S>0.000058$. At 16 and 60, $e_S-e_C>0.000058$.
- At all four steps $e_D>\max(e_S,e_C)+0.49$.
- In the corrected $C_{60}$ defined below, put a relative phase $\theta$ on its largest Schmidt component and set $x=1-\cos\theta$. **The complete physical one-body matrix is unchanged**. The energy difference from $S_{60}$ is affine and strictly increasing in $x$. It vanishes once, in $0.504<x<0.506$. At $x=1$ it exceeds $0.000527$.

The checker encloses each starting energy in these tests with radius below $10^{-7}$ per site. This is a bound on numerical evaluation of particular finite trial states. There is no extrapolation in variance or assertion about the exact ground-state energy.

## Exact input and small corrections

The physical rows and the real standing-wave basis are as in [the main note](README.md). In particle-hole variables $a=c_\uparrow$, $b=c_\downarrow^\dagger$ let $W=(A^T,B^T)^T$ be the real $2V\times V$ occupied columns. The letters $A,B$ denote matrices in this note. Each integer block has $2n$ rows and $n$ columns, $n=2L$. Divide all entries by $2^{53}$, form the direct sum over the $b_0=L/2$ real row modes, then transform the row indices to physical sites by the exact real orthogonal standing waves. Equal cosine and sine blocks are required for every paired wave number. No orthonormality of the supplied columns is assumed.

[freeze.py](freeze.py) uses the numerically diagonalized up-occupation matrix, copies the cosine to its equivalent sine block and zeroes the empty spinor half of each stripe column prior to rounding. The checker needs none of those numerical steps. It verifies the resulting arrays directly. Write $p_i=\|A_i\|^2$, $r_i=\|B_i\|^2$ for **columns**, and $\epsilon=2^{-45}$. The exact row-sum check is
$$
 |p_i+r_i-1|+\sum_{j\ne i}(|A_i^TA_j|+|B_i^TB_j|)\le\epsilon .
$$
All other mode blocks are orthogonal automatically. For the stripe exactly 112 columns are pure $a$ and all others pure $b$.

Use $W'=W$ except at $C_{60}$. There put $J=\{i:p_i>r_i\}$ and $K=J^c$. The checker verifies $|J|=112$ and $\min_i\max(p_i,r_i)\ge3/5$. Set
$$
 W'=\begin{pmatrix} A_J&(1-P_{A_J})A_K\\
 (1-P_{B_K})B_J&B_K\end{pmatrix},
 \qquad P_X=X(X^TX)^{-1}X^T
$$
in the grouped column order. These are exact real subspace projections. They remove tiny cross overlaps at the Schmidt split. The two large Gram matrices have least eigenvalue at least $3/5-\epsilon$ by the row bound. Therefore
$\|P_{A_J}A_K\|\le\epsilon/\sqrt{3/5-\epsilon}$ and likewise for the other term. The two corrections act on disjoint column and row sectors, so $\|W'-W\|<2\epsilon$. All norms on matrices in the bounds below are operator norms.

The exact state is the exterior product of the columns of $W'$ projected on precisely $m=112$ particles of type $a$, then normalized. The total particle-hole occupation is $V$, hence the two physical populations both equal $m$.

## Why diagonal polynomials suffice with an error bound

Let $Z=\operatorname{diag}(zI,I)$ for $|z|=1$, $M=W'^T Z W'$ and $D(z)=\operatorname{diag}(p_i z+r_i)$. Write $h=\operatorname{diag}(T,-T)$, where $T$ is the physical hopping matrix. On the projected sector
$$
 H=d\Gamma(h)-8\sum_s n_{as}n_{bs}+8m .
$$
The norm polynomial is $\det M$. Its coefficient of $z^m$ is the squared projected norm. The energy polynomial is the matrix element with $Z$ applied on the ket. For nonsingular $M$ its one-body and same-site two-body contributions use
$$
 R=ZW'M^{-1}W'^T,\qquad
 \det M\,\operatorname{tr}(hR),\qquad
 \det M\sum_s\det R_{s,s}.
$$
Here $R_{s,s}$ is the two-mode site block. These expressions extend polynomially to singular $M$. Expanding a determinant with one or two columns removed shows that
$$
 \det M\,\wedge^j R=(\wedge^j ZW')\,C_j(M)\,(\wedge^j W'^T),\qquad j=1,2 ,
$$
where $C_j(M)$ consists of signed complementary minors, equivalently $\det M\,\wedge^j M^{-1}$ wherever the inverse exists. Up to a transpose and signed permutations this is $\wedge^{V-j}M$. For $j=0$ the expression means $\det M$.

Replace $W'$ in the two outside factors by $W$, and $M$ inside the complementary minors by $D(z)$. This is an approximation **only inside the checker**. The row bound gives $\|W\|\le\sqrt{1+\epsilon}$ and $\|W'\|\le1+3\epsilon$. The off-diagonal error of $W^TZ W$ has norm at most $\epsilon$ by the absolute row and column sums. It follows that
$$
 \|M-D\|\le6\epsilon,\qquad
 \max(\|M\|,\|D\|)\le 1+10\epsilon .
$$
For any $k$, the norm difference of exterior powers is bounded by $k\|X-Y\|\max(\|X\|,\|Y\|)^{k-1}$, by telescoping the tensor powers and restricting to antisymmetric tensors. Thus the complementary-minor difference has norm at most $7V\epsilon$ for $V\le256$. Including both outside factors for $j\le2$ increases the bound to less than $20V\epsilon$. Explicitly, each outside difference is at most $4\epsilon(1+3\epsilon)$ and the remaining products in each telescoping term have norm at most $(1+10\epsilon)^{V+4}$. No inverse near a singular fugacity is estimated.

Cauchy's coefficient formula on the unit circle gives the same bound for individual coefficients. In the energy **per site**, the hopping trace costs at most $2V\|h\|/V\le8$, the sum of interaction entries costs at most 8, and the constant costs at most 8. With the rounding allowance below set
$$
 \beta=20V\epsilon+10^{-19}.
$$
The checker centres $\hat Z$ for the norm and $\hat Z\hat e$ for the per-site energy numerator are within $\beta$ and $30\beta$, respectively. Hence
$$
 |e-\hat e|\le(30+|\hat e|)\beta/(\hat Z-\beta).
$$

## Integer recurrence and arithmetic error

Set $d_i=p_i z+r_i$. All symbols indexed by $s$ in this paragraph refer to **one of the $n$ representative sites** in the two-row cell. Let $a_{si},b_{si}$ be its entries in the folded column before the standing-wave transform. The diagonal approximation has
$$
 \begin{aligned}
 Z_0&=\prod_i d_i,\\
 K_0&=\sum_i (z\,A_i^T T A_i-B_i^T T B_i)\prod_{j\ne i}d_j,\\
 C_0&=\sum_{s=1}^n\sum_{i<j}(a_{si}b_{sj}-a_{sj}b_{si})^2
                       \prod_{k\ne i,j}d_k .
 \end{aligned}
$$
The energy numerator polynomial is $K_0-8 z C_0/b_0+8m Z_0$. To see the $1/b_0$ factor, the two equal standing-wave blocks contribute $\cos^2+\sin^2=1$ with the common normalization. The zero and terminal modes have the same site weight as a single averaged block. Each local entry of the diagonal transition matrix thus averages the folded entries with weight $1/b_0$, and each representative determinant occurs $b_0$ times. The same calculation holds even if the terminal even and odd subspaces mix because their standing waves have disjoint row support. Equivalently one can multiply the diagonal resolvents first, then expand the two-by-two determinant, in which the $i=j$ terms vanish.

Start $Z=1$, $K=C=0$ and for each site start $L_a=L_b=L_c=0$. On arrival of column $i$, with all right sides using the previous values, update
$$
 \begin{aligned}
 Z'&=d_i Z,\quad K'=d_i K+(z\,A_i^T T A_i-B_i^T T B_i)Z,\\
 (L_a,L_b,L_c)'_s&=d_i(L_a,L_b,L_c)_s+(a_{si}^2,b_{si}^2,a_{si}b_{si})Z,\\
 C'&=d_i C+\sum_s(b_{si}^2L_{a,s}+a_{si}^2L_{b,s}-2a_{si}b_{si}L_{c,s}).
 \end{aligned}
$$
Induction gives the three polynomials above. Only degrees $0,\ldots,m$ are kept, and $C$ contributes through degree $m-1$.

The fixed-point unit is $u=2^{-106}$. Column products are exact in these units. Each update floors once to an integer multiple of $u$ after adding the terms. The horizontal hopping contraction is exact. For the vertical term the coefficients $2\cos(2\pi k/16)$ are $2,\sqrt{2+\sqrt 2},\sqrt2,\sqrt{2-\sqrt 2},0$, with interior repetitions. Integer square roots first enclose $\sqrt2$ to one unit and then the outer roots to within $3u$ since their arguments exceed $0.58$. The terminal and zero values are exact. For $L=4$ these two are the only values. The vertical overlap has magnitude at most $1+\epsilon$, so either signed hopping coefficient has error at most $7u$ after flooring.

For clarity, use coefficient sup norms. Propagation through any sequence of at most $V$ factors $d_i$ costs at most $(1+\epsilon)^V<2$. The norm error is at most $2Vu$. Every $L$ error is at most $2V(4V+1)u$. The final $C$ error is at most $2V[8\cdot 2V(4V+1)+1]u$ because the absolute sum of the new squared and cross weights is below 8. The $K$ error is at most $2V(20V+43)u$ using $|A_i^TTA_i|,|B_i^TTB_i|<5$ and $\|Z\|_\infty<2$. At $V\le256$ these errors, including their energy prefactors, are each below $10^{-19}$ even in sum. The array arithmetic in [certify.py](certify.py) uses Python integers through object arrays. Decimal formatting is excluded from decisions.

## The phase test

Use only the corrected $C_{60}$. Put $F=\operatorname{diag}(A_J,B_K)$ with columns arranged as above and $G=F^TF=F^TW'$. Let $|\phi\rangle$ be its normalized determinant. In the projected expansion there is exactly one term using all $a$ columns from $J$ and all $b$ columns from $K$. Every other term replaces a nonzero, equal number in **both** species by vectors orthogonal to the corresponding selected span. Thus $|\phi\rangle$ is a Schmidt component for the particle-species split, of weight $p=\det G/Z_{\rm true}$. The checker shows $p>0.97$, so it is unique and largest. The complementary component has zero cross matrix elements with $\phi$ for every physical one-body operator. Indeed, a spin-conserving one-body operator can change at most one species, and a spin-changing one leaves the balanced sector.

Apply a relative phase to $\phi$ with the remainder fixed. If $O$ is real symmetric, its new expectation is
$$
 \langle O\rangle_\theta=\langle O\rangle_0+2p(1-\cos\theta)
 \left[\langle\phi|O|\phi\rangle-
 \frac{\langle\phi|O|C\rangle}{\langle\phi|C\rangle}\right].
$$
This follows by expanding in the two orthogonal components. Energy and the site-averaged pair observable use this formula, taking the symmetric part of the real-space kernels. The normal pair subtraction stays fixed since the whole physical one-body matrix stays fixed.

For an operator conserving the counts, the fixed-count bra $\phi$ supplies the projection, so the transition density is $W'G^{-1}F^T$. Relative to $FG^{-1}F^T$ only the two off-diagonal blocks change. Call their site diagonals $X_s,Y_s$. The energy slope per site in $x=1-\cos\theta$ is
$$
 d=-16p\,V^{-1}\sum_s X_sY_s.
$$
Here $X_s$ is the diagonal of $(1-P_{A_J})A_K(B_K^TB_K)^{-1}B_K^T$ and $Y_s$ that of $(1-P_{B_K})B_J(A_J^TA_J)^{-1}A_J^T$. The minus sign follows from the $-8\det R_{s,s}$ interaction in particle-hole coordinates.

Replace $G$ by $\operatorname{diag}(f_i)$ with $f_i=\max(p_i,r_i)$ and omit the two small projections. The determinant error is below $2V\epsilon$ by the same exterior-power estimate. Computing the products separately for the two groups adds less than $10Vu$ of error. Hence
$$
 \hat p=\widehat{\prod_i f_i}/\hat Z,\qquad
 |p-\hat p|\le r_p=(1+\hat p)\beta/(\hat Z-\beta).
$$
The inverse replacement costs at most $4\epsilon$ by the resolvent identity and the lower bound $3/5-\epsilon$. Including the omitted orthogonalizations changes each transition entry by less than $13\epsilon$. The exact block norms are at most $\sqrt{(2/5+2\epsilon)/(3/5-\epsilon)}<1$ by the complementary small-column Gram bound. The same folded-site argument gives the approximate diagonals by summing $a_{si}b_{si}/f_i$ over $K$ and $J$, respectively, and dividing by $b_0$. Each sum has floor error at most $Vu$. Consequently the slope computed by the checker obeys the conservative bound
$$
 |d-\hat d|\le16(2r_p+1000\epsilon+10^{-19}).
$$
The final sign comparisons use these radii directly. The relative phase is a controlled change of the finished trial state and need not preserve the variational family used for optimization.
