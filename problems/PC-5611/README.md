# PC-5611 · Mesoscopic density-of-states comparison and concentration for embedded ensembles

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005611/) · [Benet and Weidenmüller](https://arxiv.org/abs/cond-mat/0207656) · [Related Majorana SYK local law](https://arxiv.org/abs/2608.03771)

**Partial result.** For both embedded symmetry classes I compare smoothed densities of states and prove concentration, also treating empirical normalization. The mean comparison for a smooth density is $O(\ell^{-k}\eta^{-5})$. It becomes small for $\eta\gg\ell^{-k/5}$. No assertion about connected level correlations or microscopic universality follows.

**Baseline.** [Brailovskaya and van Handel, Theorem 2.10 and Remark 6.13](https://arxiv.org/pdf/2201.05142#page=56) already compare mean resolvents without matching third moments. Their trace estimate is bounded by a constant times $(\operatorname{Im} z)^{-4}\sum_i\mathbb E\tau|Z_i|^3$ for the independent summands. Here there are $O(\ell^{2k})$ blocks, with relative rank $O(\ell^{-k})$ and third absolute operator moment $O(\ell^{-3k/2})$ by the normalization and fourth-moment hypothesis. This yields $O(\ell^{-k/2}(\operatorname{Im}z)^{-4})$. Our gain for smooth mean density tests is the power $\ell^{-k}$ using the odd-product restriction, with the displayed scale cost. The two estimates concern different tests and need not be ordered uniformly in the scale.

## 1. Statistics and bounds

Take $m,k$ as in the problem, fixed, $D=\binom{\ell}{m}$, $\tau=\operatorname{Tr}/D$ and $H$ with deterministic normalization $\mathbb E\tau H^2=1$. Measure entries of the underlying interaction in the usual units of unit off-diagonal second moment before this overall normalization. Assume independent upper-triangular blocks, centered, covariance matched to GOE or GUE with uniformly bounded fourth moments in these units. A complex entry is one two-real-dimensional block, with no assumption of independence within that block.

For smooth compactly supported real $w,h$, eigenvalues $\lambda_j$ and $0<\eta\le1$, put
$$
 F_\eta(H)=\frac1{D(D-1)}\sum_{i\ne j}
 w(\lambda_i)\frac1\eta h\left(\frac{\lambda_j-\lambda_i}{\eta}\right).
$$
With empirical probability measure $\mu_H$, this is exactly
$$
 \frac{D}{D-1}\int w(x)\int h((y-x)/\eta)\,\frac{d\mu_H(y)}{\eta}\,d\mu_H(x)
 -\frac{h(0)}{\eta(D-1)}\int w\,d\mu_H.
$$
It averages a smoothed empirical density against the same measure with the diagonal removed. The estimate does not resolve a connected two-level signal. One may also take $w=1$. For Gaussian $G$ with the same normalization I obtain
$$
 \begin{aligned}
 |\mathbb E F_\eta(H)-\mathbb E F_\eta(G)|&\le C\ell^{-k}\eta^{-5},\\
 \operatorname{Var} F_\eta(H)+\operatorname{Var} F_\eta(G)&\le C\ell^{-2k}\eta^{-6}.
 \end{aligned}
 \tag{1}
$$
The same estimates apply to $\tau h((H-E)/\eta)/\eta$ uniformly in deterministic $E$. Constants depend on fixed model parameters, moment bounds and tests. For independent ensembles, if $\ell^k\eta^5\to\infty$ the difference of the two random statistics tends to zero in mean square. This compares them even without assuming a limiting mesoscopic profile.

## 2. Geometry of the embedded interaction

For each $k$-set $\alpha$ let $P_\alpha$ project onto the occupation vectors containing $\alpha$. Then
$$
 \sum_\alpha P_\alpha=\binom mk I,\qquad
 r:=\tau P_\alpha=\binom mk/\binom\ell k=O(\ell^{-k}).
$$
The signed partial isometry $B_{\alpha\gamma}=A_\alpha^\dagger A_\gamma$ satisfies $B_{\alpha\gamma}=P_\alpha B_{\alpha\gamma}P_\gamma$. For $\alpha\ne\gamma$ its exact initial and final projections $S,T$ are orthogonal. Indeed the initial vector must contain $\gamma$ but no member of $\alpha\setminus\gamma$, and the final vector contains $\alpha$ but no member of $\gamma\setminus\alpha$. In particular $S\le P_\gamma$, $T\le P_\alpha$. For a diagonal block $B_{\alpha\alpha}=P_\alpha$.

Real coordinate directions $A$ of each block are $B+B^\dagger$ and, in the complex case, $i(B-B^\dagger)$, or $P_\alpha$ for a diagonal block. Their operator norms are one and normalized ranks at most $2r$. The common factor $s_\ell$ on all these directions in $H$ is comparable to $\ell^{-k/2}$. Indeed the expected unnormalized second moment sums the squared Hilbert–Schmidt norms with the fixed coordinate variances. There are $O(\ell^{2k})$ directions and already $\asymp\ell^{2k}$ disjoint-set pairs contribute normalized squared norm comparable to $r$ by counting the $\binom{\ell-2k}{m-k}$ spectator choices per orientation.

Use $\|M\|_2^2=\tau M^\dagger M$. For a common unitary $U$ one has
$$
 \sum_{\alpha,\gamma}\|P_\gamma U P_\alpha\|_2^2=\binom mk^2 .
 \tag{2}
$$
In particular $\sum_A|\tau(UA)|^2\le C r$ by Hilbert–Schmidt Cauchy–Schwarz on the compressed block, since $\|B\|_2\le\sqrt r$.

Here is the useful **third derivative** estimate. For any common unitaries $U_1,U_2,U_3$, sum over the independent blocks $a$, with three arbitrary direction choices $A_{a,j}$ within that block. Then
$$
 \sum_a|\tau(U_1 A_{a,1} U_2 A_{a,2} U_3 A_{a,3})|
 \le C\ell^{k/2}.
 \tag{3}
$$
The diagonal blocks cost $O(\ell^k r)=O(1)$. In an off-diagonal block expand into words in $B,B^\dagger$. In a cyclic list of three signs there are two equal adjacent signs, including cyclic adjacency. Thus some intervening $U_i$ occurs as $S U_i T$ or $T U_i S$, a transition between the two sides. Use Cauchy–Schwarz on that factor and the remaining product. The latter has norm at most one and normalized rank at most $r$. The word is bounded by $\sqrt r$ times the corresponding compressed norm from (2). Summing by Cauchy–Schwarz over $O(\ell^{2k})$ blocks proves (3). Estimating each trace separately by its rank would yield only $O(\ell^k)$.

## 3. Common-matrix interpolation

Fourier inversion expresses $F_\eta$ as a superposition of products
$$
 \tau e^{i(u-v/\eta)H}\,\tau e^{ivH/\eta}
$$
with measure $(2\pi)^{-2}\eta^{-1}\widehat w(u)\widehat h(v)\,du\,dv$, multiplied by $D/(D-1)$, less the diagonal correction $h(0)\tau w(H)/((D-1)\eta)$. The constant test corresponds to an atom in frequency. A single density test uses just one trace. Duhamel differentiation $j$ times inserts $j$ directions separated by unitaries in the traces, at integrated time fractions. After taking absolute values the total frequency cost is at most $C_j\eta^{-1-j}$ for $j\le4$, by rapid decay. The unitaries for a fixed time simplex and matrix are common to every block.

Write $\partial_a^j$ for derivatives in raw interaction coordinates of block $a$, using any component choices. Every differentiated trace costs a normalized rank factor. It follows that
$$
 \begin{aligned}
 \sup_{a,H}|\partial_a^j F_\eta|&\le C r s_\ell^j\eta^{-1-j},\qquad 1\le j\le4,\\
 \sum_a|\partial_a F_\eta(H)|^2&\le C r s_\ell^2\eta^{-4},\\
 \sum_a|\partial_a^3 F_\eta(H)|&\le C\ell^{-k}\eta^{-4}.
 \end{aligned}
 \tag{4}
$$
The second estimate uses (2) and the triangle inequality in the Euclidean sum norm. For the third use (3) when all insertions hit one trace, giving $s_\ell^3\ell^{k/2}=O(\ell^{-k})$. Split insertions cost at most $C s_\ell^3\ell^{2k}r^2$ before frequency factors. The finite number of coordinate choices per block only changes constants.

Independently choose each block from the non-Gaussian law with probability $t$ and its Gaussian replacement otherwise. Denote the matrix by $H_t$. The derivative of $\mathbb E F_\eta(H_t)$ is the sum over blocks of differences when that block alone is set to either law, all others mixed. Expand at the matrix with block $a$ zero. Terms through order two agree. Fourth-order remainders summed over blocks are bounded by $C\ell^{2k}r s_\ell^4\eta^{-5}\le C\ell^{-k}\eta^{-5}$. The cubic terms have bounded third-moment coefficients. Replace their derivative evaluation points by the common $H_t$ by inserting the mixed block. The fourth derivative bound and the bounded first absolute moments make the summed replacement error of the same order. This step is necessary because (3) uses common unitaries. Now (4) bounds the sum of the cubic terms. Integration in $t$ proves the first line of (1).

## 4. Concentration and sample normalization

Resample a single raw block $\xi_a$ independently as $\xi'_a$. Expand both values to first order at the zeroed matrix $H^{(a)}$, which is independent of both variables. In Efron–Stein the squared remainders sum to at most $C\ell^{2k}(r s_\ell^2\eta^{-3})^2$ by the fourth moments. The linear terms cost at most $C\sum_a\mathbb E|\partial_a F_\eta(H^{(a)})|^2$. Replace these derivatives by the ones at common $H$, again with total squared error bounded by $C\ell^{2k}(r s_\ell^2\eta^{-3})^2$, using the second derivative. Equation (4) proves the second bound in (1).

Lastly let $b=\tau H$, $q=\tau H^2$, $d_H=\sqrt{q-b^2}$. Then
$$
 \mathbb E b^2+\mathbb E(q-1)^2\le C\ell^{-2k}.
$$
For $b$ use (2) with $U=I$. For $q$ the coefficient matrix of its real quadratic form is the Gram matrix $s_\ell^2[\tau A_i A_j]$. It has bounded trace and operator norm at most $C s_\ell^2 r$ by the same compression proof, since (2) holds for any matrix after multiplying its right side by $\|U\|_2^2$. Expanding the variance, independent centered blocks eliminate every index appearing just once, while disjoint diagonal-block terms cancel. Thus the variance is bounded by a constant times the squared Frobenius norm of this Gram matrix, at most its trace times its operator norm.

On $|b|\le1/4$ and $|q-1|\le1/4$, replacing eigenvalues by $(\lambda_i-b)/d_H$ changes either statistic by at most $C\eta^{-2}(|b|+|q-1|)$, using the Lipschitz tests and $D^{-1}\sum|\lambda_i|\le\sqrt q$. On the complement use $C/\eta$ and the preceding probability bound, setting the statistic to zero if $d_H=0$. The mean square replacement cost is therefore $O(\ell^{-2k}\eta^{-4})$, so both bounds in (1) persist. This standardization removes shifts and rescalings within each realization.

## Scope and reproducibility

The comparison concerns smoothed densities and concentration. It gives no universality theorem at the mean spacing. The [check](check.py) verifies embedding signs, partially overlapping labels, the summed compression identity and the odd-word and rank bounds. Run `python -B -I -X utf8 check.py`. See [output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
