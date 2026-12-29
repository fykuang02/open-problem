# Exact simultaneous pointer optimum for a single isolated level and a flat band

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-13953](https://openrsi.foundation/openrsi-physics/commons/p/PC-013953/).

## Model and result

Use the short-time test of [#9458](https://github.com/OpenRSI-Foundation/physics-commons/issues/9458). Include the environment as one more factor if its dimension exceeds one. Write $D=\prod_i d_i$, $d_S=\prod_{i\in S}d_i$, and $B$ for the factors other than a given observed factor $a$. The Hamiltonian after a freely chosen global identification and removal of a scalar is

$$
 K=g|v\rangle\langle v|,\qquad g\ne0 .
$$

Thus the degree of freedom relevant to the costs is the unit vector $v$. Use distinct pointer values in the coordinate bases. Independently at each factor take $x_i=\sqrt{1-\eta}|j\rangle+i^r\sqrt\eta|l\rangle$ with ordered distinct labels uniform and phase uniform over fourth roots of unity (here $i^r$ denotes the phase). Put $u=\eta(1-\eta)$, $0<\eta<1/2$, and assume $u\le 1/6$. Write $E_a$ for one quarter of the mean initial second derivative of the linear entropy and $P_a$ for the corresponding derivative of the pointer distribution linear entropy for exact basis preparations as in #9458. Define

$$
 b_i=1-\frac{2u d_i}{d_i-1},\quad
 R_B=\prod_{i\in B}[1+(d_i-1)b_i],\quad
 C_a=\frac{g^2}{D^2}(1-b_a)(d_B-R_B).
$$

The joint minimum of $\max_{a\le k}\max(E_a,P_a)$ is

$$
 \boxed{\max_{a\le k} C_a(d_a-1)}.
$$

Map the isolated eigenvector to any one coordinate product and complete with an arbitrary orthonormal basis. This single choice minimizes both quantities for every site simultaneously. In fact for $\rho_a=\operatorname{Tr}_B |v\rangle\langle v|$,

$$
 E_a\ge C_a(d_a-1)+C_a(1-\operatorname{Tr}\rho_a^2).
$$

Thus simultaneous near-minimality on the separate sites also limits the entanglement of the selected eigenvector. Minimizing just the maximum need not force equality at sites with slack.

## Proof

Use the normalized Hilbert-Schmidt product $\operatorname{Tr}(X^\dagger Y)/D$ and expand $K$ in product operators orthonormal in this convention, with local identity, traceless diagonal and off-diagonal sectors. Let $c_\nu$ be the coefficients. In these three sectors the expectation second moment of $x_i$ has respective multipliers $1,b_i,2u/(d_i-1)$. Indeed the four phases kill off-diagonal cross terms, and sampling the distinct diagonal labels without replacement gives the $-1/(d_i-1)$ cross factor on traceless diagonals. Denote a basis element's multiplier by $m_{\nu_i}$. The curvature identity of #9458 reads

$$
 E_a=\sum_\nu |c_\nu|^2(1-m_{\nu_a})(1-\prod_{j\in B} m_{\nu_j}).
$$

This follows by projecting the first derivative of the evolved product vector perpendicular to the initial ray on both sides of the cut. The squared norm of that projection is the coefficient of $2t^2$ in the linear entropy. Averaging uses the second moments above and the mean input $I/D$.

By the leakage restriction $b_i$ dominates the off-diagonal multiplier in every dimension. Increase each nonidentity multiplier to $b_i$, giving a lower bound. Independently retain site $i$ of $B$ in a random set $S$ with probability $b_i$. The factor $1-\prod_{j\in B}m_{\nu_j}$ after replacement is exactly the probability that the support in $B$ is not contained in $S$.

For a region $T$ the squared coefficient mass supported inside $T$ is $g^2d_T\operatorname{Tr}\rho_T^2/D^2$ by orthogonal projection onto operators on $T$. Put $p_T=\operatorname{Tr}\rho_T^2$. In units of $g^2/D^2$, the mass with a nonidentity at $a$ and support escaping $S$ on the other side is

$$
 D-d_B p_B-d_S(d_a p_{aS}-p_S).
$$

Since the eigenvector is pure, $p_B=p_a$. Also $1-p_S\le(1-p_a)+(1-p_{aS})$ by applying subadditivity of linear entropy to $a$ and the complement of $aS$ and using purity. For disjoint regions this subadditivity follows immediately by taking the expectation of $(1-F_1)(1-F_2)\ge0$ on two copies, with commuting regional swaps $F_1,F_2$. Thus $d_a p_{aS}-p_S\le d_a-p_a$. The mass is at least $(d_B-d_S)(d_a-p_a)$. Average over $S$, using $\mathbb E d_S=R_B$, then restore the prefactor $(1-b_a)g^2/D^2$.

For a coordinate product all used sector multipliers are already maximal and every relevant purity equals one. The diagonal evolution preserves every pointer probability on both calibration ensembles. Pointer curvature is nonnegative for basis inputs since the initial distribution entropy is zero. This proves optimality.

## Time dependence for the returned factorization

For any product input put $z_a=|\langle v_a|x_a\rangle|^2$, and likewise $z_B$. The evolved vector is the original product plus $(e^{-igt}-1)\langle v|x\rangle v$. Its Schmidt rank is at most two. The squared determinant in the two local spans is $4\sin^2(gt/2)z_a(1-z_a)z_B(1-z_B)$, with zero understood in degenerate cases. Twice this determinant modulus squared is the linear entropy. Comparing the second derivative at zero gives the exact ensemble profile

$$
 \mathbb E S_{\rm lin,a}(t)=8\sin^2(gt/2)\,C_a(d_a-1)/g^2 .
$$

This statement about the selected optimizer does not assert finite-time global optimality.

## Prior work and scope

Qingyun Qian [#9458](https://github.com/OpenRSI-Foundation/physics-commons/issues/9458) supplied the peaked ensemble, a product-operator curvature identity and grid bounds, including one-outlier grid residuals. I use that identity. Here the one-outlier result is an exact optimum over arbitrary global unitaries, not just over permutations of the energy levels.

[Carroll and Singh](https://arxiv.org/abs/2005.12938) motivate the pointer test. See also [Cao et al.](https://arxiv.org/abs/2606.10004) on a spectrum-based construction.

I treat a restricted spectrum and the stated preparation ensemble. I do not compute the optimum for generic spectra or infer a preferred physical factorization from energy data alone.

## Verification

The test enumerates the peaked ensemble for two qubits, compares arbitrary isolated eigenvectors with the impurity bound and checks the finite-time formula at the optimizer. Run `python -B -X utf8 check.py` with Python 3 with NumPy and compare with [check_output.txt](check_output.txt).
