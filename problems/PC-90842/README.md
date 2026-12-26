# PC-90842 · A weak-coupling bound on the Mott gap and the spectral weight in shrinking windows

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090842/) · [Community statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/6427)

Use the complex Gaussian hopping matrix $h$ of the question, including its minus sign, zero diagonal and $N^{-1/2}$ normalization. Keep the centered on-site repulsion, the unrestricted thermal trace and the order of limits. Write $s$ for semicircle probability on $[-2,2]$, $I_d=(-d,d)$ and
$$
\mathcal B X=\limsup_{\beta\to\infty}\limsup_{N\to\infty}\mathbb E X .
$$
Use this notation also for deterministic quantities, omitting the redundant expectation.

**Partial result.** For sufficiently small positive $U$ and $0<d<1/64$, with absolute constants,
$$
\mathcal B\left|\nu_{N,\beta,U}(I_d)-s(I_d)\right|
\le C\left(U^{4/3}+d U^{2/3}\right),\qquad
g(U)\le C' U^{4/3}.
$$
Thus both iterated bounds on the window density approach $1/\pi$ when $U\downarrow0$, $d\downarrow0$ and $d/U^{4/3}\to\infty$. At fixed $U$ the estimate loses resolution before the window reaches zero. Property (M), both phase milestones and the proposed jump remain open.

The centered second moment of each free mode alone gives a scale of order $U$. To get below it, the argument controls the **low-frequency part** of its equation-of-motion residual after summing over modes. This uses the thermal suppression of an operator that would remove a high-energy excitation from an almost cold state. The calculation needs neither paramagnetism nor an identification of the limiting impurity problem.

## Spectral spaces

Put $\mathcal L X=[X,H]$, $H=H_0+UV$, with $V$ the centered interaction at unit strength. The matrix element $X_{mn}$ has frequency $E_n-E_m$. Use the norm $\|X\|_R^2=\langle X^\dagger X\rangle$, and $\|X\|_A^2=\|X\|_R^2+\|X^\dagger\|_R^2$. The Liouvillian is self-adjoint in each inner product. Let $P_b={\bf1}_{I_b}(\mathcal L)$. Its symmetric window commutes with adjunction. The unadorned norm of an operator is the operator norm.

For an annihilator $c(f)$ with row coefficients $f$,
$$
\mathcal L c(f)=c(fh)+U R(f),\qquad
R_i=(n_{i,\bar\sigma}-1/2)c_{i,\sigma},\quad R(f)=\sum_i f_i R_i .
$$
For one spin, $2R_i$ satisfy CAR because the opposite-spin density parities commute with all these annihilators. In particular $\|R(f)\|\le\|f\|_2/2$ and $\|R(f)\|_A^2=\|f\|_2^2/4$. The same commutator norm bound holds for creators by adjunction. For a hopping eigenmode $a$ of energy $\lambda_a$ write $\mu_a$ for its unit spectral measure in the $A$ norm. Then
$$
(\omega-\lambda_a)^2\,d\mu_a(\omega)=U^2\,d\mu_{R_a}(\omega).
\tag{1}
$$
Averaging the left mode measures $\mu_a$ over the $2N$ spin modes and disorder gives exactly $\nu$. Summed residual measures are invariant under the same change of basis.

## Estimate for the cubic residual

We prove for fixed $0<b<1/8$
$$
\mathcal B\,\frac1{2N}\sum_{i,\sigma}\|P_b R_i\|_A^2
\le C(b^3+U^2).
\tag{2}
$$
Here are details for the thermal and spectral cutoffs.

**A high positive frequency factor.** For a linear field $X$, use $\epsilon$ for its free frequencies, equal to $\lambda$ for annihilators and $-\lambda$ for creators. If its coefficient vector $f$ is supported on $\epsilon\ge a>0$, then
$$
\|X\|_R\le (U/a+e^{-\beta a/4})\|f\|_2 .
\tag{3}
$$
Indeed let $X_s$ have its coefficients multiplied by $e^{-s\epsilon}$. For $Q={\bf1}_{(-\infty,a/2]}(\mathcal L)$, differentiate $e^{s\mathcal L}QX_s$. Only $U e^{s\mathcal L}Q[X_s,V]$ remains. The primitive vanishes at infinity, and integration bounds $\|QX\|_R$ by $U\|f\|_2/a$. Above the cutoff the weights $e^{-\beta E_n}$ in the squared norm are at most $e^{-\beta a/2} e^{-\beta E_m}$. This gives the second term by the operator norm.

**Subtract the contraction.** At fixed site let $p_i=({\bf1}_{h<0})_{ii}$ and let $\langle\cdot\rangle_0$ denote the filled negative-energy sea. In the product $ABC=c^\dagger_{i,\bar\sigma}c_{i,\bar\sigma}c_{i,\sigma}$ replace $AB$ by $AB-\langle AB\rangle_0$. This leaves a remainder $(p_i-1/2)c_{i,\sigma}$ in $R_i$. We use this multilinear subtraction also after cutting each vector into spectral pieces. The adjoint residual has the same form with a creator in the third slot, since it commutes with the even first pair.

Write $w_i(m)=({\bf1}_{|h|\le m})_{ii}$. For fixed $m$, $w_i(m)\to s([-m,m])$ and $p_i\to1/2$ in probability. Only the ordinary fixed-interval form of the [isotropic semicircle law](https://arxiv.org/abs/1110.6449) is needed. One may fill in the missing independent GUE diagonal, whose maximum absolute entry tends to zero in probability, compare resolvents at fixed imaginary part and use weak convergence at continuity points. Thus bounded moments converge too. Exchangeability lets us work at one site.

**Dyadic decomposition.** On $\|h\|\le4$, start with all three frequencies below $8b$ in absolute value. The subtracted product has norm at most $2 w_i(8b)^{3/2}$. For the other terms take the largest absolute frequency in $[M,2M)$, $M=8b,16b,\ldots$ up to 4. Choose the first slot in this shell, preceding slots below $M$ and later slots below $2M$. Split each slot further into $\epsilon\ge M/4$ or $\epsilon<M/4$. Each product has three coefficient norms bounded by $w_i(2M)^{1/2}$.

* If there is a high positive factor, move one such factor to the right. For the first slot this creator is in the occupied free band, so the contraction that appears on interchanging the first two slots cancels the subtraction exactly. For the second slot the annihilator is in the empty band, so its contraction vanishes. The last slot has different spin and can be used directly with the subtracted first pair. By (3) the resulting $R$ norm is bounded by
  $$
  2 w_i(2M)^{3/2}(4U/M+e^{-\beta M/16}).
  $$
* Otherwise one frequency is at most $-M$ and the other two are below $M/4$. Let $Y_s$ be the subtracted product with each coefficient multiplied by $e^{s\epsilon}$. The product of the three coefficient norms is at most $e^{-sM/2} w_i(2M)^{3/2}$. The contraction is invariant since it pairs opposite frequencies. Consequently $Y'_s=[Y_s,H_0]$. Differentiating $e^{-s\mathcal L}P_bY_s$ gives $-U e^{-s\mathcal L}P_b[Y_s,V]$. By the derivation rule and the single-field commutator estimate, $\|[Y_s,V]\|$ is at most twice the product of coefficient norms, including the subtraction. Integration to infinity gives
  $$
  \|P_bY_0\|_R\le 2U w_i(2M)^{3/2}/(M/2-b).
  $$

There are at most 24 pieces per shell. Take the triangle inequality in combined thermal and disorder squared-mean norm, applying the same proof to the adjoint. The event $\|h\|>4$ gives vanishing contribution by the GUE norm bound and the uniform original residual norm. For fixed $b$ there are finitely many terms before taking either limit. The contraction remainder vanishes, the low cube contributes $O(b^{3/2})$, and the other terms sum to at most
$$
C U\sum_{M\le 4}\frac{\min(1,M)^{3/2}}{M}=O(U)
$$
over the dyadic scales. Squaring proves (2).

## Transferring the window

Couple the empirical free spectrum to the interacting one by first picking $a$ uniformly and then drawing $\omega$ from $\mu_a$. Set $b=2\max(d,U^{2/3})$. If the indicators of $I_d$ disagree, one of the following accounts for that event.

1. $\lambda_a$ lies within $r$ of either endpoint. Its limiting mass is $O(r)$.
2. $|\omega|< b$ and $|\omega-\lambda_a|\ge r$. By (1) and (2) the limiting upper mass is $C U^2(b^3+U^2)/r^2$.
3. $|\omega|\ge b$ and $|\lambda_a|<d$. By (1) and the full residual norm the limiting upper mass is at most $s(I_d) U^2/b^2$.

Take $r=U^{2/3} b$. All three bounds are $O(U^{2/3} b)$ since $b^3\ge U^2$. The free empirical mass converges to $s(I_d)$. This proves the window estimate, including either endpoint convention in the free law. Taking $d=K U^{4/3}$ for a sufficiently large constant $K$ gives a strictly positive iterated lower mass, proving the gap bound.

## Checks and context

[Finite fully connected model calculations](https://arxiv.org/abs/2311.05749) and [mathematical analysis of the IPT solver](https://arxiv.org/abs/2406.03384) concern different routes to the transition. The estimate here is directly on the exact spectral measure. [The test](check.py) diagonalizes a small complex hopping example in full Fock space, checks (1) entry by entry and the norm identities, and checks the two frequency-cutoff mechanisms separately. Finite matrices cannot establish the limiting phases. Run `python -B -I -X utf8 check.py` with single-threaded BLAS and compare [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
