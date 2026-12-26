# PC-90909 · Uniqueness for Gaussian orthogonal dynamics with linear growth

**Answer to the stated yes/no question: yes.** In fact the indicated operator generates a quasicontraction semigroup. The proof uses a regularizer commuting with the conditional projection. The adjoint bound alone would leave a domain problem. We also give a sufficient condition for the ordinary Dyson identity and an obstruction for rough data. These last two results concern the application, beyond the uniqueness question.

[Problem and hypotheses](https://openrsi.foundation/openrsi-physics/commons/p/PC-090909/) · [Community formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/7930). See [Widder, Lemmas III.1–4 and §IV](https://arxiv.org/abs/2607.25855) for weak existence and the motivation, and [Widder, Theorem I.2](https://arxiv.org/abs/2610.18647) for the bounded-field strong result. We retain the product Gaussian and coordinate projection throughout.

**Overlap found during the final literature check.** [Bo Chen, #8674](https://github.com/OpenRSI-Foundation/physics-commons/issues/8674) and the [pinned proof](https://github.com/bochencs/pc90909-gaussian-zwanzig-weak-uniqueness/blob/97f2f2d2c2ab3f6ec2b706ef0408fb0f20c32b1a/PROOF.md) also give uniqueness, closure and semigroup generation via cutoffs and a time primitive. We make no priority claim for these conclusions. The distinct points here are the simultaneous core argument using a commuting regularizer and, especially, the observation estimates and obstruction in §§3–4.

## 1. Fixing the two graph domains

Write $H=L^2(\gamma_n)$, $P=E_y$, $Q=1-P$, $L=\overline{F\cdot\nabla|_{C_c^1}}$ and $A=\overline{QL}\,Q$. Assume real $C^1$ coefficients, $M=\|DF\|_\infty<\infty$ (operator norm) and $2\omega_F=\operatorname{ess\,sup}(z\cdot F-\operatorname{div}F)<\infty$. The last integrand has zero Gaussian mean by cutoff integration, so $\omega_F\ge0$.

Conjugate by multiplication by $\sqrt{\rho}$ onto Lebesgue $L^2$. In this section we keep the names of operators after conjugation. Now $P$ is the identity in $x$ times the orthogonal projection onto the normalized oscillator ground state in $y$. It preserves Schwartz space $\mathcal S$. The differential expression and its formal adjoint are

$$
 K=F\cdot\nabla+z\cdot F/2,\qquad
 K^\#=-F\cdot\nabla-\operatorname{div}F+z\cdot F/2 .
$$

Both map $\mathcal S$ continuously into $L^2$ by the growth bounds. Cutoffs give $\mathcal S\subset D(L)$ with $L=K$ there, and testing against the original core gives $\mathcal S\subset D(L^*)$ with $L^*=K^\#$ there. In particular $QL$ is closable since its adjoint contains $L^*Q$ on $\mathcal S$. Put $B_0=QKQ$ and $C_0=QK^\#Q$ on $\mathcal S$. They are formal adjoints, each bounded above in real part by $\omega_F$ in quadratic form, by integration by parts on $Qh$.

**Commutator estimate.** Use $J_s=e^{-sN}$, $N=-\Delta+|z|^2/4-n/2$. In the tensor Hermite basis $N$ counts total degree and $P$ selects zero $y$ degree. Thus $J_s Q=QJ_s$, $J_s\to I$ strongly, and $J_s:L^2\to\mathcal S$ for $s>0$. The last property and convergence in Schwartz topology on $\mathcal S$ follow from the rapidly decreasing Hermite coefficients (equivalently the norms of all powers of $1+N$). With $r=e^{-s}$ the Mehler kernel is

$$
 j_s(z,w)=\{2\pi(1-r^2)\}^{-n/2}
 \exp(-a|z-w|^2-b|z+w|^2),\quad
 a=\frac{1+r}{8(1-r)},\quad b=\frac{1-r}{8(1+r)} .
$$

For $[K,J_s]=KJ_s-J_s K$ integrate by parts in $w$. Its kernel divided by $j_s$ is

$$
 -2a(F(z)-F(w))\cdot(z-w)
 -2b(F(z)+F(w))\cdot(z+w)
 +\operatorname{div} F(w)+\frac{z\cdot F(z)-w\cdot F(w)}2 .
$$

For $0<s\le1$ its absolute value is bounded by $C(1+|z-w|^2/s+s|z+w|^2)$. Indeed $a\asymp 1/s$, $b\asymp s$, the drift difference costs $M|z-w|$, and the potential difference costs at most $C|z-w|(1+|z-w|+|z+w|)$. Absorb the polynomial into half the exponent. The remaining kernel is dominated by $Cs^{-n/2}\exp(-c|z-w|^2/s)$, with both Schur integrals uniformly bounded. The same holds for $[K^\#,J_s]$ by reversing the drift and adding the bounded multiplication commutator from $\operatorname{div} F$. Neither estimate differentiates the divergence. On $\mathcal S$ both commutators tend to zero in $L^2$ by Schwartz convergence, hence their bounded extensions tend strongly to zero everywhere.

For $h\in D(C_0^*)$, pairing against any Schwartz test and using $[K,J_s]^*=-[K^\#,J_s]$ gives

$$
 B_0 J_s h=J_s C_0^*h+Q[K,J_s]Qh .
$$

Thus $J_s h$ approximates $h$ in the maximal graph and $\overline{B_0}=C_0^*$. Interchanging the two expressions gives $\overline{C_0}=B_0^*$. To identify the actual operator, observe

$$
 B_0\subset A\subset C_0^* .
$$

For the right inclusion take $h\in D(A)$ and $u_i\in D(L)$ with $u_i\to Qh$, $QLu_i\to Ah$. Pair with $\phi\in\mathcal S$ using $Q\phi\in D(L^*)$. The limit pairs $Qh$ with $K^\#Q\phi$, as required. As $A$ is closed (composition of a closed operator after a bounded one), both inclusions yield $A=\overline{B_0}$. The same sandwich identifies $\overline{QLQ}$ on its natural domain. This step precludes an extra boundary condition at infinity.

## 2. Dense backward range

Both $A$ and $A^*$ have real part at most $\omega_F$ by the two core statements. For real $\lambda>\omega_F$, $\lambda-A$ is bounded below by $\lambda-\omega_F$, has closed range and has dense range by the adjoint estimate. By the maximal dissipativity theorem $A$ generates $V(t)$ with $\|V(t)\|\le e^{\omega_F t}$. Its Hilbert adjoint semigroup is strongly continuous.

For $h$ in the dense span $C_c^1(0,T)\otimes D(A^*)$, put

$$
 v(t)=\int_t^T V(s-t)^*h(s)\,ds .
$$

The integral exists in the adjoint graph norm, $v(T)=0$, and differentiation gives $-v'-A^*v=h$. Thus the specified backward range is dense. A homogeneous weak solution is orthogonal to this dense set and vanishes. For general data the unique representative continuous into $H$ is

$$
 u(t)=V(t)g+\int_0^t V(t-s) f(s)\,ds .
$$

Indeed approximate by graph-domain initial data and smooth graph-domain forcing, integrate by parts against every allowed test, then pass by the semigroup bound. No maximal $L^2$ regularity of the backward problem is needed.

## 3. An ordinary Dyson identity with one Gaussian derivative

Return to Gaussian variables. For $h\in QH\cap H^1_\gamma$ we claim

$$
 U(t)h=V(t)h+\int_0^t U(t-s)\,\mathcal O V(s)h\,ds ,
 \qquad \mathcal O h=E_y(F\cdot\nabla h),
$$

where $U$ is the full transport and the observation is extended in the Gaussian Sobolev norm. There are three domain details.

* **Observation.** In all components replace $F(x,y)$ by $F(x,y)-F(x,0)$ at a cost at most $M\sqrt{n-m}\|\nabla h\|$ in the norm of the average, by conditional Cauchy–Schwarz. The remaining $x$ part vanishes since $E_y\nabla_x h=0$. The $y$ part is $F_y(x,0)\cdot E_y(yh)$ by Gaussian integration by parts, bounded in norm by $C\|(1+|x|)h\|$. The latter is controlled by the Sobolev norm since $\|x_i h\|^2\le\|h\|^2+2\|x_i h\|\|\partial_i h\|$ first on polynomials and then by density. This proves boundedness to $H$.
* **Propagation.** Write $\Pi_k$ for total Hermite degree at most $k$. Solve $w_k'=\Pi_k Q Lw_k$, $w_k(0)=\Pi_k h$ in its finite $Q$ space. Use $\partial_i\Pi_k=\Pi_{k-1}\partial_i$ and $\partial_i Q=Q\partial_i$ for resolved coordinates, $\partial_i Q=\partial_i$ for unresolved ones. In the derivative energy pairing the lower projection drops out, and for resolved derivatives so does $Q$ since $\partial_i w_k\in QH$. The remaining terms are the transport of each derivative and $(DF)^T\nabla w_k$. Hence
$$
 \|w_k(t)\|\le e^{\omega_F t}\|h\|,\quad
 \|\nabla w_k(t)\|\le e^{(\omega_F+M)t}\|\nabla h\| .
$$
  To pass to the limit, pair against fixed polynomials, which form an adjoint core by Hermite truncation in conjugated Schwartz space. These scalar functions are equi-Lipschitz for large $k$ since their derivatives pair $w_k$ with the fixed adjoint test. Diagonal compactness gives pointwise weak convergence on a subsequence, uniformly in scalar tests by the norm bound. The integrated weak equation extends by graph density to $D(A^*)$. Testing with $V(t-s)^*\phi$ for $\phi\in D((A^*)^2)$ (a $C^1$ graph-norm test, approximable by time interpolation) identifies the limit with $V(t)h$. Weak lower semicontinuity at each time gives the same gradient estimate. The trajectories are Sobolev-measurable by pointwise Hermite truncation.
* **Full domain.** For $v\in D(A)\cap QH\cap H^1_\gamma$, the conjugated-back $J_s v$ converges both in the graph of $A$ by §1 and in $H^1_\gamma$ by Hermite weights. On these smoothed functions $LJ_s v=AJ_s v+\mathcal O J_s v$. Closedness of $L$ yields $v\in D(L)$ and $Lv=Av+\mathcal O v$. For polynomial $Q$ data, $V(s)$ preserves $D(A)$ and $QH$ (the latter follows by the block decomposition). Differentiate $U(t-s)V(s)h$ and integrate. The derivative is bounded on finite intervals by the preceding estimates, so scalarization and the mean value bound give a Lipschitz path. The fundamental theorem then applies even without assuming prior continuity in the full transport graph norm. Finally approximate arbitrary $QH^1_\gamma$ data by $Q$ polynomials using the uniform estimates.

## 4. Why weak uniqueness alone does not license this integrand

Take $F=(y,-x)$ with one resolved coordinate. At total Hermite degree $d$ let $e_j$ have $y$ degree $j$, in normalized probabilists' convention. Then $Le_j=t_j e_{j+1}-t_{j-1}e_{j-1}$ with $t_j=\sqrt{(d-j)(j+1)}$ and endpoint terms zero. Delete $j=0$ for the compressed block. For $d=2l+1$ its unit kernel vector $v_d$ has only odd indices, with ratios $v_{2k+1}/v_1=\prod_{i=1}^k t_{2i-1}/t_{2i}$. Put $b_j=4^{-j}\binom{2j}{j}$. Direct multiplication gives

$$
 |v_1|^{-2}=\frac1{b_l}\sum_{k=0}^l\frac{b_{l-k}}{(2k+1)b_k}.
$$

Here $v_1$ denotes the first component at fixed $d$. By Wallis estimates $b_j\asymp (1+j)^{-1/2}$, so the sum is comparable to $\sum_{k=0}^l((1+l-k)(1+k))^{-1/2}\asymp1$ (split at the midpoint). Thus $|v_1|^2\asymp d^{-1/2}$.

Now $h=\sum_{d\ {\rm odd}}d^{-3/4}v_d$ belongs to $QH$. Closedness gives $Ah=0$, hence $V(t)h=h$ and $h$ lies in every power domain of $A$. But the formal resolved coefficients of $PLh$ have squared sum $\sum_d d^{-3/2}d|v_1|^2=\infty$. Even the closure of $PL$ cannot act on $h$, since each coefficient is forced by testing against the corresponding resolved polynomial in $D(L^*)$. An ordinary $H$-valued observation along this orbit fails everywhere. Distributional or jointly regularized memory formulas are a separate question.

## Checks and scope

[Reproduction](check.py) · [Output](check_output.txt) · [Research record](log.md). Finite rotation blocks check the sign, the Dyson integral, the density weight and the borderline divergent series. Only the commutator and graph proof establishes uniqueness. Neither arbitrary non-Gaussian projections nor vector fields with unbounded Jacobian are covered.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
