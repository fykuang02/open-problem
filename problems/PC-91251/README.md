# Exact variational force matching through the two central wells

Partial result for [PC-91251](https://github.com/OpenRSI-Foundation/physics-commons/issues/10972). Consider the symmetric statistical model $\Sigma=I_N$, $\mathbf m=\mathbf1$, with all $N\ge3$, $2\le k<N$, and fixed $0<p<1/2$. Use the full Lipschitz-constrained variational class in the question. No reduction of the minimization to functions of block sums is made.

## Main results

Write $B=\binom{N-1}{k-1}$, $p_+=p$, $p_-=1-p$, $h=\log(p/(1-p))$, and $\gamma=k^2/(2k-1)>k/2$. Let $U$ be the exact force-matching minimizer, $U(0)=0$. Write
$$
U_0(x)=\tfrac12|x|^2-\frac1B\sum_{|S|=k}\log\left(pe^{a\sum_{i\in S}x_i}+(1-p)e^{-a\sum_{i\in S}x_i}\right)
$$
for the trial function in the proposal. For any fixed $\sqrt{k}<b<\sqrt{2\gamma}$ define
$$
\mathcal D_b=\{x:\ \text{for every } S,\ |S|=k,\quad
 \min_{s=\pm1}|x_S-sa\mathbf1|\le ba\}.
$$
It contains the line between the centers and neighborhoods of radius proportional to $a$ around that line. Constants below may depend on $N,k,p,b$.

1. The minimum loss has the sharp equivalent
$$
\min \mathcal L_{\rm FM}=
 \frac{N}{B}\sqrt{\frac{2\pi p(1-p)}{k}}\ a e^{-ka^2/2}\left(1+O(a^{-2})\right).
$$
In fact the possible improvement over $U_0$ in absolute loss is at most $Ca^2 e^{-\gamma a^2}$.
2. For some $c>0$, $\sup_{\mathcal D_b}|U-U_0|\le C e^{-ca^2}$. In particular
$$
\int_{\mathcal D_b\cap\{s\sum_i x_i>0\}} e^{-U(x)}dx
=(2\pi)^{N/2} e^{Na^2/2}p_s^{N/k}(1+O(e^{-ca^2})).
$$
The actual potential difference at the two centers and the free-energy difference restricted to this region both converge to $(N/k)\log[(1-p)/p]$.
3. Failure of the proposed half-space bound in this subfamily would require a separate low minimum outside $\mathcal D_b$ on the positive side (possibly constrained to the separating plane). Its value must be at most $-Na^2/2+N\log a+O(1)$ along a subsequence. We do **not** prove absence of that competing mass.

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10972) computes the diagonal trial's half-space ratio and reports numerical fits in reduced spaces. The estimates above concern the unrestricted block functions of the actual optimizer and isolate where the passage to full partition functions can fail. The distinction matters in view of the limitations of Fisher divergence for multimodal measures discussed by [Koehler, Heckett and Risteski](https://arxiv.org/abs/2210.00726) and the literature on [score matching blindness](https://openreview.net/pdf?id=Ij8G_k0iuL).

## 1. A symmetric representation without a ridge constraint

Generate the data as $X_i=aS_0+Z_i$ with a common sign $S_0$ of probabilities $p_s$ and independent standard normals $Z_i$. For a block $T$ put
$$
m_T=\mathbb E[S_0\mid X_T]=\tanh(a\sum_{j\in T} X_j+h/2),
\qquad e_T=S_0-m_T .
$$
For $U=|x|^2/2+V$, minimizing the specified loss is equivalent to minimizing
$$
R(V)=\sum_i\mathbb E(aS_0+\partial_i V)^2.
$$
By orthogonal projection the difference $R-\mathcal L_{\rm FM}$ is the same for all $V$ and equals $Na^2\mathbb E e_{[N]}^2$. Use of the sign here is a mathematical representation of the objective.

Existence and uniqueness up to a constant follow as in the question by compactness, weak lower semicontinuity and strict convexity in the gradient. Average a minimizing decomposition over permutations of sites and over internal coordinate orders, preserving the caps and zero values. By uniqueness this represents the same $U$, now with a common symmetric block function $v$. Let $v_0$ denote the summand of $U_0$ excluding the quadratic part, with its factor $1/B$, and set $w=v-v_0$. Write
$$
d_{iT}=\partial_i w(X_T),\quad D_i=\sum_{T\ni i}d_{iT},\qquad
A_i=\frac aB\sum_{T\ni i}e_T.
$$
The sign residual is $A_i+D_i$. For blocks $T,T'$ containing $i$, given the sign and coordinates in their intersection, the two derivatives are conditionally independent for distinct blocks and have the same conditional mean by symmetry. Consequently their cross expectation is nonnegative. In particular
$$
\sum_i\sum_{T\ni i}\mathbb E d_{iT}^2\le\sum_i\mathbb E D_i^2=\|D\|^2. \tag{1}
$$
This prevents cancellation between overlapping changes of the symmetric potentials.

## 2. Distinct-block error estimate

For distinct blocks $T,T'$ of size $k$ with intersection size $r$, and any $0\le t\le2$,
$$
|e_T|\le C_p\exp(-t S_0 a\sum_{j\in T}X_j).
$$
This follows directly from the logistic function on the two half-lines. Multiplication and Gaussian integration give
$$
\mathbb E|e_T e_{T'}|\le C_p^2\exp\{[-2kt+(k+r)t^2]a^2\}
 \le C_p^2 e^{-\gamma a^2}
$$
at $t=k/(k+r)$, since $r\le k-1$. The same estimate holds for two copies of a single block sharing exactly $r$ coordinates and the sign, independent in the remaining coordinates. In particular
$$
\|\mathbb E[e_T\mid S_0,X_{T'}]\|_2^2\le C e^{-\gamma a^2}
\quad(T\ne T').
$$
Indeed square by introducing just such a conditional copy. In contrast, $\mathbb E[e_T d_{iT}]=0$ exactly by conditioning on $X_T$. Applying Cauchy–Schwarz to the off-diagonal terms and then (1) gives
$$
|\langle A,D\rangle|\le Ca e^{-\gamma a^2/2}\|D\|.
$$
By comparison with the feasible $U_0$, $\|D\|^2+2\langle A,D\rangle\le0$. Hence
$$
\|D\|^2\le Ca^2e^{-\gamma a^2},\qquad
0\le R(V_0)-R(V)\le Ca^2e^{-\gamma a^2}. \tag{2}
$$
No interior-point assumption on the minimizing slopes is needed.

The diagonal terms give $\|A\|^2=(Na^2/B)\mathbb E e_T^2+O(a^2e^{-\gamma a^2})$. By the density of $z=a\sum_{j\in T} X_j$ and the conditional variance,
$$
\mathbb E e_T^2=\frac{2\sqrt{p(1-p)}\,e^{-ka^2/2}}{a\sqrt{2\pi k}}
 \int_{\mathbb R}\frac{e^{-z^2/(2ka^2)}}{\cosh(z+h/2)}\,dz .
$$
The integral is $\pi+O(a^{-2})$ by the finite second moment of the integrand without its Gaussian factor. The full-block subtraction has the same expression with $k$ replaced by $N$. Since $N/2>\gamma$, this proves the minimum loss formula.

## 3. From the gradient estimate to the depths

For the two $k$-balls of radius $ba$ about $\pm a\mathbf1$ the block marginal density has lower bound $c_p e^{-b^2a^2/2}$. Equations (1)–(2) thus imply an unweighted integral bound of $Ca^2 e^{-(\gamma-b^2/2)a^2}$ for $|\nabla w|^2$ on either ball. After rescaling by $a$, Poincaré's inequality gives an exponentially small squared distance from the ball mean, absorbing polynomial factors. The rescaled potential has Lipschitz constant at most $Ca^2$. An oscillation $M$ from the mean at any point gives an oscillation at least $M/2$ on a portion of the ball of volume at least $c\min(1,M/a^2)^k$ by the ball geometry. This proves an exponentially small uniform deviation. Both balls contain zero, and $w(0)=0$, so both means are exponentially small. Summing the fixed number of block bounds proves the uniform assertion.

For completeness, set $y=x/a$. Up to a bounded additive term, $a^{-2}U_0(ay)$ has the following profile (the error after scaling is $O(a^{-2})$):
$$
\Phi(y)=\tfrac12|y|^2-B^{-1}\sum_T\left|\sum_{j\in T}y_j\right|
=\min_{\epsilon_T=\pm1}\{\tfrac12|y-d_\epsilon|^2-\tfrac12|d_\epsilon|^2\},
\qquad d_{\epsilon,i}=B^{-1}\sum_{T\ni i}\epsilon_T .
$$
Only the two constant sign patterns attain $|d_\epsilon|^2=N$: equality forces all blocks through each site to agree and the incidence graph is connected. Therefore outside fixed small balls about $\pm\mathbf1$ the profile exceeds $-N/2$ by a fixed positive amount and has quadratic tails. Both balls, if small enough, scale into $\mathcal D_b$. Near $s\mathbf1$ all block sums have sign $s$ and magnitude bounded below. There
$$
U_0(x)=|x-sa\mathbf1|^2/2-Na^2/2-(N/k)\log p_s+O(e^{-ca^2}).
$$
This gives the stated restricted integrals by Gaussian integration and the uniform estimate.

## 4. What remains

If the half-space inequality fails, the positive integral must exceed the restricted positive integral by at least $c e^{Na^2/2}$ along a subsequence: use the restricted negative integral as a lower bound for the denominator and $p/(1-p)>(p/(1-p))^{N/k}$. From the individual slope caps, $U(x)\ge |x|^2/2-Ca|x|$, so the part beyond a sufficiently large fixed multiple of $a$ is negligible. The remaining exterior volume is at most $Ca^N$. Thus the minimum over the closed positive half-space outside the interior of $\mathcal D_b$ is at most $-Na^2/2+N\log a+O(1)$. The boundary of $\mathcal D_b$ itself has an order-$a^2$ energy margin by Section 3, proving separation. This is a necessary obstruction only. Neither the total exterior mass nor the general correlated case has been settled.

Run `python -B -I -X utf8 check.py` in this directory. The [standard-library tests](check.py) check finite sign patterns, product-law inequalities and the one-block normalization. The quadrature is diagnostic only. [Output](check_output.txt) · [Work log](log.md).
