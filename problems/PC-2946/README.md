# PC-2946 · Nested SK ground states on growing windows

Feng-Yuan Kuang (Huazhong University of Science and Technology) · AI-assisted research with OpenAI Codex

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002946/) · [Read on metastates](https://arxiv.org/abs/1407.4136) · [Earlier solution #4949](https://github.com/OpenRSI-Foundation/physics-commons/issues/4949)

**Scope.** The fixed-window question was answered in [Q. Qian's pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/479efedcd68b9f4b35a1011a1f03acf663f79a66/problems/PC-002946-nested-sk/README.md) using a recent ground-energy variance estimate. The results below are proposed extensions. The almost-sure result with ordinary weights still depends on that estimate. The almost-sure result with harmonic weights needs no such estimate and does not settle the original ordinary average by itself.

## Statements

Use a single nested Gaussian array as in the question. Write $s^{(n)}$ for either maximizing spin vector and
$$
 G_n=\max_s n^{-1/2}\sum_{i<j\le n}J_{ij}s_i s_j .
$$
For $M\le n\le L$ record the first $M$ spins modulo simultaneous sign reversal. Normalize the empirical weights to mass one. Let $U_M$ be the uniform distribution of the $2^{M-1}$ pairs. Almost surely the total variation distance of the empirical law from $U_M$ tends to zero in each of these regimes, uniformly over the specified windows.

* With weights $1/n$, for $2\le M\le a\log_2\log L$, for every $0<a<1$.
* With weights one, for $2\le M\le a\log_2 L$, for every $0<a<4/15$, assuming $\operatorname{Var}G_n\le Cn^{7/15}$. In addition, for fixed $M$ the ordinary mean squared error of each pair frequency is $O_M(L^{-4/15})$, removing the logarithmic factor of #4949.

The second input is [Aronow and Lopatto, Theorem 1.3](https://arxiv.org/pdf/2609.09103#page=5), using [Lopatto](https://arxiv.org/abs/2607.11756). These preprint dependencies have not been independently verified here. The argument works with any fixed variance power saving $\delta\in(0,1)$ in $Cn^{1-\delta}$, replacing $4/15$ everywhere by $\delta/2$.

## Common edge and vertex support

Fix $e=12$. Write $f_n=s^{(n)}_1s^{(n)}_2$ and $h_n=\mathbb E_e f_n$ for averaging out only $J_e$. We use the two reductions from #4949, with details to specify their constants and the additional orthogonality.

Given all other bonds, $f_n$ is the sign of $J_e-t$ by comparison of the two affine optima. Thus $\mathbb E_e|f_n-h_n|=4\Phi(t)\Phi(-t)\le C\cdot2\varphi(t)=C\mathbb E_e[J_e f_n]$ for normal cdf and density $\Phi,\varphi$. Exchangeability and a Gaussian union bound give
$$
 \mathbb E[J_e f_n]=\sqrt n\,\mathbb E G_n/\binom n2\le C/\sqrt n .
$$
Here $\mathbb E G_n=O(n)$ since each of $2^n$ energies has variance $(n-1)/2$.

Use the orthonormal product Hermite expansion $G_n=\sum c_{n,\alpha}H_\alpha$. Gaussian integration by parts, justified by Lipschitz dependence, yields
$$
 h_n=\sqrt n\,\mathbb E_e[J_e G_n]
     =\sqrt n\sum_{\alpha_e=1}c_{n,\alpha}H_{\alpha-\mathbf1_e}.
$$
Let $w_{n,v}$ be the squared norm contributed by indices $\alpha$ using exactly $v$ incident vertices **before** removing $e$. Equivalently adjoin $\{1,2\}$ to the support of each residual index. Hence different $v$ are orthogonal even between sizes on the common array. We have $\sum_v w_{n,v}\le1$. Also $w_{n,2}=0$ since a nonzero coefficient of $G_n$ must have even total degree at each vertex, by the bond gauge flip at that vertex. In particular the would-be lone linear edge is impossible.

For $m<n$, projection onto internal bonds of $[m]$ retains the fraction
$$
 \rho_v=\frac{\binom{m-2}{v-2}}{\binom{n-2}{v-2}}
$$
of squared mass in class $v$, zero if $v>m$. This uses permutations fixing vertices 1 and 2. As $v\ge3$, $\rho_v\le m/n$. Projecting $h_n$ and testing against $f_m$ gives
$$
 |\mathbb E f_n f_m|\le C n^{-1/2}+\sqrt{m/n}. \tag{1}
$$
This is sufficient for logarithmic sampling.

For ordinary sampling, sum over all distinguished edges as in #4949. A coefficient with $v$ vertices has at most $v^2/2$ degree-one edges. Thus
$$
 \sum_v w_{n,v}/v^2 \le \frac{\operatorname{Var}G_n}{n-1}.
$$
Now compare **two** support-weighted expansions. For $u=1-m/n$,
$$
\begin{aligned}
 |\mathbb E h_n h_m|
 &\le \sum_{v\ge3}\sqrt{\rho_v w_{n,v}w_{m,v}}\\
 &\le C u^{-2}
 \left(\frac{\operatorname{Var}G_n}{n-1}
       \frac{\operatorname{Var}G_m}{m-1}\right)^{1/2} .
\end{aligned} \tag{2}
$$
Indeed $\rho_v\le\exp[-u(v-2)]$, so factor out $\sup_v v^2\sqrt{\rho_v}\le Cu^{-2}$ and use Cauchy–Schwarz. Since $h_n$ does not use $J_e$, $\mathbb E h_n f_m=\mathbb E h_n h_m$. Restoring $f_n$ costs at most $C/\sqrt n$.

For $m\le n/2$, the sum of (2) under the variance power hypothesis is $O(n^{1-\delta})$. For $m> n/2$ sum $\min(1,Cn^{-\delta}(n/(n-m))^2)$ by splitting at $n-m=n^{1-\delta/2}$. The sum is $O(n^{1-\delta/2})$. These bounds absorb the restoration cost and have no harmonic logarithm. Even the older qualitative input $\operatorname{Var}G_n=o(n)$ suffices for ordinary fixed-window convergence in mean square by first removing $m<\epsilon n$ and $m>(1-\epsilon)n$, then sending $\epsilon$ to zero. See [Chen, Handschy and Lerman](https://arxiv.org/abs/1609.04368) for zero-field superconcentration. Their pure quadratic covariance normalization gives the same order after a constant rescaling and a configuration-independent diagonal Gaussian.

## Many window coordinates

All nonconstant characters of the window quotient are even products $Y_n=\prod_{i\in S}s_i^{(n)}$, $k=|S|\ge2$. They are centered by gauge symmetry. For $m<n$, sample $k$ indices in $[m]$ with and without replacement in the product of $s_i^{(n)}s_i^{(m)}$. Distinct-index expectations agree by exchangeability for even products. With replacement the expectation is the $k$-th moment of the empirical overlap, bounded by its second moment. The collision error is at most $k(k-1)/m$. Consequently
$$
 |\mathbb E Y_nY_m|\le |\mathbb E f_n f_m|+(1+M^2)/m.
$$
The ordinary weighted empirical character has second moment at most
$$
 C[L^{-\delta/2}+(1+M^2)\log L/L],\qquad M\le L/2 .
$$
For harmonic weights and $M\le\sqrt L$, the normalizer is at least $(\log L)/2$. In the double sum with weights $1/(mn)$, the square-root term in (1) sums to $O(\log L)$, the restoration term is summable and the collision term is $O((1+M)\log L)$ by summing $m^{-2}$ from $M$. Including the diagonal gives second moment at most $C(1+M)/\log L$.

For any empirical law $\nu$, character orthogonality and Cauchy–Schwarz give $4\|\nu-U_M\|_{\rm TV}^2\le\sum_{S\ne\varnothing}|\widehat\nu(S)|^2$ on the quotient. This costs only one factor $2^{M-1}$ in the squared estimate.

For the ordinary case take $L_j=\lfloor j^r\rfloor$ with $r(\delta/2-a)>1$. For the harmonic case take $L_j=\lfloor\exp(j^r)\rfloor$ with $r(1-a)>1$. At endpoint $L_j$ use the largest window permitted at $L_{j+1}$. The squared TV estimates are summable, hence the endpoint distances tend almost surely to zero. Projection controls every smaller window except for the extra initial indices starting before that largest window. These have vanishing relative weight, bounded by $O(M/L_j)$ or $O(\log M/\log L_j)$ respectively for that largest window. The additional indices through $L_{j+1}$ also have vanishing relative weight since $L_{j+1}/L_j\to1$ in the ordinary case and $\log L_{j+1}/\log L_j\to1$ in the harmonic case. This interpolates all sizes. A countable set of rational $a$ suffices.

## Checks

Run **python -B -I -X utf8 check.py** for a small exact enumeration with integer test bonds and a separate projection/sum check. These tests are independent of the asymptotic variance hypothesis. [Output](check_output.txt) · [Work record](log.md)
