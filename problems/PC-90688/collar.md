# Averaging the projection radius

We give an alternative to the strong convergence of entire annulus kernels in [the transfer argument](transfer.md). Only the specific sequence of energy predictions needs a compactness estimate. The operator on the limiting spin law is obtained by conditioning in two disjoint annuli. This version avoids identifying the kernel of two sharp boundaries and uses no spectral facts about a conformal theory.

## 1. Weaker input on a collar

Keep the spin convergence and odds inputs of [the transfer argument, §1](transfer.md), but **replace** Theorem 16.5 there by a consequence of [Huang, Lemma 15.7 and Corollary 15.8, (15.24)](https://hexagonmath.org/pdf/2612.02399v2#page=92). In scaled coordinates let the inside and outside have a fixed positive gap. Let an open annular collar inside the gap have positive room on both sides. For each $\xi>0$ and every sufficiently fine mesh there is an approximation $P$ to a test $F$ on the inside, taking values in functions of spins in the collar, with
$$
 \|PF\|_2\le\|F\|_2,\qquad
 |\mathbb E[(F-PF)L]|\le \xi\,\mathbb E|F|\,\mathbb E|L|
                                                               \tag{A}
$$
for all outside tests $L$. For uniformly bounded $F$ the images $PF$ can be approximated in $L^2$ to arbitrary accuracy by a fixed finite family of bounded continuous cylinders on smooth compact tests in a slightly wider collar.

Here is the precise passage from the cited statement. Use $PF=\mathbb E[\mathbb E[F\mid W_0]\mid\sigma]$, with $W_0$ the finite noisy reading. The first assertion is contraction of conditional expectation, and the second is (15.24). The bin probabilities given the spins are bounded Lipschitz functions of finitely many box integrals of $X_r$, by convolution with the nondegenerate finite Gaussian law. The coefficients are bounded by $\|F\|_\infty$. Approximate them by a finite net. In [Huang §15](https://hexagonmath.org/pdf/2612.02399v2#page=88) the observation uses a field constant on each mesh cell, so a box integral first uses cell-average weights. Replacing them by the corresponding box indicator evaluated at the cell sites changes only $O(r^2)$ bounded weights on boundary cells, hence costs $O(r^{-1})$ in squared mean by the row bound below. Smooth each box test within the larger open collar. Indeed the normalized spin pairing is bounded by a constant times the kernel $\max(1,r/(1\vee |x-y|))^2$ relative to scaled counting measure, by (2) in [the bubble bound](bubble.md) and $s_r\asymp r^3\sqrt{g(r)}$. Its row sums on bounded sets are uniformly bounded. Thus the $L^2$ cost of the difference of linear tests is bounded by a constant times the scaled counting $L^2$ norm of their test difference, which can be made small in the limit superior by smoothing. Apply the Lipschitz bounds to obtain the asserted cylinder approximation. The $L^2$ contraction in (A) pertains to $PF$ **before** discretizing coefficients or smoothing tests.

## 2. Averaged annular vectors

Put $r_j=2^j$, $I=[1,3/2]$ with normalized Lebesgue measure $\lambda$, and $U=\{x:1<|x|<7/4\}$. Define, also for $3/2<t\le 13/8$,
$$
 f_j(t)=\mathbb E[\varepsilon_0\mid\sigma_{O_{\lceil t r_j\rceil}}],\qquad
 a_j^2=\int_I\|f_j(t)\|_2^2\,d\lambda(t).
$$
Each $f_j(t)$ depends only on the first exterior shell. Pointwise in $t$ the norms are nonincreasing in radius. The two-ball argument of [the transfer proof, §2](transfer.md) gives $a_j\ge c r_j^{-2}$. They also obey
$$
 \sup_{1\le t\le13/8}\|f_j(t)\|_\infty\le C a_{j-1} .         \tag{B}
$$
Indeed condition $f_{j-1}(3/2)$ further on the relevant exterior and use the fixed-gap density bound between the earlier shell and that exterior. The earlier $L^2$ norm at $3/2$ is no larger than its root mean square over $I$.

Let $\mathcal V$ be the closed linear span in $L^2(I\times\mathrm{law}(\Phi|_U))$ of
$$
 {\bf1}_J(t) B(\Phi)
$$
for subintervals $J\subset I$ and bounded continuous cylinders $B$ with smooth tests supported compactly in $\{\sup J<|x|<7/4\}$. Use analogous evaluations on $X_{r_j}$, whose inner products converge for all such fixed expressions by the spin convergence assumption. The following compactness is enough.

**Claim.** Whenever $j\to\infty$ and positive numbers $c_j$ satisfy $\sup_j a_{j-1}/c_j<\infty$, the vectors $f_j/c_j$ have a subsequence converging strongly to a member of $\mathcal V$, in the cylinder approximation sense of [the transfer proof, §2](transfer.md), now also integrating over $t$.

To prove the claim write $F(t)=f_j(t)/c_j$ and $v(t)=\|F(t)\|_2^2$. The vectors have uniformly bounded essential supremum by (B), say at most $K$. Take a fixed grid $t_i=1+i\delta$, $0\le i\le m+1$, with $\delta=1/(2m)$, $m\ge4$. For $i=0,\ldots,m-1$ use (A) with the source $F(t_i)$, a collar strictly between $t_{i+1}$ and $t_{i+2}$, and output tests on the exterior at $t_{i+2}$. The source and target can be padded by a fixed fraction of $\delta$ to accommodate rounding. Set $Z_i=PF(t_i)$. By nested conditioning the projection of $F(t_i)$ on the target is $F(t_{i+2})$. In particular
$$
 \|Z_i\|_2^2\le v(t_i),\qquad
 \mathbb E[Z_i F(t_{i+2})]\ge v(t_{i+2})-\xi K^2.
$$
It follows that $\|Z_i-F(t_{i+2})\|_2^2\le v(t_i)-v(t_{i+2})+2\xi K^2$. For $t_i\le t\le t_{i+1}$, nested orthogonal projections give $\|F(t)-F(t_{i+2})\|_2^2=v(t)-v(t_{i+2})$. Thus
$$
 \int_I \Big\|F(t)-\sum_{i=0}^{m-1}{\bf1}_{[t_i,t_{i+1})}(t)Z_i\Big\|_2^2
 \,d\lambda(t)\le 8K^2/m+4\xi K^2 .
$$
The sum telescopes since $v$ is decreasing. First choose $m$ large, then $\xi$ small. For each fixed grid, further approximate the $Z_i$ by the finite families from §1, keeping their supports strictly inside the next grid interval. These give finite approximating families in the defining class of $\mathcal V$, independent of $j$. Diagonal extraction at successively smaller errors makes a fixed approximant work on a subsequence at each error. Their limiting norms of differences equal those computed by the spin law, so the approximants are Cauchy in $\mathcal V$. This proves the claim, including convergence of norms.

## 3. Identifying the limiting transition

Let $J:\mathcal V\to L^2(\mathrm{law}(\Phi|_U))$ average over $I$. It is a contraction. In one limiting spin sample let $U$ be the inner annulus and $2U$ the outer annulus, expressed at twice the length scale with the same marginal law, as in [the transfer proof, §2](transfer.md). Let $K$ predict from the inner annulus to the outer and subtract the mean. The two annuli have positive gap. By the odds bound their joint law has bounded density relative to the product. This passes from the lattice by bounded continuous finite-dimensional tests and generation of the sigma fields. Thus $K$ is Hilbert–Schmidt. Put
$$
 T=J^* K J
$$
on $\mathcal V$, a compact operator.

Suppose $f_j/c_j$ and $f_{j+1}/c_j$ converge strongly to $u,v$ respectively. For a test $Z(t)={\bf1}_D(t) B(X_{r_{j+1}})$ in the defining class at the next scale, the inner product with $f_{j+1}/c_j$ is
$$
 \int_I\int_I
 \mathbb E[F(s) Z(t)]\,d\lambda(s)d\lambda(t).
$$
Indeed $Z(t)$ lies in the exterior used in $f_{j+1}(t)$ and in the exterior of every shell used for $f_j(s)$; both expectations against the respective projections equal the one against $\varepsilon_0/c_j$. For fixed cylinder approximants to $F$, joint spin convergence at the two scales passes the integral to the limit. The approximation errors are bounded by Cauchy–Schwarz. Since $F$ is centered, the resulting identity on the dense class says $v=Tu$.

## 4. Completing the substitution

At records and each fixed shift thereof, the assumption in the compactness claim follows from the backward bounds of [the transfer proof, §3](transfer.md) and monotonicity. The preceding identification therefore gives the same two-sided orbit. That section yields (5) for the averaged norms and hence $M(\lfloor c r_j\rfloor)\le C_c a_j$ by (B).

If (6) of the transfer proof failed for these norms, the argument there would again give a normalized strong limit of norm one and vanishing of all separated energy-spin correlations. The polynomial testing step (7) now uses a factor $\mathbf{1}_J(t)$ and spin tests supported above $\sup J$ in the annulus. Their pairings with $f_j(t)$ are exactly the pairings with $\varepsilon_0$ on $J$. The same close-pair estimate applies by Cauchy–Schwarz in the joint space with $t$ integrated. Polynomial approximation of the bounded cylinder functions is valid by the same exponential moment argument. Their defining linear span is dense in $\mathcal V$, a contradiction. Thus (6), the exterior estimate (1) and the [conditional all-label rotation result](rotation.md) follow.

This route needs a uniform finite noisy reading across a fixed open gap as in (A). It does not deduce such a reading from weak convergence of the spin law. It uses fewer parts of the same unrefereed preprint.
