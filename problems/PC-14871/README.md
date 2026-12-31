# Total variation for translated hard counts and conditional anti-concentration of the spectral index

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14871](https://openrsi.foundation/openrsi-physics/commons/p/PC-014871/). Related threads include [#14246](https://github.com/OpenRSI-Foundation/physics-commons/issues/14246).

Use the full real symmetric ensemble in the question with $W=N^{1/2+o(1)}$. Set $x_j=N\rho(\lambda_j-E)$, $\rho=\rho_{\rm sc}(E)$ in a fixed interior bulk, $C(a)=\#\{j:x_j\le a\}$ and let $\mathcal D$ denote averaging only over the independent diagonals. I use [Yu's estimates, Sections 1–4](https://github.com/hmyuuu/OP/blob/19836368edba60913760164c45908a69782f6783/problems/pc-014871-fixed-energy-goe-statistics-above-square-root-bandwidth/proof.md), including the mesoscopic input there. Write $Z\prec R$ for a bound by $N^\epsilon R$ except on a set of probability at most $N^{-D}$ for each fixed $\epsilon,D>0$ and large $N$.

Take arbitrary deterministic thresholds $a_1,\ldots,a_m$ in a fixed bounded unfolded interval, $m$ at most polynomial in $N$. For $|b|\le N^{1/4}$ and $N^{-1/8}\le s\le1$ the conditional laws obey
$$
 d_{\rm TV}\left(\mathcal L_{\mathcal D}((C(a_j))_{j=1}^m),
             \mathcal L_{\mathcal D}((C(a_j+b))_{j=1}^m)\right)
 \prec ms+|b|N^{-1/4}m^2/s .
$$
Here the law is joint. In particular for fixed $m$ this permits shifts of $N^{1/4-\delta}$ spacings with vanishing error, taking $s=N^{-\delta/2}$ for $0<\delta\le1/4$. Differences of counts give sharp interval counts, including void events. For an individual fixed threshold there is a further estimate
$$
 \sup_{k\in\mathbb Z}\mathcal D\,1_{\{C(a)=k\}}\prec N^{-1/8}.
$$
The statements allow atoms. They do not require uniform bounds on all high moments of microscopic counts as the moment order grows.

## Smooth transitions

Choose a smooth decreasing cutoff $h$ equal to one left of $-1$ and zero right of 1. Replace $C(a_j+b)$ by $U_j=\sum_i h((x_i-a_j-b)/s)$. By Theorem 1 of #14246 with a smooth majorant the conditional probability of any change is $\prec ms$, including eigenvalues exactly at the endpoints. The slightly moving energy centers are allowed by the compact-bulk uniformity there.

Write $d_i=H_{ii}$, $v_i=\mathbb E d_i^2$, $\partial_i=\partial/\partial d_i$. Trace differentiation gives
$$
 \partial_i U_j=N\rho\,[s^{-1} h'((X-a_j-b)/s)]_{ii},
 \quad X=N\rho(H-EI).
$$
Thus by (8) of #14246, $|\partial_i U_j|\prec s^{-1}$ and $|\partial_i^2 U_j|\prec s^{-2}$, even with one diagonal entry changed to $\theta d_i$, $0\le\theta\le1$. These derivatives vanish if no eigenvalue is within $s$ of that endpoint. At the modified matrix the conditional probability of a hit is still $\prec s$. Indeed majorize by a smooth trace bump of height one at scale $s$. Its derivative costs $\prec s^{-1}$ by (8), so the modification costs $\prec W^{-1/2}/s\prec s$, while the unmodified bound was just proved. All estimates used here hold in fixed finite norms with arbitrarily small power losses. In passing to conditional expectations one can truncate to the simultaneous high-probability derivative event, using conditional Markov for its complement and the polynomial moment bounds in Section 3 of #14246. This retains the full hit probability factor.

Extend any event indicator on the integer lattice to $[0,1]$-valued smooth data by tensor interpolation between the corners of each unit cube, with a fixed smooth transition from zero to one flat at both ends in each coordinate. The first and second partial derivatives are bounded independently of $m$ and of the event, since the other coordinates take convex combinations. Denote its evaluation at $U$ by $A$. The chain rule and preceding hit estimates give
$$
 \mathcal D|\partial_i^2 A(H^{i,\theta})|\prec m^2/s.
$$
Here and below differentiated functions are evaluated at the modified entries, with no factor of $\theta$. Each quadratic term needs only one of its two hit events. These estimates are simultaneous over choices of the event by the same dominating expressions.

## Translation

Differentiation in $b$ acts as $-(N\rho)^{-1}\sum_i\partial_i$. Use the one-coordinate identity (11) of #14246,
$$
 \mathcal D\partial_i A=\mathcal D\left[
  (d_i/v_i) A+\int_0^1
   (d_i-d_i^3(1-\theta)/v_i)\,\partial_i^2 A(H^{i,\theta})\,d\theta\right].
$$
The first terms must be summed before taking absolute values. Their normalized contribution is bounded by $C N^{-1}(\sum_i1/v_i)^{1/2}=O(\sqrt{W/N})$. The integral coefficients are $\prec W^{-1/2}$ even with a union bound over $i$. The normalized derivative is therefore $\prec N^{-1/4}m^2/s$. Integrating over $b$ and restoring the endpoints proves the total variation estimate. Integration preserves the bounds by the finite-norm estimates and Minkowski. No union bound over the event class is necessary.

## Anti-concentration

Set $m=1$, $s=N^{-1/8}$, $B=N^{1/4}$ and apply the same interpolation to the singleton $\{k\}$. Write $A_k(b)$ for the interpolated value supported where $|U-k|<1$. Deterministically, in the shift variable, the support of its diagonal derivatives on **any** matrix has length at most $4s$. Indeed a nonzero derivative requires a transition level, $C(a+b-s)\le k$ and $C(a+b+s)\ge k$. If neither the $k$th nor the $(k+1)$st level is within the transition band, either the count is constant there or these inequalities fail. At the outer ranks omit the nonexistent level. This proof also handles ties.

For the original matrix the support of $A_k$ on $[0,B]$ has length $\prec1$, uniformly in $k$. It lies between the two adjacent levels enlarged by $s$ at each end, truncated to the shift interval. Every interval in this unfolded region of length $N^\epsilon$ contains a level with overwhelming probability for arbitrarily small fixed $\epsilon$. To see this use (6) of #14246 on a fine deterministic grid at heights $\eta=N^{-1+\epsilon/2}$ and $\eta/K$ for large fixed $K$. The normalized imaginary trace is bounded above and bounded below by positive constants at both heights. Outside radius $\eta$, the smaller Poisson kernel is at most $2/K$ times the larger, ruling out an empty interval of radius $\eta$. The grid can cover a slightly larger bulk. This also handles the extreme ranks.

Now bound $\mathcal D A_k(0)$ by its average over $[0,B]$ plus the integral of the absolute conditional derivative. The average is $\prec B^{-1}$. For the score term use $\left|N^{-1}\sum_i d_i/v_i\right|\prec N^{-1/4}$ and the original support length. For the second derivative terms use the uniform bound $\prec s^{-2}$ integrated over their modified support length at most $4s$, costing $\prec N^{-1/4}/s$ after coefficients. Uniformity in $b$ of the matrix bounds follows as in Section 3 of #14246 by the resolvent event on the bulk, or a polynomial grid with the next derivative bound. Conditional truncation as above applies. Restoring the sharp endpoint costs $\prec s$, proving the assertion.

This is a reduction for sharp events. It leaves the distribution of relative gaps on one-spacing scales undetermined.

## Reproduction

Use Python 3 and the standard library. Run `python -B -X utf8 check.py` in this directory. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). These are targeted checks only.
