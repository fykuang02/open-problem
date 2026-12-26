# PC-9115 · A zero-overlap susceptibility test for a nonflat link curve

I derive a necessary response at **exactly zero spin overlap** for a nonconstant limiting link curve. Even curves defined by conditioning separately in each sample obey the test, including overlaps with extremely small weights. The result connects this response to a quantitative spread among infinite-volume bond expectations. The actual existence of the response for the 3D Edwards–Anderson model remains open. A positive response need not select a nonflat curve at zero field.

[Janus, §§2 and 7](https://arxiv.org/pdf/1003.2569) examine the conditional link mean and variance. Their smoothed conditioning, Eq. (9), pools weights across disorder, whereas the question specifies conditioning first in each sample. These operations can differ. The [recent low-energy study, §§1–2](https://arxiv.org/pdf/2606.07197) explains the separate assumptions involved in using zero-temperature excitations. I work at fixed positive temperature. [Itoi, Mukaida and Tasaki](https://arxiv.org/pdf/2310.04775) relate broad overlap distributions to a coupling singularity. Here the source couples to **bonds** while an independent hard constraint fixes the **spin** overlap. No lower bound on the weight of individual conditioned bins enters the main result.

## 1. Statement

Use a periodic cube of even side $L$, $N=L^3$, and iid finite-second-moment bonds, including either law in the question. The proof of the spin-sector bound also works on odd cubes at attainable values. Put $S_b=\sigma_i\sigma_j$, $T_b=\tau_i\tau_j$ on bond $b=ij$, $q=N^{-1}\sum_i\sigma_i\tau_i$, $Q=(3N)^{-1}\sum_b S_bT_b$. Use pressure per site, with Boltzmann weight
$$
 \exp\{\beta\sum_b J_b(S_b+T_b)+N(sq+hQ)\}.
$$
Let $p_L(s,h)=N^{-1}\mathbb E\log Z_L(s,h)$ and $p$ its limit. Write $f_{L,c}(h)$ for the same pressure with $s=0$ and exact constraint $q=c$. Thus
$M_L(c)=f_{L,c}'(0)$ is precisely the sample-first link mean. Define
$$
 a_*=\partial_s^+p(0,0),\qquad
 b_\pm=\partial_h^\pm p(0,0),\qquad B=b_+-b_- .
$$
$a_*$ is a thermodynamic definition of the spontaneous two-replica overlap. No identification with a particular finite-volume peak is needed. A larger positive overlap carrying non-exponentially-small **typical** weight is excluded by the positive spin field. For bounded or Gaussian couplings this exclusion holds even for non-exponentially-small pooled weight, as detailed below.

For each fixed $0\le a<a_*$, over all attainable $|c|\le a$,
$$
 \begin{split}
 0\le p_L(0,0)-f_{L,c}(0)&\le C_a/L,\\
 b_- -o(1)\le M_L(c)&\le b_+ +o(1).
 \end{split}\tag{1}
$$
This applies to $c=0$ even if $a_*=0$. In particular, for two fixed squared overlaps separated by $\delta>0$ in this interior, the absolute limiting secant slope is at most $B/\delta$. If $B=0$ there is uniform flattening, including a zero weak derivative in the interior. This is a statement about macroscopic variation. Convergence of unsmoothed nearest-bin derivatives would require more regularity.

There is a direct way to test the bound. For **any** $w_L\downarrow0$ with $Lw_L\to\infty$,
$$
 \lim_L\int_{-w_L}^{w_L}
 N\,\mathbb E\,\operatorname{Var}_{J,q=0,h}(Q)\,dh=B.
 \tag{2}
$$
At $w_L=K/L$ the lower limit is at least $B-C/K$, with $C$ independent of $K$, and the upper limit is at most $B$. A nonvanishing gap anywhere in (1) therefore forces a peak at least proportional to $L$ in the exact-zero-overlap link susceptibility on an interval of order $1/L$. Decay of the variance at $h=0$ alone cannot rule this out.

## 2. A surface bound at an exact spin constraint

For bounded fields the pressure limit exists with error at most $C/L$. To see this, tile a larger cube with cubes of side $L$. Removing bonds changes the log partition function by at most the sum of $2\beta |J_b|+|h|/3$ on the cuts. The density of these cuts and of those needed to pass between periodic and free boundaries is $O(1/L)$. Comparing two sizes with a common multiple gives the Cauchy estimate and the claimed rate.

In any pair with $|q|\ge |c|$, flip $\tau$ on successive lexicographic prefixes of the cube. The total spin overlap traverses from $Nq$ to $-Nq$ by steps of two, hence hits $Nc$ exactly. Use the first such prefix. Its index suffices to invert the map, giving multiplicity at most $N+1$. At $s=0$ the absolute log weight change is at most
$$
 A_L(h)=\max_{\text{prefix }U}\sum_{b\in\partial U}(2\beta |J_b|+2|h|/3).
$$
For each direction the cut lies in at most three bond layers, including the periodic wrap. Indeed the full coordinate lines and empty lines have no cut, and the partial lines have two consecutive possible prefix lengths. Each layer has $L^2$ bonds. The expected maximum of the $3L$ layer sums of $|J_b|$ is at most $L^2\mathbb E|J|+\sqrt{3L^3\operatorname{Var}|J|}$ by bounding the maximum centered deviation by the Euclidean norm. Thus $\mathbb E A_L(h)\le C L^2$ uniformly for $|h|\le1$. In particular
$$
 0\le p_L(0,h)-f_{L,0}(h)
 \le N^{-1}(\mathbb E A_L(h)+\log(N+1)).
 \tag{3}
$$
At $h=0$, for all $|c|\le a$ the same bound holds with the extra term $-N^{-1}\mathbb E\log P_J(q\ge a)$ on the right. Here $P_J$ is the unrestricted zero-source pair law.

To control that term let $R=N^{-1}\log P_J(q\ge a)$. Replacing one bond changes $R$ by at most $4\beta |J_b-J_b'|/N$, hence $\operatorname{Var}R=O(1/N)$ by the independent replacement inequality. For $0<s\le1$,
$$
 \begin{split}
 s a_* - C/L
 &\le p_L(s,0)-p_L(0,0)\\
 &\le (\log2)/N+\mathbb E\max(sa,s+R)\\
 &\le (\log2)/N+\max(sa,s+\mathbb E R)+O(N^{-1/2}).
 \end{split}
$$
The first line uses convexity of the limiting pressure. The second divides the spin sectors at $a$. Take $s=K/L$ with $K(a_*-a)>2C+1$. The $sa$ alternative cannot suffice for large $L$, so $-\mathbb E R=O(1/L)$. This proves the first part of (1) simultaneously for all the bins. In fact the same estimate holds for the expectation of the maximum sample cost, since the sweep uses the same bound for all $c$.

Conversely, for $a>a_*$ take a small fixed $s>0$ with $p(s,0)-p(0,0)<sa$. Chernoff's inequality gives $\mathbb E R$ strictly negative uniformly at large sizes and $R$ concentrates. For bounded or Gaussian bonds the same replacement Lipschitz constants give $\Pr(R-\mathbb E R>t)\le 2e^{-c_\beta N t^2}$ for fixed $t>0$ by bounded differences or Gaussian concentration. Then $\mathbb E P_J(q\ge a)$ decays exponentially too.

## 3. Reading the response

For $h>0$, a right secant at a constrained pressure bounds its derivative at zero from above, and a left secant bounds it from below. Using $f_{L,c}(\pm h)\le p_L(0,\pm h)$ yields
$$
 \frac{p(0,0)-p(0,-h)}h-\frac{C_a}{Lh}
 \le M_L(c)\le
 \frac{p(0,h)-p(0,0)}h+\frac{C_a}{Lh}.
$$
Taking $L\to\infty$ and then $h\downarrow0$ gives (1). This also gives a rate if the pressure has a known modulus on each side. For example when $B=0$ and both secants differ from the derivative by $O(h^\alpha)$, the oscillation is $O(L^{-\alpha/(1+\alpha)})$.

For (2), the integral is $f_{L,0}'(w_L)-f_{L,0}'(-w_L)$. By (3), the right derivative at $w_L$ is at least the positive secant of $p$ from zero to $w_L$ minus $C/(Lw_L)$. The left endpoint has the reversed estimate. Monotonicity and comparison with secants to fixed small exterior points bound the upper limit by $B$. These arguments also prove the $K/L$ version. More directly, (3) and the secant estimates imply
$$
 \max_{|c|\le a} M_L(c)-\min_{|c|\le a} M_L(c)
 \le f_{L,0}'(w)-f_{L,0}'(-w)+\frac{C_a}{Lw}
 \quad (0<w\le1).
$$
For this last inequality compare the positive and negative secants of $f_{L,c}$ directly to those of $f_{L,0}$, using (3) at both outer endpoints and the first part of (1) at zero.

For pooled conditioning, if a bin has $\mathbb E P_J(q=c)\ge e^{-o(N)}$ and couplings are bounded or Gaussian, its pooled mean also lies asymptotically in $[b_-,b_+]$. For instance for $Q\ge b_++\epsilon$ a small fixed $h>0$ gives an exponentially small zero-field probability outside an exponentially small set of samples by pressure concentration and the exponential Markov bound. Dividing the pooled probability by the bin weight still gives a vanishing tail. The lower tail is identical. This does not equate the two conditioning conventions when $B>0$.

## 4. A Gibbs-state interpretation

Let $\mathcal D$ be the supremum of
$$
 \mathbb E\,\frac13\sum_{i=1}^3
 \left(\Gamma(S_{0,e_i})-\Gamma'(S_{0,e_i})\right)^2
$$
over stationary joint laws of iid disorder and two (possibly dependent) random infinite-volume single-replica Gibbs states for that disorder at the given temperature. The expectation includes the states. Then
$$
 \mathcal D/2\le B\le 2\sqrt{\mathcal D}. \tag{4}
$$
In particular a surviving macroscopic variation requires distinct bond expectations at positive mean spatial density. This quantifies incongruence for a stationary law. It does not prescribe the boundary procedure by which a state is sampled.

Here is a proof. For any such law, the mean bond product $u=\mathbb E\frac13\sum_i \Gamma(S_{0,e_i})\Gamma'(S_{0,e_i})$ lies in $[b_-,b_+]$. Indeed restrict the product state to the cube. At zero sources the log density ratio to the periodic pair law is bounded by a constant times the total absolute boundary and wrap couplings, by the conditional Gibbs rule and then mixing over exterior spins. Its expected relative entropy is $O(L^2)$. Jensen's inequality after changing measure yields $p(0,h)-p(0,0)\ge h u$ in the limit, since the wrap bonds contribute a vanishing fraction. Apply this also to the two diagonal products of each state with itself. Their average bond product minus $u$ is half the mean square difference. This proves the lower bound.

Both endpoints are realized by stationary laws of this type. Take $h\to0^\pm$ through differentiability points of the limiting pressure and take periodic sizes sufficiently large along each step so the derivatives converge to $b_\pm$, by convexity. Extend spins and disorder periodically and take a local weak subsequential limit. Tightness follows from the fixed disorder marginals and finite spins. The law is stationary and satisfies the two-copy conditional Gibbs rule at zero sources by continuity of each finite local kernel. Conditioning on the disorder and on the joint exterior spins outside larger and larger boxes gives, inside each box, the product of the two separate specifications. The reverse martingale limit on every local cylinder therefore gives a product of two random Gibbs states with stationary joint law. This proves the endpoint assertion without assuming that the replicas were independent in the unconditioned weak limit.

Finally join the two endpoint laws independently conditional on the same disorder. This joining is stationary by uniqueness of conditional laws up to null sets and the countable shift group. The difference of products is bounded in mean by the sum of the two mean absolute bond differences, each at most $\sqrt{\mathcal D}$. This proves (4).

The conclusion leaves two distinct gaps. It does not establish positive $\mathcal D$ for this model. Even if $\mathcal D>0$, two different infinitesimal link fields could select different families while $h=0$ selects the same link value across all spin constraints.

## Verification

[Code](check.py) and [output](check_output.txt) enumerate a small periodic cube, including its doubled bonds at side two. They test the cost of exact-sector transport, the response normalization and finite-size secants. The asymptotic claims use the proofs above.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
