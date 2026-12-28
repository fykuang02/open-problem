# A uniform power exponent for finite-temperature transport in the Hubbard chain

Partial extension of [PC-90761](https://github.com/OpenRSI-Foundation/physics-commons/issues/5799) · Feng-Yuan Kuang (Huazhong University of Science and Technology)

Use the half-filled, zero-field infinite chain, hopping one, interaction $U(n_{\uparrow}-1/2)(n_{\downarrow}-1/2)$ at each site and $0<\beta<\infty$, $U\ne0$. In the notation of the question let $J$ be the zero-momentum class of either the spin or the charge current. Let $\mu_J$ be the positive frequency measure of $\langle J,\tau_t J\rangle_0$.

**Result.** There is an absolute $\gamma>0$ such that
$$
 \left\|\frac1t\int_0^t\tau_s J\,ds\right\|_0\le C_{\beta,U}t^{-\gamma}\quad(t\ge1),
 \qquad
 \mu_J([-a,a])\le C_{\beta,U}a^{2\gamma}\quad(0<a\le1).
 \tag{1}
$$
The exponent is common to all finite inverse temperatures and either sign of the interaction. The prefactor need not stay bounded as the parameters change. In particular the triangularly averaged real current correlation is $O_{\beta,U}(t^{-2\gamma})$ by the squared-norm identity. This does not bound the instantaneous correlation or decide between diffusion and superdiffusion.

[Bai, #6758](https://github.com/OpenRSI-Foundation/physics-commons/issues/6758) proved vanishing of both Drude weights. That [proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/b568af3008dcf02008b61c29907a2243008c862a/pc-90761/PROOF.md), denoted by B below, controls one cubic construction after thermal contractions. [Our earlier PC-3087 submission #5071](https://github.com/OpenRSI-Foundation/physics-commons/issues/5071) obtains a power at infinite temperature. I use the coefficient estimates of [its upper-bound proof](https://github.com/fykuang02/PC-3087/blob/v1/upper.md), denoted by U with its equation numbers. The new points are a norm estimate uniform over a growing number of separated, thermally correlated spectators and a subtraction that gives the right output at **nonconstant** slot weights. Neither replacing the tracial norm by a thermal norm term by term nor projecting away the time derivatives gives (1).

For context see [Doyon](https://arxiv.org/abs/2011.00611) for the Hilbert space, [Carmelo et al.](https://arxiv.org/abs/1803.09564) and the [transport review](https://arxiv.org/abs/2003.03334) for the stiffness question, and [arXiv:2507.02753](https://arxiv.org/abs/2507.02753) for the debate on scaling. The spin-relaxation problem mentioned in [#6847](https://github.com/OpenRSI-Foundation/physics-commons/issues/6847) concerns a different chain.

## 1. Inputs and coefficient convention

Use the spin current first. Write $D=i[H,\cdot]$, $T_{xy}^a=c_x^\dagger(\sigma^a/2)c_y$, $S_x=T_{xx}$, $j_x=-i(T_{x,x+1}-T_{x+1,x})$ and $K_x=T_{x,x+2}+T_{x+2,x}-2S_{x+1}$. The components are indexed by $1,2,3$, and products in cross products retain the written order. By B §§2–5,
$$
 DS_x=j_{x-1}-j_x,\qquad
 Dj_x=K_x-K_{x-1}-U(S_x\times j_x-j_x\times S_{x+1}).
 \tag{2}
$$
All three fields are centered in the KMS state $\omega$. Write
$$
 \omega(S_0^a S_z^b)=\delta_{ab}g(z),\qquad
 \chi=\sum_z g(z)>0,\qquad s_x^a=S_x^a/\sqrt\chi .
$$
We use exponential clustering on separated intervals, including for products in each interval, and unitarity of $\tau_t$ in the norm
$$
 \|X\|_0^2=\sum_z(\omega(X^\dagger\theta_z X)-|\omega(X)|^2)
$$
with $\theta_z$ translation, as in B. Every position sum below is taken once per orbit of common translations, with the class taken **after** multiplication. The physical time reversal sends $i$ to $-i$, spin to its negative and spin current to itself. It preserves the open Hamiltonian (complex conjugation and a spin rotation by $\pi$ about axis 2), hence conjugates expectations in the infinite-volume open limit of B §2. In particular $\operatorname{Re}\omega(j_x^a S_y^b)=0$ even on overlapping sites.

For a translation-invariant smooth weight $f$ on $m$ real slots of compact relative support let $|f|_*$ be the supremum of the lattice $\ell^2$ norm modulo translations over independent real shifts of the slots. Use U (U5),
$$
 N_\sigma(f)=\sum_{k\ge0}\frac{\sigma^k}{(k!)^2}
       \sum_{a_1,\ldots,a_k}|\partial_{a_1}\cdots\partial_{a_k} f|_*.
$$
Write $R$ for a large parameter, $H_0=R^{1/4}, H_1=R^{1/2}$. A node has one current and $m-1$ normalized spins with fixed components, forming a product summed with real weight $f$, called $\mathcal B(f)$. For scale $d\le R$ the slots have fixed spatial order and gaps at least $\max(d,H_0)$. Put $M=N_{\rho d}(f)$ for a small absolute $\rho$. We use $m\le C\log R$, diameter $\le R^2$ and $d\ge cH_0$, verified below. A node is active for $d\ge H_1$.

## 2. The uniform thermal norm estimate

Allow a single slot of an active node to be replaced by a cluster of $p\le3$ fields of types $S,j,K$, at distances at most $d/10$ from that slot. The other slots are normalized spins with at most one exception, a current which may also be divided by $\sqrt\chi$. For $p=1$ use the centered field. For $p=2,3$ use the thermally subtracted product $W$ of B (11), namely the ordered product minus its expectation and, for $p=3$, minus each ordered pair expectation times the remaining field. We allow the Hermitian part, taken with real coefficients. For an unexpanded node take $p=1$ at its current and allow $d<H_1$.

Write $F$ for the resulting coefficient array on cluster coordinates and external slots, still on the translation quotient. Here is a useful estimate. Suppose that for every subset $A$ of **ordinary external spin slots**
$$
  \left\vert\Big(\prod_{i\in A}\partial_i\Big) F\right\vert_*
    \le D_0(C_0/d)^{|A|}((|A|+2)!)^2.
 \tag{3}
$$
Only the array is differentiated, with the norm over the cluster lattice and supremum over shifts of external coordinates. It suffices to take this supremum in the differentiated coordinates. Then the summed vector has norm $\le C_{\beta,U}D_0$, uniformly in $m$ and large $R$. In particular $\|\mathcal B(f)\|_0\le C_{\beta,U}M$. For this last estimate one can also replace $M$ by any bound satisfying (3).

**Proof.** In the Gram matrix, before summing the common relative shift of two words, replace the covariance by the following product. Pair corresponding external positions by their ordinary two-point functions and multiply by the expectation of the adjoint cluster times the other cluster. The replacement has exponentially small operator error on the indicated support.

To verify this, restrict first to shifts of size $\le 10 R^2$ with an origin inside each word. Sort all named positions of both words and split at gaps $b_0= c' H_0$ or larger, with a small fixed $c'>0$. In one group a single word contributes at most one slot, counting its cluster as one. Indeed a chain of gaps smaller than $b_0$ reaching the first second slot would have at most seven positions up to that point and could not bridge the slot spacing. This applies also to an unexpanded word. Distinct groups are exponentially decorrelated, with total error $C_{\beta,U}^{m+1}e^{-c_{\beta,U} b_0}$ by repeated splitting and bounded local norms. The same holds for all subproducts in expanding $W$. Under the resulting factorization the cluster subtraction can be made with factorized moments too, at the same error. A cluster split across groups then factors into subtracted products on its pieces, as follows immediately for partitions $2+1$ and $1+1+1$ from its formula.

A group belonging to only one word now forces zero, since its centered piece has mean zero. Otherwise each slot has a partner slot in the other word. A cluster, even if split, cannot meet two slots of the opposite word because of its diameter and the gaps to the other slots. A singleton cannot do so either. Thus this matching is one-to-one and order preserving, hence by corresponding slots. Recombining just the cluster groups changes the result by exponentially little. In the unmatched case the proposed product is also exponentially small, either by external clustering or by the same splitting for the two clusters. This proves the entry estimate, including the subtraction of disconnected means. There are at most $\exp(O((\log R)^2))$ choices of the other word and shift per row. Larger shifts have summable exponential tails by clustering directly, for both the original and replacement. Row and column sums therefore give an $o(1)$ norm error.

The cluster covariance, **before** quotienting by translation, has uniformly bounded absolute row and column sums on the full $p$-position lattice. This is precisely the estimate in the proof of B Lemma 2: in a partition into truncated expectations every coordinate of the second cluster must lie in a block reaching the first cluster after the subtractions, for $p\le3$. The exponential diameter bound there is summable over all positions of the second cluster. The exceptional current slot, if present, also has summable covariance.

For ordinary external spins the signed convolution kernels are $g/\chi$, of mass one. Expand each convolution as
$$
 I+\sum_z (g(z)/\chi)(T_z-I)
$$
where $T_z$ shifts that coordinate. The remaining cluster and exceptional kernels have bounded row and column sums also in this calculation on the quotient. Indeed anchor one cluster position in the first word, sum all positions of the second cluster including its anchor, and use bounded absolute sums in the exceptional slot. Fixing external displacements determines their output coordinates bijectively, and reversing the roles gives the column bound. Equivalently apply the same Schur estimate with every ordinary external slot paired at displacement zero after acting with its convolution on the second coefficient array. For a subset of size $k$ the differences on this array cost at most $\prod_i |z_i|$ times the derivative bound in (3) by integration. Hence the sum of the bounds, after taking out a constant times $D_0^2$, is at most
$$
 \sum_{k=0}^{m}\binom{m}{k}
 \left(\frac{C_0\sum_z |zg(z)|}{d\chi}\right)^k ((k+2)!)^2=O(1).
$$
Successive ratios tend uniformly to zero since $m=O(\log R)$ and $d\ge c R^{1/4}$. This proves the estimate. In particular the absolute covariance sum is **not** raised to the spectator count in the leading term.

## 3. The thermal primitive and its derivative

Consider an active node. Rotate labels cyclically to take the current component to be 1. Write $f(u,\mathbf y)$ with $u$ the current position. The old normalized spin factors at $\mathbf y$ are implicit in all products. Choose an even Gevrey cutoff $\theta$ equal to 1 for $|x|\le1$, zero for $|x|\ge2$, with derivatives bounded by $C^{r+1}(r!)^2$, for instance the normalized tail integral in U §4. For $H_0\ll\ell\le d/100$, set
$$
 \begin{aligned}
 \Phi(u,v)&=\theta(u)\theta(v)\theta(v-u),\quad
 \Psi=-(\partial_1+\partial_2)\Phi,\\
 G(i,j,k)&=\Phi((j-i)/\ell,(k-i)/\ell)
                  f((i+j+k)/3,\mathbf y),\quad F(i,k)=G(i,i+1,k),\\
 B_x&=\sum_{y\ne x}\sum_k \operatorname{sgn}(y-x)g(k-y)G(x,y,k).
 \end{aligned}
$$
For $C_{ij}=S_i\times S_j$, define
$$
 P_\ell(f)=\frac{1}{2\chi}\operatorname{Herm}\left(
 \sum_{i<j,k}G(i,j,k)C_{ij}^3 S_k^2
 -\sum_x B_x S_x^1
 +U^{-1}\sum_{i,k}F(i,k)j_i^3 S_k^2\right).
 \tag{4}
$$
The sum for $B_x$ runs over all $k$ and all $y\ne x$. Here $\operatorname{Herm}X=(X+X^\dagger)/2$ is taken on local expressions, before taking classes. This prescription does not require adjunction to be bounded on the completed space. The spectator positions are summed as part of each word.

The subtraction is exactly the total pair subtraction for the area term. Its two contributions before reindexing are $g(k-j)S_i^1$ and $-g(k-i)S_j^1$. Every three-point expectation in that term is zero by rotation through $\pi$ about axis 2. The final pair in (4) is also centered by this rotation. Thus (3), applied to the subtracted products, gives
$$
 \|P_\ell(f)\|_0\le C_{\beta,U}(\ell+\sqrt\ell) M .
 \tag{5}
$$
Indeed there are $O(\ell^2)$ relative offset pairs, or $O(\ell)$ offsets for the last product. For each fixed offset the mean is a shifted anchor in $|f|_*$.

Differentiate first in the new cluster. Write $\Delta G(x,y,k)=G(x+1,y,k)-G(x,y,k)$. Before the common prefactor and Hermitian part we get precisely the following, by (2) or U (U11)–(U12),
$$
 \begin{aligned}
 &\sum_{x,y,k:\ y\notin\{x,x+1\}}\operatorname{sgn}(y-x)\Delta G(x,y,k)
       (j_x^1 S_y^2-j_x^2 S_y^1)S_k^2\\
 &+\sum_{x,i<j}\Delta G(x,i,j) C_{ij}^3 j_x^2
 -\sum_x(B_{x+1}-B_x) j_x^1\\
 &+U^{-1}\sum_{x,k}\big[(F(x,k)-F(x+1,k))K_x^3 S_k^2
                      +(F(x,k+1)-F(x,k))j_x^3 j_k^2\big].
 \end{aligned}
 \tag{6}
$$
Here the pair of adjacent area positions supplies the interaction cancellation at each $k$, and the common symmetry of $G$ permits moving the differentiated argument to the first position. No reordering through the third factor is necessary. The pairs on the last line are already centered. Their differences cost $C/\ell$ on $O(\ell)$ offsets, so their norm after normalization is $\le C_{\beta,U}M/\sqrt\ell$ by (3).

Replace each triple in (6) by $W$. All scalar expectations vanish by the same rotation. Current-spin contractions leave an isolated Hermitian spin and have purely imaginary coefficients by time reversal, so vanish on taking the Hermitian part, also in the presence of separated spectators. The only surviving contraction is the equal-component spin pair in the first line. Together with the subtraction it leaves the coefficient
$$
 \begin{aligned}
 &\sum_{y\notin\{x,x+1\},k}\operatorname{sgn}(y-x)g(k-y)\Delta G(x,y,k)
                  -(B_{x+1}-B_x)\\
 &=\sum_k\big[g(k-x)G(x+1,x,k)+g(k-x-1)G(x,x+1,k)\big].
 \end{aligned}
 \tag{7}
$$
This uses the two endpoint terms omitted in the first line. After division by $2\chi$ the result is $f(x,\mathbf y)$ up to an error of cost $C_{\beta,U}M(d^{-1}+e^{-c_{\beta,U}\ell})$ in the node norm. For $|k-x|\le\ell-2$ the cutoff is one and the change of the mean costs a first derivative times $O(1+|k-x|)$. Sum the tails using the absolute summability with exponential weight. This step uses the entire signed thermal covariance.

For the triples write $u=(y-x)/\ell,\ v=(z-x)/\ell,\ w=(x+y+z)/3$. Taylor expansion gives
$$
 \Delta G(x,y,z)=\ell^{-1}\Psi(u,v) f(w,\mathbf y)
       +\tfrac13\Phi(u,v)\partial_q f(w,\mathbf y)
       +O_*(M/\ell^2),
 \tag{8}
$$
where $q$ is the current argument. The error is at fixed offsets, yielding total cost $C_{\beta,U}M/\ell$ by (3). Derivatives on any old spectator $a$ in (4) use continuity and reindexing, replacing $s_a$ by $j_a/\sqrt\chi$ with a forward difference on the weight in its slot. The area part still uses $W$ because $B$ was its exact contraction. Replacing each area difference by $\partial_a f$ costs in all $C_{\beta,U}\ell M/d^2$ by the second derivative bound. The last term in (4) under these derivatives costs $C_{\beta,U}\sqrt\ell M/d$ in all. There are no additional interaction terms between the old and new slots since the derivation acts by the product rule.

Here and below the estimates with (3) use the elementary consequence of the definition of $M$ that the sum over choices of $r\le2$ further derivatives after $k$ specified spectator derivatives is bounded in shifted norm by $M((k+r)!)^2/(\rho d)^{k+r}$. For estimates **summed** over a derivative index, one can take separate majorants per choice of the $r$ indices, given by summing the defining weighted series for $M$ over derivative lists starting with those indices. Their sum is at most $M$. Restrictions to cluster offsets do not depend on spectator positions. The small shifts in Taylor remainders preserve the gaps needed in the Gram argument, decreasing them by at most a bounded amount.

## 4. Separated coefficients and iteration

For clarity we give the passage back to the same child coefficients as at infinite temperature. Let $\delta,\mathcal D$ be the minimum pair distance and diameter of the new triple. With $a_n=2^{-n}\ell$ use U (U17),
$$
 \zeta_a=\prod_{\{i,j\}\subset\{x,y,z\}} (1-\theta((i-j)/a)),
 \qquad \Lambda_n=\zeta_{a_n}-\zeta_{2a_n},\qquad n\ge0,\ a_n\ge H_0 .
$$
Products here are over the three labeled pairs, also at coincident positions. On $\mathcal D\le2\ell$ the sum is the last $\zeta_{a_n}$. The part omitted from the leading weights in (8) and the spectator-differentiated area has $\delta\le4H_0$ and $O(H_0\ell)$ offset pairs. By (3) applied to $W$ its cost is $\le C_{\beta,U} M\sqrt{H_0/\ell}$, including coincidences. For the kept part all separations are at least $H_0$. Replacing $W$ by the ordinary products here has negligible cost. Each removed contraction is exponentially small in $H_0$, times at most $\exp(O_{\beta,U}((\log R)^2))$ from all positions, indices, local norms and the bounded coefficients. For this crude estimate sum shifts up to $10 R^2$ directly and use clustering beyond, as in Section 2.

The surviving terms split by spatial order and component, with exactly one current. For (8) the two new spins contribute $\chi$ on changing to normalized variables. In the differentiated area the three spins and the differentiated spectator give $\chi^{3/2}/\sqrt\chi$. Both cancel the $\chi$ in the denominator of (4). All factors are separated so the Hermitian part is immaterial. Thus the leading coefficients, including the factors $1/2$, are exactly those used for (U18)–(U19). No thermal constant enters the coefficient recursion.

Here are the relevant bounds. Fix an integer $B\ge1$ and $0<\epsilon\le1/100$. Let $\lambda=\epsilon16^{1-B}$ and average (4) over $\ell_j=16^j\lambda d$, $0\le j<B$. Combine children with the same $n$, order, component and derivative choice before taking norms, assigning scale $d_n=2^{-n}\lambda d$ and counting missing terms as zero. Write the averaged primitive as $P(f)$. We have
$$
 \begin{aligned}
 DP(f)&=\mathcal B(f)+\sum_\nu\mathcal B(f_\nu)+E(f),\\
 \|E(f)\|_0&\le C_{\beta,U,B,\epsilon} R^{-1/8}M,\qquad
 \|P(f)\|_0\le C_{\beta,U}d M,\\
 \sum_{\nu:\,d_\nu=d_n} N_{\rho d_n}(f_\nu)
 &\le C_*(B^{-1/2}+\epsilon) 2^{-n/2}M .
 \end{aligned}
 \tag{9}
$$
The last line is U (U19). To recall why $C_*$ is absolute, $\Lambda_n$ restricts $\delta$ to $[a_n,4a_n]$ so at a given $j$ there are $O(2^{-n}\ell_j^2)$ offsets on any shifted lattice. Order indicators are smooth on the support away from coincidences. Derivatives of order $r$ of the three-variable cutoffs cost $C^{r+1}(r!)^2 a_n^{-r}$. The $\Psi/\ell_j$ terms have disjoint diameter shells over $j$, giving $B^{-1/2}$ by summing squares. The $\Phi$ terms give $\epsilon d$ by the triangle inequality, then one old derivative costs $C/d$ in summed norm at half the old radius. The series in the derivative norm converges for fixed small $\rho$. Products with the old weight at the mean obey the product bound of U (U6) since differentiating through the mean has total absolute coefficient one. This also explains why no factor depending on the number of slots occurs.

Choose $B$ large and then $\epsilon$ small so the sum of the last coefficients in (9) is below $1/4$. Fix $0<\alpha<1/4$ so multiplying them by $(2^n/\lambda)^\alpha$ still gives sum at most $1/2$. Start at $d=R$ with weight one and current $J$, and recurse only at active nodes. Each child scale decreases by at least a factor $1/\lambda$, and any nonempty child has $d_n\ge16^{1-B}H_0$. New gaps are at least $\max(d_n,H_0)$, because the new positions are within $2\epsilon d$ of the old mean and separated by at least $2^{-n}\ell_j\ge d_n$ and $H_0$. Thus the depth and slot count are $O(\log R)$, and diameter is $O(R)$ by geometric summation. This verifies the restrictions used above.

The sum of $(R/d)^\alpha M$ over the entire tree is at most two by generation summation, so on stopped nodes the sum of $M$ is at most $2R^{-\alpha/2}$. Substituting (9) with alternating signs gives a finite local primitive $Q_R$ satisfying
$$
 \|Q_R\|_0\le C_{\beta,U}R,\qquad
 \|J-DQ_R\|_0\le C_{\beta,U}R^{-\alpha/2}.
$$
By unitarity the time-average norm is bounded by $C_{\beta,U}(R/t+R^{-\alpha/2})$. Choosing $R=t^{1/(1+\alpha/2)}$ proves the first assertion with $\gamma=\alpha/(2+\alpha)$, absorbing bounded times. The squared time-average multiplier is bounded below by a positive constant for $|\omega|\le 1/t$, giving the spectral assertion. Finally the Shiba map of B §9 takes the spin calculation at $-U$ to half the charge current at $U$. This proves (1).

## Reproduction

Run `python -B -I -X utf8 check.py` with the standard library and compare [check_output.txt](check_output.txt). The script checks the endpoint subtraction with a nonlocal thermal kernel and nonconstant weights, the signed shift expansion for spectator kernels, and the geometric count on selected shells. These tests do not replace the norm and limiting arguments. See [log.md](log.md) for the research record.
