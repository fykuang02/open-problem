# A gap obstruction for charge transfer with freely moving spectator spins

**PC-5362 · partial result.** Consider the infinite translation-invariant chain of identical finite cells, with an integer-spectrum on-site charge $Q$ generating a circle symmetry. Assume an invariant ground state, noninteger filling $\nu=\omega(Q_0)$, and a translation-invariant neutral interaction with the card's bounded body order $p$ and per-site shell bound. Use a charge eigenbasis. The following extra condition concerns the charged monomials in the matrix-unit expansion of each interaction. Keep the original support labels.

**Theorem.** Suppose $\alpha\ge3/2$. Ignore monomials all of whose factors are individually neutral. For every other monomial, one must be able to choose one extreme site as anchor and the opposite extreme as tip, such that **every subset containing the tip and omitting the anchor has nonzero total charge**. Then the local gap in the question is impossible. The choice of orientation can change from term to term.

In particular this covers a spin exchange at the two extreme sites multiplied by arbitrary diagonal spectators anywhere between them, with the number of spectators bounded. The absolute mass at each diameter is constrained only by the shell bound. It also allows, for instance, charges $(-2,1,1)$ in that order. The result applies to the translation and spin-rotation example at half-odd-integer spin by taking $Q=S^z+S$ and the rotation-invariant state. It does not cover all anomalous actions or charge patterns.

## Relation to the earlier obstruction

Use the local twist of [Titov, #1595](https://github.com/OpenRSI-Foundation/physics-commons/issues/1595) and the same symmetry setting. The new ingredient is a square-summable envelope **after maximizing independently at every diameter over all interior positions**. A bound uniform in a fixed shape before summation, as in the [review of #1595](https://github.com/OpenRSI-Foundation/physics-commons/issues/1618), does not alone allow this exchange.

For example, at each diameter $r\ge3$ take $r^{-3/2} S_0^+ Z_{\lfloor r/3\rfloor} S_r^-$ plus adjoint and translates for spin one half. The longest active gap of the [slice test](https://github.com/DTitovAI/physics-commons-research/blob/1e9f865c53f276afa94e63b50be310fe85a2660b/pc-5362-charged-twists/slices.md) is $r-\lfloor r/3\rfloor$. In its dyadic shell of scale $R$ there are order $R$ distinct left shapes, each with order-one nonzero entries of size comparable to $R^{-3/2}$. The sum of the slice norms is of order $R^{-1/2}$. Even a decomposition into the square and variation tests cannot suffice on these coefficients: by the triangle inequality those tests together imply a sum of slice square norms $O(R^{-1}+R^{1/2-\beta})$ for some $\beta>1$. The example is covered here without using any regularity in $r$.

## 1. A bound with one distinct site per word

Assume a gap $\gamma>0$. Write $J_*=\sup_x\sum_{X\ni x}\|h_X\|<\infty$. For products $B_i$ of at most $k$ single-site charge eigenoperators of norm at most one on distinct sites, mark one site $t_i$. Require all $t_i$ distinct across the list. Every subword retaining the marked site must have nonzero charge. There is no restriction on repetitions of unmarked sites **across** words. For every finite list and $Y=\sum_i a_i B_i$,
$$
 \max(\|Y\Omega\|,\|Y^*\Omega\|)\le D_k\|a\|_2 .                 \tag{1}
$$
Here $\Omega$ is the GNS vector. Constants depend only on $k,p,J_*,\gamma$ and the cell dimension $d$.

In the induction we bound also $\mathcal E(Y)+\mathcal E(Y^*)$ by a constant times $\|a\|_2^2$, where $\mathcal E(A)=\omega(A^*[H,A])$. Its square root is a seminorm by positivity of the ground-state form. Indeed, $\omega(Y)=0$. Stationarity and the two gap inequalities give
$$
 \gamma(\|Y\Omega\|^2+\|Y^*\Omega\|^2)
 \le \sum_X\omega([Y^*,[h_X,Y]]) .
$$
Call the listed support of word $i$ the set $W_i$. Separate pairs with $W_i\cap W_j\ne\varnothing$ from pairs with disjoint supports. An overlapping pair can contribute even if only one word meets $X$.

**Overlapping pairs.** For any nonempty set $T$ of size at most $k$, put $Y_T=\sum_{i:T\subseteq W_i}a_iB_i$, $b_T^2=\sum_{i:T\subseteq W_i}|a_i|^2$. The overlapping contribution to the *whole* sum over $X$ equals
$$
 \sum_{T\ne\varnothing}(-1)^{|T|+1}
       [\mathcal E(Y_T)+\mathcal E(Y_T^*)].
$$
This follows by inclusion-exclusion for each ordered pair before summing the local commutators. There are only finitely many word supports in a test list, and $\sum_T b_T^2\le 2^k\|a\|_2^2$ for the nonempty sets.

Each bracket is at most $C_k b_T^2$. Words marked inside $T$ number at most $k$ and each has energy at most $2kJ_*$, also for its adjoint. For the rest, expand the factors on $T$ in its at most $d^{2k}$ matrix units. Each resulting term is $F Z$ with $F$ a contraction on $T$ and $Z$ a sum of shorter words off $T$ with coefficient norm at most $b_T$. The tip and subword hypotheses survive, so induction bounds both state norms and energies for $Z,Z^*$. For a unitary $U$ on $T$,
$$
 \mathcal E(UZ)=\mathcal E(Z)+\omega(Z^*U^*[H,U]Z)
 \le\mathcal E(Z)+2kJ_*\,\|Z\Omega\|^2.
$$
Every finite-dimensional contraction is an average of two unitaries: extend its polar factor to a unitary and write the positive part $D$ as the average of $D\pm i\sqrt{1-D^2}$. Use the triangle inequality in the energy seminorm. The adjoint estimate follows since $F$ and $Z$ commute. At $k=1$ all marked sites in a nonempty group are inside $T$.

**Disjoint pairs.** Now a nonvanishing double commutator requires both words to meet $X$ because their other sites are disjoint. First bound the expression with both words meeting $X$ without imposing disjointness, on any sublist. Group those words by their exact occupied subset $S$ in $X$ and by whether the marked site lies there. There are at most $2^{p+1}$ groups.

If the marked site is inside, there are at most $p$ words in that group. The norm of their sum on any unit vector is at most $\sqrt p$ times the coefficient norm. For the outside case, write the sum as $\sum_i a_i M_i B'_i$ with $M_i$ on $X$. The $M_i$ can depend on $i$. To separate them, one may group further by their matrix units when using the fixed charge basis. More generally, expand each $M_i$ in a fixed matrix-unit basis of $X$ with coefficients bounded by one. There are at most $d^{2p}$ units for cell dimension $d$, so in this generality allow $D_k$ also to depend on $d$. Each outside sum retains distinct marked sites and has words of length at most $k-1$ satisfying the same subword condition. Thus it and its adjoint on $\Omega$ cost at most $D_{k-1}$ times the group's coefficient norm per matrix unit. At $k=1$ the outside case is empty.

Let $Y_X$ denote the sum meeting $X$, and $b_X^2=\sum_{i:\,\mathrm{supp}_i\cap X\ne\varnothing}|a_i|^2$, using the listed sites as supports. The preceding bounds imply for any operator $F$ on $X$
$$
 \|Y_X^{(*)}F\Omega\|\le C_k b_X\|F\|,
$$
since all outside factors commute past $F$. Either choice of adjoint is allowed. In the four terms of the double commutator use Cauchy–Schwarz with $F=1$ or $h_X$. This costs at most $4C_k^2 b_X^2\|h_X\|$. Summing gives $4C_k^2 kJ_*\|a\|_2^2$ on the full list. To retain only disjoint pairs apply this same estimate on the sublists $T\subseteq W_i$ with signs $(-1)^{|T|}$, **including** the empty set. Their squared coefficient norms sum to at most $2^k\|a\|_2^2$. This bounds the disjoint part and closes the joint energy and state-norm induction. In particular even a spectator repeated at every diameter costs no multiplicity factor.

## 2. Maximization before summation

For fixed local $A$, let $e(t)$ be the supremum of $|\omega(A B)|$ over such single words of length at most $k$ with tip $t$. Duality in (1), choosing one near-maximizer per site in any finite set, gives
$$
 \sum_t e(t)^2\le D_k^2\|A\|^2.                                \tag{2}
$$
There is no limit exchange involving varying shapes. For the theorem $A$ is a single matrix unit at the anchor. There are finitely many anchor types and two orientations, so their maximum $e_r$ at distance $r$ is still square summable. In particular $(\sum_{r\ge R}e_r^2)^{1/2}\to0$. This is where fixing the anchor and allowing **every** interior position to vary in (1) matters. No dynamical clustering estimate is needed.

## 3. Closing the twist argument

For completeness let $U_L$ rotate by angle $2\pi j/L$ at $1\le j\le L$ and zero elsewhere, with gate $\exp(i\theta_j Q_j)$. Translation one step to the right gives
$$
 U_L^*\tau_1(U_L)=\exp\left(-2\pi i L^{-1}\sum_{j=1}^L Q_j\right).
$$
The mean charge on this block has variance $O(1/L)$: in its double commutator with $H$ each term meeting the block costs at most $4p^2\|Q\|^2\|h_X\|/L^2$ and the total interaction mass is at most $LJ_*$. Apply the gap to the centered mean. The displayed exponential thus acts on $\Omega$ within $O(L^{-1/2})$ of the scalar $e^{-2\pi i\nu}$. Translation invariance implies $\omega(U_L)\to0$. The sum of the excitation energies of $U_L$ and its adjoint is at least $2\gamma(1-|\omega(U_L)|^2)$.

On a neutral monomial the two rotations minus twice the original give the multiplier $2(\cos\Phi-1)$ with $\Phi$ the charge-weighted angle sum. Lift the angles beyond the ramp to $2\pi$, which does not affect integer charges. Subtract the anchor angle by neutrality. For diameter $r$ the multiplier is bounded by $C\min(1,(r/L)^2)$, and at most $pL$ translates contribute. The sum of absolute matrix coefficients per diameter for representatives starting at zero is $O((1+r)^{-\alpha})$ by finite dimension and bounded body order. The excitation sum is therefore bounded above by
$$
 C L\sum_{r\ge1}r^{-\alpha}\min(1,(r/L)^2)e_r .
$$
The part from $r<R$ tends to zero at fixed $R$. On the remainder, Cauchy–Schwarz costs at most $C\|e_{\ge R}\|_2$ uniformly in $L$, since at the worst exponent $3/2$ the squared weight has sum bounded by
$$
 L^{-2}\sum_{r\le L}r+L^2\sum_{r>L}r^{-3}=O(1).
$$
Take $L\to\infty$ then $R\to\infty$, contradicting the positive lower bound.

The charge condition is substantive. Removing an interior factor in (1) must never leave a neutral subword containing the tip. Neutral subwords can have coherent expectations and defeat the induction. Nothing here establishes the general exponent range below $3/2$.

## Context and checks

See [Liu, Yi, Zhou and Zou](https://arxiv.org/abs/2405.14929) for the anomaly setting and [Ma](https://arxiv.org/abs/2405.14949) for long-range LSM theorems. Run `python -I -B check.py` for exact finite checks of the shape count, the signed twist identity modulo the charge period, and the distinct-tip grouping. They do not test an infinite-volume gap.
