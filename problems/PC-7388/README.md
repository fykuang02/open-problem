# PC-7388 · An admissible three-dimensional mixed model with coexisting phases and no type II or III samples

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007388/) · [Original submission](https://github.com/fykuang02/open-problem/tree/386087aaff67bfdc9f9c00e258f3c895348abee5/problems/PC-7388) · [Review by Schuture](https://github.com/OpenRSI-Foundation/physics-commons/issues/9081#issuecomment-8105450045)

**Correction and new partial result.** Schuture pointed out that my old bounded-cut criterion also forces uniqueness among covariant selections. I accept that objection and explain it in Section 5. The main result below concerns a different model. It has independent continuous couplings on **every** nonempty finite set in three dimensions, finite absolute first moment sum through a site, and no fixed-sample spin reversal. For a choice of such laws at positive temperature I prove both statements below.

1. The plus and minus states are different almost surely. A metastate supported on both is translation- and coupling-covariant.
2. Every metastate with those covariances samples only the two pure states. In particular neither a countably infinite atomic overlap measure nor an atomless one can occur inside a sample.

The construction uses the latitude of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007388/) to have noncentered couplings. The model is attractive and strongly ferromagnetically biased. This is an exclusion in a specific class with a genuinely non-singleton metastate. It provides no general exclusion for frustrated systems with centered bonds or a construction of either infinite type.

## 1. Independent laws and two ingredients

Use spins on $\mathbb Z^3$, energy $-\sum_X J_X\sigma_X$, $\sigma_X=\prod_{i\in X}\sigma_i$, and fix an inverse temperature $\beta$ sufficiently large. Each shape is a finite set translated to have lexicographically first site at zero. Its translates have independent copies of its law, also independent across shapes. Let $r=\operatorname{diam}_\infty X$ and take a small fixed $\epsilon>0$. Set
$$
a_r=\epsilon 2^{-100(r+1)^4},\qquad b_r=\epsilon 2^{-300(r+1)^4}.
$$

* Singleton fields are uniform on $[-\epsilon,\epsilon]$. For every odd shape of size at least three take the uniform law on $[-b_r,b_r]$.
* For each even shape choose a deterministic center $c_X$ shared by its translates. For nearest-neighbor pairs let $c_X\in(1.1,1.2)$ and add independent uniform noise on $[-0.05,0.05]$. For other pairs take centers in $(1.3a_r,1.7a_r)$ and noise uniform on $[-0.1a_r,0.1a_r]$.
* For every even shape of size at least four take centers in $(-b_r/2,b_r/2)$ and independent uniform noise on $[-b_r/2,b_r/2]$.

The centers will be chosen from a full-measure subset of this product of intervals, with normalized product Lebesgue measure. They are fixed **before** sampling the couplings. No random common bias is integrated into the disorder.

There are at most $2^{(2r+1)^3}$ sets of diameter $r$ containing a specified site. The deterministic envelope of the absolute interactions through a site is summable even with polynomial factors in $r$. The sum of absolute interactions of size at least three containing a given pair at distance $r\ge1$ is at most
$$
\sum_{s\ge r}2^{(2s+1)^3} b_s < a_r/2 .
$$
Indeed $(2s+1)^3\le 8(s+1)^4$, leaving a geometric majorant. Thus flipping any other spin from minus to plus strictly increases a site's conditional field. This holds for every sample. The usual monotone coupling follows by common uniforms in finite-box single-site resampling. The all-plus and all-minus exterior limits $\mu_J^+,\mu_J^-$ exist by monotonicity in the box, sandwich every Gibbs state in stochastic order, and are pure. For example, if the maximal state were a nontrivial mixture, each component would be dominated by it, and equality of the averaged expectations of increasing cylinders forces equality of all components. Absolute summability allows passage of conditional kernels to infinite volume.

These states are measurable and translation covariant. A finite coupling change acts on each by its normalized local Boltzmann tilt, by taking the same finite-volume limits. This argument also defines their continuation to arbitrary finite defects, even if the modified interactions cease to be attractive.

The attractive comparison alone does not classify the intermediate Gibbs states. We first prove coexistence uniformly over the possible centers, adapting the joint disorder-spin Peierls method of [Ding and Zhuang, Section 3.2](https://arxiv.org/pdf/2110.04531). We then use differentiability in **all even shape centers** to classify covariant selections.

## 2. Coexistence, including the odd interactions

Use a finite cubic volume $\Lambda$ with plus exterior and partition function $Z_\Lambda(J)$ including all interactions meeting the box. For a finite set $A$, let $J^A$ reverse exactly the odd couplings whose lexicographic anchor belongs to $A$, and set
$$
D_A(J)=\beta^{-1}\log \frac{Z_\Lambda(J^A)}{Z_\Lambda(J)} .
$$
The joint law is invariant under each such change. Uniformly in the volume and centers, for distinct finite $A,B$,
$$
\Pr(|D_A-D_B|>u)
\le 2\exp\left(-\frac{c u^2}{\epsilon^2|A\triangle B|}\right).
\tag{1}
$$
In fact $D_A-D_B$ has the law of $D_{A\triangle B}$. Conditional on the unflipped coordinates, the latter is centered by sign symmetry. Changing one flipped coupling of absolute bound $b$ changes the difference of free energies by at most $4b$. The sum of squared bounds per anchor is $O(\epsilon^2)$, giving (1) by the bounded differences inequality. One may first truncate the flipped list and pass to the limit by absolute summability.

### A uniform surface estimate

Let $\mathcal A_n$ consist of finite nearest-neighbor connected sets containing zero with connected complement and with exactly $n$ crossing nearest-neighbor edges. We show
$$
\Pr\big(\exists n,\ A\in\mathcal A_n:\ |D_A|> n/2\big)=o_{\epsilon\downarrow0}(1)
\tag{2}
$$
uniformly in $\Lambda$. Here are counting details to make the use of (1) explicit.

The boundary edges form a connected graph when two edges of a common elementary square are linked. Otherwise a nonempty proper component of the cut would itself have even parity around every elementary square. Every finite lattice cycle is generated modulo two by elementary squares, as one sees by commuting coordinate steps and canceling reverse steps. Path integration of the parity then represents that component as a cut, contradicting minimality of the original cut since both sides are connected. The coordinate range of $A$ in each direction is $O(n)$, since each nonempty slice perpendicular to that direction contains at least one boundary edge in a transverse direction and the slices form an interval. Also $|A|\le C n^{3/2}$ by the discrete Loomis–Whitney inequality, since each of the three coordinate plane projections has size at most $n/2$ by counting ends of nonempty lines.

For $l=1,2,4,\ldots$ partition the lattice into fixed aligned cubes of side $l$ and retain the cubes more than half occupied by $A$. Write $A_l$ for their union. Then
$$
|A_l\triangle A|\le C l n,\qquad
\#\{\text{coarse boundary edges of } A_l\}\le C n/l^2 .
\tag{3}
$$
For the first bound, within each cube join ordered pairs by coordinate paths in fixed order. At most $C l^4$ paths traverse one edge, while at least $l^3$ times the minority count of ordered pairs have different membership. The same calculation in the union of two neighboring cubes of different majorities gives at least $c l^2$ boundary edges there. These double cubes overlap a bounded number of times, giving the second bound.

There are at most $\exp(C n l^{-2}\log(el))$ distinct $A_l$ on $\mathcal A_n$. To see why disconnected pieces after rounding cause no extra large factor, order the $k$ coarse boundary edges by following a tour of the original connected boundary. For each coarse edge mark a true boundary edge inside its two cubes. The marks can be visited from the origin in $O(n)$ steps up to fixed factors, by the range estimate and a doubled spanning tree on the original boundary. In coarse coordinates the total length of the displacements between successive recorded edges, including the first from the origin, is $O(n/l+k)$ by rounding. The finite coarse set is determined by these edges because membership at infinity is fixed. For fixed $k\ge1$ the integer displacement list, signs and edge directions have at most
$$
C^k\binom{C'(n+k)+3k}{3k}
$$
encodings, using the weaker length bound $C'(n+k)$ with integer $C'$. The logarithm is $O(k\log(e+n/k))$. Summing for $k\le Cn/l^2$ and including the empty set gives the stated bound. For $l>C''\sqrt n$ all rounded sets are empty by the volume bound.

Now telescope from $A_1=A$ to the empty set. The successive differences $D_{A_l}-D_{A_{2l}}$ have symmetric difference sizes at most $C l n$ by (3). Allow thresholds $c_0 n l^{-1/4}$ summing to $n/2$ over all dyadic $l$. The union bound at level $l$ from (1) is at most
$$
2\exp\big(C n l^{-2}\log(el)-c' n l^{-3/2}/\epsilon^2\big).
$$
For sufficiently small $\epsilon$ the positive term is absorbed uniformly in $l$. Up to the last nonempty scale, $n l^{-3/2}\ge c'' n^{1/4}$. Summing over the $O(\log(en))$ scales and then over $n$ proves (2). The count at $l=1$ also gives $|\mathcal A_n|\le e^{Cn}$.

### Simultaneous spin and disorder change

If the origin is minus, fill the finite holes of its minus component to get $A\subset\Lambda$ in $\mathcal A_n$. Across every nearest-neighbor edge of this boundary the spins disagree. Flip all spins of $A$ and use disorder $J^A$. Every interaction wholly contained in $A$ or wholly outside has identical Boltzmann contribution. Each crossing nearest-neighbor bond gains at least 2 in energy reduction. The other crossing terms together cost at most $n/2$ for small $\epsilon$, deterministically. Indeed route each shape from its anchor to every other site along coordinate paths of total length at most $3r(2r+1)^3$. Every crossing translate uses a boundary edge in such a path. Summing twice the absolute bound times this path length over all non-nearest shapes of size at least two gives $O(\epsilon)$ per boundary edge.

For a specified $A$ the map on configurations is injective. On the good event in (2), the ratio of the original Gibbs probability to the transformed one is at most $e^{-\beta n}$ by the energy reduction and the partition function ratio. Sum over the spin configurations for that $A$, then over $A$. Thus
$$
\mathbb E_J\mu_{\Lambda,J}^+(\sigma_0=-1)
\le o_{\epsilon\downarrow0}(1)+\sum_{n\ge1}e^{(C-\beta)n}.
$$
This is below $1/4$ for sufficiently small $\epsilon$ and sufficiently large $\beta$. The estimate passes to the limit. Reversing all odd couplings exchanges the disorder-averaged plus and spin-reversed minus laws. Their mean magnetizations are $m>1/2$ and $-m$ respectively before spin reversal of the minus state. The event $\mu_J^+=\mu_J^-$ is translation invariant under the ergodic independent disorder, so they differ almost surely. In particular
$$
\kappa_J^{\rm pair}=\tfrac12\delta_{\mu_J^+}+\tfrac12\delta_{\mu_J^-}
$$
is an admissible non-singleton metastate.

## 3. Fixing the even observables of every covariant average

Let $p(c)$ be the limiting disorder-averaged log partition function per site with free boundary. It exists for each center vector. Truncating the interaction at range $R$ costs at most $\beta$ times the deterministic summable tail per site. At finite range, partitioning large cubes into subcubes of side $l$ costs $O_R(1/l)$ per site apart from a vanishing leftover fraction. Translation stationarity of the expected free energy then makes the upper and lower limits agree. The same estimates show that arbitrary exterior conditions, even disorder-dependent, change log partition functions by $o(|\Lambda|)$ uniformly. This also gives measurability in $c$ by finite approximations.

Fix one even shape $X$ and vary its center by $t$, keeping the noise in each coupling fixed. The pressure is convex in this coordinate. For any measurable translation-covariant Gibbs kernel $\rho_J$ at the initial centers,
$$
p(c+t e_X)-p(c)\ge
\beta t\,\mathbb E_J\rho_J(\sigma_X).
\tag{4}
$$
In finite volume take exterior spins from $\rho_J$. Jensen's inequality on the partition function ratio gives the expected shift in the exponent for all translates meeting the volume. By the Gibbs property this uses the correlations of $\rho_J$ itself. Translation covariance makes every averaged translate have the same expectation. Their count divided by volume tends to one. Uniform boundary errors vanish on both sides, proving (4) for both signs of $t$.

For fixed other coordinates a convex function of one variable fails to be differentiable on at most a countable set. By Fubini and countability of the shapes, for almost every center vector all these one-coordinate derivatives exist simultaneously. Fix such a deterministic vector. Then every $\rho_J$ as above has identical averaged moments on **all** even finite sets by (4), including widely separated sets. This simultaneous conclusion requires no intersection over kernels.

In particular the spin marginal $\bar\rho=\mathbb E_J\rho_J$, symmetrized by the global spin reversal $R$, satisfies
$$
\tfrac12(\bar\rho+R\bar\rho)
=\tfrac12(\mathbb E_J\mu_J^++\mathbb E_J\mu_J^-).
\tag{5}
$$
Indeed odd moments vanish on both sides by the law of the odd couplings, even moments agree, and finite spin monomials determine the measure. Equation (5) is an annealed identity. A further order argument is needed to return to fixed disorder.

## 4. Classification at fixed disorder

The joint plus law of disorder and spins is translation ergodic. To verify this, approximate an invariant event in mean by cylinder events and translate each approximation far enough to avoid a growing central box. Taking an almost surely converging subsequence shows that the event is measurable modulo null sets given the full disorder and the spin tail. More explicitly the limsup of the approximating events is a representative whose section at each disorder is spin-tail measurable. Purity of $\mu_J^+$ gives conditional probability zero or one. The conditional probability is invariant modulo null sets and hence constant by disorder ergodicity. The minus law works identically. Consequently under the two laws the spatial mean magnetizations on growing cubes converge to $m$ and $-m$ respectively.

By (5) the magnetization limit under $\rho_J$ belongs to $\{m,-m\}$ almost surely for almost every disorder. These two events are spin-tail events. Their conditional probabilities given $J$ are constants by translation covariance and disorder ergodicity. Condition $\rho_J$ on the positive event if it has positive mass. This preserves the Gibbs property and translation covariance. Its disorder-averaged one-site mean is $m$ by stationarity and bounded convergence of spatial means. The state is dominated by $\mu_J^+$ at fixed $J$. Since the averaged one-site means coincide, the one-site means agree almost surely at every site. A monotone coupling now gives equality of the laws, since the probability of differing at any specified site is zero. The negative event similarly gives $\mu_J^-$. Hence
$$
\rho_J=a\mu_J^++(1-a)\mu_J^-
$$
for some deterministic $a\in[0,1]$.

Apply this to the average of any covariant metastate. The unique pure decomposition of that average is the average of the pure decompositions of the sampled states, by the Gibbs simplex property (equivalently, condition on the spin tail). Therefore almost every sampled state is of the form $u\mu_J^++(1-u)\mu_J^-$. This already rules out both infinite types.

In fact there is no mass at $0<u<1$. The expected weight under $\kappa_J$ equals $a$ almost surely. At any site where the local means differ, increasing the singleton coupling by a positive amount reweights every such interior $u$ strictly upward, because the expected local Boltzmann factor is larger in the plus state. The two endpoints are unchanged as weights. To formalize the argument, disintegrate at that singleton and compare a typical base value with an independently drawn strictly larger value in its interval. Both disorder samples have expected weight $a$ by Fubini. The pure states transform by the same local tilt as the sampled state by Section 1. Coupling covariance thus forbids positive probability of interior weights where the means differ at that site. A larger typical replacement exists almost surely since the law is continuous on an interval. Take the countable union over sites. Some one-site means must differ whenever the two ordered states differ, by the same monotone coupling argument.

Thus the only metastates in this class are deterministic convex combinations of the **point masses** on these two states. No sample has an overlap measure with more than one point. The classification concerns translation- and coupling-covariant laws, with no assertion about a state forced by pinned interfaces violating translation covariance.

## 5. What remains true of the old one-dimensional bound

The [earlier proof and its checks](https://github.com/fykuang02/open-problem/tree/386087aaff67bfdc9f9c00e258f3c895348abee5/problems/PC-7388) concern a different sufficient condition. For dimensionless bonds $h_X=\beta J_X$ it sums
$$
(\log2)\Pr(|h_X|>1)+8\mathbb E[h_X^2\mathbf1_{|h_X|\le1}]
+|\mathbb E[h_X\mathbf1_{|h_X|\le1}]|
$$
over all bonds crossing an exhaustion set, uniformly over the exhaustion. Under the old hypotheses each nearest-neighbor direction has positive cost, excluding growing sets in dimensions above one by the boundary size. The parity and interpolation estimates still bound information in one dimension, including the infinite-variance example. They cannot supply the required non-singleton example.

Here is the missing uniqueness implication, following [Schuture's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9081#issuecomment-8105450045) and [Read, Appendix B, Theorem 2](https://arxiv.org/pdf/2108.11849). One may average two covariant metastates and use the old information argument to obtain purity of the samples. If two independent samples could differ, condition the joint disorder and state law on that translation-invariant event. The disorder marginal stays unchanged by ergodicity, and the conditional pair kernel is still coupling covariant since local tilts are bijective. The pure states are then mutually singular. On an increasing exhaustion their finite-window relative entropies diverge almost surely.

For intervals, the probability that no crossing bond exceeds a sufficiently large fixed threshold is uniformly positive by the bounded sum of strong-bond probabilities, taking a higher threshold for finitely many exceptional bonds or shapes. More generally for the stated stationary hypotheses on $\mathbb Z$, each shape of diameter $r$ has eventually at least $r$ crossing translates along an exhaustion (use its two extreme sites and the $r$ residue classes). Fatou gives summability weighted by $r$, and at most $2r$ translates cross an interval. Hence the threshold can be chosen uniformly by dominated convergence on intervals. Raising it preserves boundedness of the truncated costs, with constants depending on the new threshold.

On this no-large-crossing event the expected window relative entropy times the event indicator is bounded uniformly. Indeed, convexity bounds the entropy by averaging the relative entropies of the two conditional window laws given their respective exteriors. Add the reverse entropy to cancel log partition functions. Each crossing contributes $h_X$ times the expected product of the difference of the two interior parity means and the difference of the two exterior parities. The coefficient is bounded by four. Its derivative under a common change of $h_X$ is bounded by an absolute constant since both exterior marginals inherit the bounded density derivative of a local tilt and each conditional parity mean has derivative bounded by one. Integrate in $h_X$ over the truncated interval first. Its event constraint factors from the other crossing restrictions, so subtraction of the coefficient at zero bounds the expectation by a constant times the truncated second moment plus the absolute truncated first moment. This contradicts divergence in probability on events of uniformly positive probability. This is why I replace the old exclusion claim with Sections 1–4.

The type distinction and general structural context are discussed in [Read](https://arxiv.org/pdf/2406.13071). The present argument uses a special attractive region, independent continuous fields, and a generic choice of even coupling centers. It does not claim that these conditions hold for all mixed models.
