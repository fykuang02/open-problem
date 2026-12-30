# One tangential period for a localized Ising interface

[3D Ising C3](https://openrsi.foundation/openrsi-physics/ising-3d/C3/) · [PC-13161](https://openrsi.foundation/openrsi-physics/commons/p/PC-013161/) · Research note, 30 December 2026.

## A separate result without a period

The [finite-window proof](window.md) addresses the same question at $\beta\ge10^5$ without any tangential period. At these very low temperatures a Gibbs state with bounded total one-point deficit divided by $N^2$ along a subsequence, relative to the best axial or constant template, must be homogeneous or a mixture of translates of one axial Dobrushin state with finite first absolute height moment. The converse holds. This draft has its own [gas construction](lowT.md), [density lemma](density.md), [local test](test.md) and [finite checks](check_window.py). Its proof does not invoke the periodic classification used in the axial application below.

## Statement

Consider the nearest-neighbour Ising model at zero field on $\mathbb Z^3$, with unit couplings and $\beta_c<\beta<\infty$. Write $\pi^\pm$ for the two homogeneous phases, $m=\pi^+(\sigma_0)$, and fix a primitive integer covector $n\ne0$. Put $h(x)=n\cdot x$ and $T=\ker h\cap\mathbb Z^3$. Let $\theta_g$ relocate the spin at $x+g$ to $x$, also acting on laws.

Choose a unimodular lattice basis $u,v,w$ with $u,v$ generating $T$ and $h(w)=1$. We use $i,j,k$ for the corresponding coordinates. At each transverse index $j$ define the column deficit
$$
 e_j(k)=m-|\mu(\sigma_{jv+kw})|\ge0.
$$

**Theorem.** Suppose a Gibbs measure $\mu$ is invariant under **one** nonzero translation $du$ with $d\ge1$. Suppose there is a finite nonnegative function $F(K)\to0$ on the nonnegative integers such that the set
$$
 G=\left\{j:\ \sum_{|k|>K}e_j(k)\le F(K)
                    \text{ for every integer }K\ge0\right\}        \tag{1}
$$
has positive upper Banach density towards each end. Explicitly, in each direction there are intervals of consecutive integers receding to that end, with lengths tending to infinity, on which the fraction of $G$ is bounded below by a positive constant.

Then almost every pure component of $\mu$ is invariant under **every** translation in $T$. The measure itself has this invariance. Only one column per index in (1) is tested. No signs, rate of decay or tangential limit laws are prescribed. For example, (1) holds if the deficits are bounded by any summable height profile on those columns. Uniform $O((1+|k|)^{-1-\epsilon})$ deficits with $\epsilon>0$ are a special case.

**Axial consequence using the classification and depth estimates in #8923.** At $\beta\ge7\log 2$ with $n$ a signed coordinate vector, every such state is a mixture of homogeneous phases and translated flat Dobrushin states by [#8923, Theorem 2](https://github.com/xiaohuang-6/ising-3d-c3-sharp-rigidity/blob/ab386326c2dcb175286fba05954cb7eec597f927/proof.md). In particular suppose $\mu$ lies in stochastic order between two finite translates of one horizontal Dobrushin state, and has a single horizontal period. Then (1) follows from Proposition 4.3(2) and the exponential depth estimate after Proposition 4.2 in that work. A pure such state must be flat. Thus a nontrivial straight step with this confinement cannot be a pure Gibbs state invariant along the step. We do not assume that the stair height is one.

In the axial conclusion the signs at the two ends are determined by any column in $G$, as proved below. Only the corresponding orientation can occur for opposite signs, since each classified component has limiting means and all deficits from a specified extremal mean are nonnegative. Equal signs leave just the corresponding homogeneous phase.

A [moving-origin version](wandering.md) replaces a fixed period by stationarity along a random path. For individual states with a uniform vertical envelope it gives a uniform vanishing-density theorem along paths of bounded average variation. This version assumes no periods for the individual states in that application.

The theorem does not classify freely tilted periodic interfaces or states with no exact tangential period. It does not derive (1) for arbitrary one-period states.

## Relation to prior work

[Huai-Ming Yu, #4600](https://github.com/OpenRSI-Foundation/physics-commons/issues/4600), [Xinyi Bai, #8191](https://github.com/OpenRSI-Foundation/physics-commons/issues/8191), and [#8923](https://github.com/OpenRSI-Foundation/physics-commons/issues/8923) give rigidity and low-temperature classification results. Qianli Ma's [27 December 2026 preprint](https://doi.org/10.5281/zenodo.25677718) treats two independent periods throughout the ordered phase. We use the idea of charging opposite disagreement contacts to a boundary entropy in its §3. The [finite contact argument](contacts.md) below includes the details needed here. We reprove the two-period input under (1). We require neither the general two-period theorem nor a description of the possible pure states at non-axial slopes.

A direct comparison using independent samples at two distant side walls can fail to be cheap. The limiting law at a wall may be a mixture of different interfaces. We let both samples keep part of a **common** configuration far behind each wall. This couples their phase labels at the wall, while their conditional law in the comparison region remains a product of Gibbs specifications.

## 1. Coordinates, components and the vertical bound

Let $J\ge1$ bound the change in each coordinate across any lattice edge. Graph distance refers to the original nearest-neighbour lattice. Both ends of crossing edges of a coordinate rectangle lie in its face strips of thickness at most $J+1$.

For any Gibbs law $\xi$ and either sign $s$ put $\delta^s_\xi(x)=m-s\xi(\sigma_x)$. For every fixed lattice displacement $a$ we have
$$
 \delta^s_\xi(x+a)\le C(a,\beta)\delta^s_\xi(x).
$$
Indeed compare $s\sigma$ to the plus phase in a monotone coupling. The conditional mean at $x$ is the hyperbolic tangent of $\beta$ times the neighbour sum. On the finite set of possible sums the minimum increment for a change of two is strictly positive. A mismatch at a particular neighbour therefore forces an expected difference at $x$ at least a constant times its mismatch probability. Iterate the edge bound.

On a column in $G$, the sign of its mean stabilizes at each end. Once $e_j(k)$ is sufficiently small, the deficit from the closer extremal mean is so small that the estimate with $a=\pm w$ forces the same sign at the next level. This cutoff is uniform in $j\in G$ by (1). The signs $s_+,s_-$ are the same for all good columns since any fixed displacement preserves convergence to the specified extremal mean. Write $s_k=s_\pm$ for $\pm k>0$ and choose $s_0$ arbitrarily. Hence the nonnegative sequence
$$
 f_j(k)=\delta^{s_k}_\mu(jv+kw)
$$
is summable for **every** $j$ by transfer from one good column. Its tails are uniformly summable on $G$ and any fixed finite set of horizontal offsets from $G$. Bounds at $iu+jv+kw$ only require $0\le i<d$ by periodicity.

We use the usual extremal decomposition of a finite-range Gibbs measure into tail-trivial Gibbs laws. It is unique, commutes with translations, and the conditional laws given the tail provide the component label. In particular pure states invariant under a nonzero translation are mixing along it: for fixed local functions the remote one is measurable outside growing boxes and the conditional expectation of the first tends in $L^1$ to its mean.

**Local arm estimate.** Use the disagreement variables of [the contact argument](contacts.md). For any pair with product specification in the ball of graph radius $R-1$ about $x$, the probability of an open disagreement path from $x$ to distance $R\ge1$ satisfies
$$
 q_R(x)\le \tfrac12(\delta^s_X(x)+\delta^s_Y(x))+Ce^{-cR}             \tag{2}
$$
for either common sign, using the two marginal means. In particular the estimate applies to averaged laws without hypotheses on the tails in each component.

Flip both samples if necessary to take $s=+$. Given both exteriors, a *positive* disagreement path is an increasing event in $X$ and a decreasing one in $Y$, using common independent edge uniforms. Replace the first boundary by all plus and sample its interior with the plus specification. FKG can only raise this probability. In this comparison a negative disagreement arm cannot meet the outer sphere. All disagreement clusters of the centre not reaching the sphere can be flipped. Thus the new probability is exactly half the difference of the new first mean and the original conditional second mean. Use the exchanged argument for a negative arm and average.

The plus-boundary mean at the centre exceeds $m$ by at most $Ce^{-cR}$. Pin the outer vertex boundary one site at a time to plus in the infinite plus state. The increment at each pin is the current covariance divided by one plus the mean at the pin. GHS bounds the covariance by the unpinned covariance, first in finite plus boxes and then by passage to the limit. Use [Duminil-Copin, Goswami and Raoufi, Theorem 1.1](https://arxiv.org/abs/1808.00439) and absorb the polynomial surface factor. This proves (2).

## 2. A two-period input under the same bounds

Suppose $\lambda$ is invariant under $du,v$ and has $\delta^{s_k}_\lambda(kw)\to0$ as $|k|\to\infty$. The same holds uniformly on the level by the finite-offset bound. Its distribution $\kappa$ of pure components is invariant under those translations. For $g=u,v,0$ sample $\alpha\sim\kappa$ and then the independent pair $\alpha\otimes\theta_g\alpha$. The averaged pair is invariant under $du,v$ and both one-site mean profiles approach the specified extremal means.

To apply (C1) take the smaller rectangle $|i|,|j|\le N$, $|k|\le H$ and exhaust space with the marking region. Mark probabilities from fixed sites decrease to infinite-cluster probabilities. The same holds for opposite contacts. The lateral cost is $O_H(N)$ and the top and bottom cost is at most
$$
  C N^2\sum_{||k|-H|\le J+1}\max_{0\le i<d}\delta^{s_k}_\lambda(iu+kw)
$$
by (2) at arbitrarily large radius. Average over translations of a fixed edge by $du,v$ lying in the rectangle, first sending $N$ to infinity and then $H$ to infinity. This forces every averaged infinite contact probability to vanish. Equivalently the corresponding finite contact probabilities on any exhaustion tend to zero. The order lemma in §3 of the contact argument gives comparability of $\alpha,\theta_g\alpha$ almost surely.

For $g=u$ the sequence of translates along $u$ of a comparable state is monotone, in one direction or the other. The distribution of the state is recurrent under $du$ by invariance and Poincaré recurrence on the metrizable state space. Monotonicity and recurrence force equality on all increasing cylinders. The same argument applies to $v$. Thus almost every component has both periods $u,v$. The case $g=0$, by §4 of the contact argument, gives
$$
 (\alpha\otimes\alpha)(x\text{ has an infinite disagreement arm})=0
 \quad\text{for every }x,\quad\kappa\text{-a.s.}                  \tag{3}
$$
The bond randomness is understood.

## 3. Choosing the walls

On the positive intervals in (1) take the empirical laws of the states $\theta_{jv}\mu$. Extract a limit $\nu$ on the compact space of Gibbs laws, extracting at the same time a weak limit $\nu_G$ of the subprobabilities obtained by retaining only $j\in G$ with the original denominator. Then $\nu$ is invariant under translation by $v$, all its states are $du$ invariant, and $\nu_G\le\nu$ has positive mass.

Let $\mathcal E$ consist of states $\xi$ with $\sum_k\delta^{s_k}_\xi(kw)<\infty$. This is a Borel event invariant under $v$ by the finite-offset estimate. The measure $\nu_G$ is supported there: the original good columns have a common finite sum bound, and all finite partial-sum inequalities are closed. Restrict $\nu$ to $\mathcal E$ and normalize. Its barycentre is $du,v$ invariant and satisfies the hypothesis of §2 by dominated convergence, even if the sum bound on $\mathcal E$ is not uniform.

Disintegrate each sampled Gibbs law into pure components. Uniqueness of the decomposition shows that for almost every sampled law under this restriction its pure components have the full-measure properties of §2 for the barycentre. Such a sampled law is itself $u,v$ invariant. All these properties are measurable by countable cylinder and finite connection tests. They hold in particular $\nu_G$-almost surely. Choose such a point in the support of $\nu_G$. Each neighbourhood has positive subprobability along the subsequence, so this point is a limit of individual translates with indices in $G$. Repeat on the other side.

We obtain $M_l^\pm\to\infty$ with $M_l^+,-M_l^-\in G$ and
$$
 \theta_{M_l^+v}\mu\longrightarrow\lambda^+,\qquad
 \theta_{-M_l^-v}\mu\longrightarrow\lambda^- .
$$
Both limits have the conclusion of §2. They may be mixtures, and need not be equal.

## 4. Resampling and the law seen at a wall

Fix $g=u$ or $v$. Sample a pure component $\rho$ of $\mu$, then $\omega\sim\rho$. For a positive integer $r$ retain the spins on
$$
 A_{l,r}=\{j\ge M_l^++r+|k|\}\ \cup\,
          \{j\le-M_l^- -r-|k|\}.
$$
Given $\rho$ and these retained spins, take two independent samples $X,B$ of $\rho$ conditional on them, and put $Y=\theta_g B$. Thus $X,Y$ have conditional marginals $\rho,\theta_g\rho$ given $\rho$. They have product specification off $A_{l,r}\cup(A_{l,r}-g)$, also given $\rho$. Indeed conditioning a Gibbs law on retained spins leaves its specifications on disjoint finite sets unchanged, and these specifications do not depend on the retained values once both exteriors are given. The averaged pair is invariant under $du$.

Translate the pair $(X,B)$ to a wall, by $M_l^+v$ or $-M_l^-v$. At fixed $r$ take any weak limit as $l\to\infty$. Its two marginals are the same $\lambda=\lambda^\pm$. The two samples agree identically in the corresponding one-sided region $\{\pm j\ge r+|k|\}$. We claim they have identical pure component labels of $\lambda$ almost surely.

Indeed each component in §2 is $u,v$ invariant and ergodic along $u$. For every cylinder function from a countable determining family, move its support by a sufficiently large fixed multiple of $\pm v$ into that region. All its translates by $u$ remain there. Its empirical average along $u$ reads out the original expectation in the component, almost surely by ergodicity and invariance under the moving translation. The two samples have equal averages simultaneously for this countable family. This proves the claim.

Now take any limit of such limits as $r\to\infty$. The two component labels are still identical. To justify this step, the marginals remain exactly $\lambda$ throughout the second limit. Approximate each bounded measurable label coordinate in $L^1(\lambda)$ by continuous functions. The expected absolute difference of the two continuous functions changes by at most twice the approximation error when the true coordinate is substituted, uniformly over all these couplings. Pass to the limit and then remove the error.

The last limit has the product specification on every finite set, since the resampling regions eventually include every fixed neighbourhood of the wall in wall coordinates. Conditioning on the common tail label preserves this specification. Given the label both marginals are the same pure state $\alpha$, and the pair is independent: conditioning the first sample on the entire second one gives Gibbs laws averaging to the extremal $\alpha$. Hence the limit of these limits for $(X,Y)$ is
$$
 \int \alpha\otimes\alpha\,\kappa_\lambda(d\alpha),
$$
using $\theta_g\alpha=\alpha$. By (3), for each fixed position relative to either wall, the probability of a disagreement arm to a distance tending to infinity vanishes in the iterated upper limit $l\to\infty$ followed by $r\to\infty$. More explicitly one first bounds any such event by an arm to fixed distance $R$, passes through the two limits for this cylinder event, then sends $R$ to infinity. Compactness justifies the same conclusion with upper limits.

## 5. From the wall limits to order

Apply (C1) with
$$
 \Lambda_N=\{|i|\le N,\ -M_l^-\le j\le M_l^+,\ |k|\le H\}.
$$
Enlarge $\Lambda_N$ by one graph step. Take $\Delta_N$ to be the union over the enlarged set of closed graph balls of radii
$L_k=\lfloor(r+|k|)/(4J+4)\rfloor$ centred at each site. For all sufficiently large $r$ this lies in the region of product specification. Indeed a step changes $j$ and $k$ each by at most $J$, and the shift changes $j$ by at most one. A mark at either endpoint of a crossing edge of $\Lambda_N$ requires a disagreement arm to distance $L_k$.

Write $q_{l,r}(i,j,k)$ for the probability of such an arm. It is periodic in $i$ with period $d$. For the two side strips of thickness $J+1$, including both sides of their faces, take the maximum $a_{l,r}(k)$ over both strips and $0\le i<d$. By (2) and the finite-offset estimate
$$
 a_{l,r}(k)\le C\big(f_{M_l^+}(k)+f_{-M_l^-}(k)+e^{-c(r+|k|)}\big).
$$
The right hand sides have uniformly summable tails, since the wall indices are good. Applying §4 on a fixed finite set of heights gives
$$
 \lim_{r\to\infty}\limsup_{l\to\infty}
   \sum_{k\in\mathbb Z}a_{l,r}(k)=0.                              \tag{4}
$$
For the top and bottom, at fixed $l$ take $b_l(k)=C\big(e^{-c|k|}+
 \sum_{-M_l^- -J-2\le j\le M_l^+ +J+2} f_j(k)\big)$ for a sufficiently large fixed $C$. This bounds the probabilities throughout the expanded span in $j$ by (2), periodicity and finite offsets. Each of the finitely many columns is summable, hence $b_l(k)\to0$ at large $|k|$.

Here is the limit in the long direction in detail. At fixed $l,r,H$ let $\Delta_\infty=\bigcup_N\Delta_N$. For an edge in the smaller infinite cylinder, the probabilities of opposite marks in $\Delta_N$ decrease to the probability for marks that either reach the inner boundary of $\Delta_\infty$ or have an infinite path in it. Indeed a finite component avoiding that boundary and all its neighbours eventually fit in $\Delta_N$. A path to the limiting boundary or to infinity reaches each earlier inner boundary when started inside. This limiting probability $\bar d_e$ is invariant under $du$. In particular all the translates of a fixed internal edge along $du$ in $\Lambda_N$ have actual finite contact probability at least $\bar d_e$.

Divide (C1) by the number of those translates and send $N\to\infty$. The two end strips at $i=\pm N$ cost $O_{l,r,H}(1)$ before division. With $C$ independent of the four lengths we obtain
$$
 \bar d_e^2\le C\left(\sum_k a_{l,r}(k)+
 (1+M_l^-+M_l^+)\sum_{||k|-H|\le J+1}b_l(k)\right).              \tag{5}
$$
Choose $r$ large and then $l$ large using (4). Only after fixing the wall positions choose $H$ sufficiently large so the last term is small. Finally use the decreasing limit to choose finite $N$ for any finite set of central edges. Thus there exists a sequence of **finite** marking regions containing every fixed box eventually, with opposite contact probabilities tending to zero at each fixed edge. The labels $\rho$ in §4 retain exactly their original law, the conditional single marginals remain $\rho,\theta_g\rho$, and the conditional product specification holds throughout the marking region. Section 3 of the contact argument gives
$$
 \rho\ \text{and}\ \theta_g\rho\ \text{are comparable a.s.},\qquad g=u,v.
                                                                    \tag{6}
$$

## 6. Removing a monotone step

The distribution of $\rho$ is invariant under $du$. As in §2 recurrence and (6) imply $\theta_u\rho=\rho$ almost surely. No recurrence in $v$ is available. Put
$$
 m_\rho(j,k)=\rho(\sigma_{jv+kw}),\qquad
 D_\rho(j,k)=|m_\rho(j+1,k)-m_\rho(j,k)|.
$$
By (6), for each such $\rho$ the means are monotone in $j$ with the same direction at every site. For fixed $k$ the sum of $D_\rho(j,k)$ over $j$ telescopes to the absolute difference of the limiting means. Every mean is between $-m$ and $m$ by FKG. Comparing the two endpoint limits with the common value $s_k m$ and using Fatou along the selected wall indices gives
$$
 E_\rho\sum_{j,k}D_\rho(j,k)
 \le\liminf_l\sum_k(f_{M_l^+}(k)+f_{-M_l^-}(k))<\infty .
$$
Indeed the expectations of the absolute deficits equal the deficits of the expectations since $s_k m$ is an extreme mean. The good-column bound includes all but finitely many depths, where the trivial bound $2m$ suffices. Thus $\sum_{j,k}D_\rho(j,k)<\infty$ almost surely.

Fix such a pure component. Take a monotone coupling of $\rho,\theta_v\rho$. At $(i,j,k)$ its disagreement probability is $D_\rho(j,k)/2$. In any finite box $F$, convexity of relative entropy in the two arguments and the Gibbs property give
$$
 \mathcal H(\rho_F\mid(\theta_v\rho)_F)
 \le 4\beta\sum_{\substack{x\in F,\,y\notin F\\x\sim y}}
          P(X_y\ne Y_y).                                        \tag{7}
$$
In fact changing the spin at the exterior end changes the exponent by at most $2\beta$ per bond, and the same estimate holds for the log partition function. For $F=\{|i|\le N,\ |j|,|k|\le M\}$ the right hand side is bounded by a constant times
$$
 \sum_{j,k}D_\rho(j,k)
 +(2N+1)\sum_{\max(|j|,|k|)>M}D_\rho(j,k).
$$
The fixed strip thickness and the edge degree are absorbed in that constant. Take $M=M(N)\ge N$ sufficiently large for the second term to be bounded. This is a uniform finite relative entropy bound on an exhaustion.

For completeness, it implies absolute continuity. If a cylinder-measurable event in a finite volume has probabilities $a,b$, data processing gives $a\log(1/b)\le\mathcal H+\log 2$. Approximate any measurable event in the sum of the two measures by such events. If $b$ tends to zero so does $a$. Distinct extremal Gibbs measures of the same specification are mutually singular by tail triviality and the conditional limits of local means. Hence $\theta_v\rho=\rho$. The two primitive periods generate $T$, proving the theorem.

## What is used

The only temperature-dependent estimate in the one-period proof is exponential decay of the pure-phase truncated two-point function above the critical inverse temperature. The contact argument gives all other ordering and period steps. The explicit low-temperature classification and depth bound in the axial application are separate inputs. There are no fitted parameters, scaling assumptions or simulation inputs.

## Checks

The [independent review](REFEREE.md) records the proof audit and finite counterexamples. Run `python -I -B -OO check_contacts.py` for the [exact enumeration](check_contacts.py) of finite cluster, entropy, decoding and arm tests. The axial application relies on earlier wall and defect estimates whose full upstream chain has not been independently certified in this work.

## Research record

[Work log](log.md) · [Redacted trajectory](trace/README.md) · [Dated excerpts](trace/events.jsonl)

Run the finite tests from this directory with standard Python.

~~~text
python -I -B -OO check_contacts.py
python -I -B -OO check_window.py
~~~
