# Lower tails of the connected correlation in a critical random field

This note uses the scale estimates in [the main note, (3)](README.md) and the [convolution estimate (1)](joining.md). All statements are on the lattice. Write $X_s=s^3g(s)$ and $q=3-p_+\in(3/2,2)$. For integers $1\le u\le v$,
$$
 X_u/X_v\le C(u/v)^q .                                          \tag{1}
$$

Let $x\ne y\in Q_n$, $R=|x-y|$ and $V=Q_{2n}$. Use unit ferromagnetic couplings at bulk criticality and an arbitrary fixed exterior assignment or free boundary. Write $C_h$ for the covariance at fixed field. In the log weight use independent symmetric fields $h_z$ with
$$
 \mathbb E e^{s h_z}\le e^{\epsilon^2s^2/2}\quad(s\in\mathbb R).
$$
The laws need not be identical. We take $\epsilon>0$ since zero fields are covered by Theorem 1. All estimates concern the probability over the fields, with the covariance computed first in each individual sample.

**Theorem 3.** For every fixed $\Lambda<\infty$, if $\epsilon^2 X_R\le\Lambda$, then
$$
 \mathbb P\left\{\log\frac{G(x-y)}{C_h(x,y)}>t\right\}
       \le C_\Lambda\exp(-c_\Lambda t^q)\quad (t\ge0).           \tag{2}
$$
In particular all positive moments of the reciprocal normalized covariance are bounded on this scale. The constants are independent of the boundary pattern. The initial proof fixes the boundary independently of the fields. A single realization need not satisfy a simultaneous bound for all pairs.

**Theorem 4.** If only symmetry, independence and $\mathbb E h_z^2\le\epsilon^2$ are assumed, at $\epsilon^2 X_R\le\Lambda$ one still has
$$
 \mathbb E C_h(x,y)\ge c_\Lambda G(x-y).                         \tag{3}
$$
More generally, when $\epsilon\le1$, for every integer $1\le s\le R$ with $\epsilon^2 X_s\le1$,
$$
 \mathbb E C_h(x,y)\ge c\,g(R)\exp(-C R/s).                     \tag{4}
$$
In fact §4 bounds the moments of the logarithmic deficit for all orders between one and $q$, excluding $q$. Section 5 strengthens all these conclusions to an exterior chosen after seeing the fields, using the same spatial inputs. The crossover condition is motivated by [Huang, Theorem 1.3](https://hexagonmath.org/pdf/2612.03684v1#page=2), which gives an upper estimate in the infinite random system and lower bounds on smaller block sums. We treat restricted boundaries and the lower tail for a specified pair. We make no assertion about asymptotic rates or an exact universal amplitude.

## 1. A local estimate with all outside fields fixed

Let $u,v$ be at distance in $[r/2,3r]$, $r\ge1$, and $W=Q_{8r}(u)\subset V$. Fix every field outside $W$ in any way. The same proof works if the exterior spins of $W$ themselves are fixed. Write $d=\epsilon^2 X_r$. There exist $d_0,c_0>0$ such that, for $d\le d_0$,
$$
 \mathbb P\{ C_h(u,v)<c_0 g(r)\}
 \le
 \begin{cases}
     2e^{-c/d} &\text{under the subgaussian hypothesis},\\
     C d       &\text{under the second moment hypothesis}.
 \end{cases}                                                   \tag{5}
$$
For $d=0$ the probabilities vanish. The same estimate holds when some or all fields in $W$ are identically zero. A useful version below makes the estimate uniform under changing the exterior after the test.

With zero fields in $W$, condition on its outside spins. Each conditional covariance is at least $c g(r)$ by Theorem 1, and the two conditional means are increasing functions of the outside spins. FKG and total covariance give the same lower bound without that conditioning.

Add the fields in $W$ one at a time in fixed order. Adding $h_w$ at a fresh site uses exactly (8) of the main note with
$$
 \zeta=\frac{\tanh h_w}{1+m_w\tanh h_w}
$$
in place of the variable there. Before adding this field $|m_w|\le\tanh(6\beta_c)<1$ by finite energy at $w$. By symmetry and independence
$$
 |\mathbb E_{\rm past}\zeta|\le C\epsilon^2|m_w|,\qquad
 \mathbb E_{\rm past}\zeta^2\le C\epsilon^2.                     \tag{6}
$$
Here the past consists of the already added random fields, with the outside still fixed. Uniformly at any such stage, if $l_w$ is the lattice distance of $w$ to $W^c$,
$$
 \mathbb E |m_w|\le C\sqrt{g(l_w)}.                              \tag{7}
$$
Indeed reversing all interior fields and spins leaves only a change of outside data. For each realization the extreme possible means under arbitrary exterior data are bracketed by the all-plus and all-minus boundary cases. Their difference is at most $C\sqrt{g(l_w)}$ by the boundary oscillation argument of the main note. Symmetry therefore bounds the absolute expectation of the signed mean by that amount. Its variance is at most $C\epsilon^2\sum_{z\in W}G(w-z)^2\le C d\,g(r)$ by the independent-coordinate variance inequality: replacing a field changes the mean by at most the field increment times $G(w-z)$ by Ding–Song–Sun. This proves (7) for $d\le1$.

Write $T_*(u,v,w)$ for the deterministic bound from (6)–(7) of the main note on the centered third moment. In addition to the square sum there, one has
$$
 \sum_{w\in W} \sqrt{g(l_w)} T_*(u,v,w)\le C r^3 g(r)^2 .         \tag{8}
$$
For $l_w\ge r$ use Cauchy–Schwarz on $T_*$ and $g(l_w)\lesssim g(r)$. For $l_w<r$ all separations are at least $r/2$, so $T_*\lesssim g(r)^{3/2}$. There are $O(r^2)$ sites per layer and $\sum_{j\le r}\sqrt{g(j)}\lesssim r\sqrt{g(r)}$ since $p_+<2$.

Summing the expected changes in covariance using (6)–(8) and the two-row Cauchy–Schwarz bound gives a total absolute bias of at most $C d\,g(r)$. Take $d_0$ small. Finally the covariance as a function of each field $h_w$ is Lipschitz with constant $T_*(u,v,w)$ by differentiation. These squared constants sum to $O(r^3g(r)^3)$. The variance bound now proves the second case in (5). For the first case reveal the independent fields in a Doob martingale. Given a coordinate Lipschitz function $f$ of constant $L$ and two independent copies $H,H'$ of the field,
$$
 \mathbb E e^{t(f(H)-\mathbb E f(H))}
 \le \mathbb E\cosh(t(f(H)-f(H')))
 \le \mathbb E\cosh(tL(H-H'))\le e^{\epsilon^2t^2L^2}.
$$
Apply this conditionally to each martingale difference and optimize the exponential bound. This proves (5).

## 2. Joining good patches

Use a dyadic integer $m\ge64$ with $m\le R/64$. Put $r=\lfloor R/m\rfloor$. At the nodes $x+(j/m)(y-x)$, $0<j<m$, take lattice patches $P_j$ of radius $r/16$. Use $P_0=\{x\},P_m=\{y\}$. The patches all fit in $V$ with room for the $8r$ boxes in (5). Distances between neighboring patches lie in $[r/2,3r]$. Say an edge between successive patches succeeds if at most $1/100$ of its pairs have covariance below $c_0g(r)$. Each edge fails with probability at most 100 times the bound in (5), by averaging over pairs.

We claim deterministically that success of all edges implies
$$
 C_h(x,y)\ge g(R)e^{-C m}.                                     \tag{9}
$$
Delete from each patch the sites with more than $1/5$ bad partners in either neighboring patch. At most $1/10$ of each patch is deleted, and neither singleton is lost. For two retained sites at index distance two there are at least half of the original intermediate patch as common good partners. In particular there are at least $c r^3$ of them. At subsequent dyadic doublings use the retained sites in the middle patch.

Here are the constants in this induction. At index distance $2^j$, $1\le j\le\log_2m$, the spatial distance is comparable to $s_j=2^j r$. If both legs into the middle have covariance at least $\lambda_{j-1}g(s_{j-1})$, use [Joining (1)](joining.md) at scale $s_j$ and the middle patch for the observation set. With $u=C_h(a,b)/G(a-b)$ for the two outer sites this yields
$$
 u(1+\log(1/u))^8\ge c\,2^{-3j}\lambda_{j-1}^2 .              \tag{10}
$$
Take $\lambda_0=\min(c_0,1)$, $s_0=r$. For $L=\log(1/u)\ge0$, the inequality $L\le B+8\log(1+L)$ with $B\ge1$ first gives $L\le 2B+C$ and then $L\le B+C'\log(2+B)$. Using (3) of the main note to compare $G(a-b)$ to $g(s_j)$ we may thus take $\lambda_j=e^{-b_j}$ with
$$
 b_j=2b_{j-1}+C_1(j+1)+C_1\log(2+b_{j-1}+j).
$$
First $b_j\le C_2\,4^j$ by the elementary linear upper bound on the logarithm, then $b_j\le C_3\,2^j$ by dividing by $2^j$ and summing the geometric series with weights $j+1$. The bounded ratio of $R$ and $mr$ proves (9).

## 3. The crossover window

From (1), $\epsilon^2 X_r\le C\Lambda m^{-q}$. At dyadic $m$ larger than a constant depending on $\Lambda$, a union bound over edges and (9) give
$$
 \mathbb P\{ C_h(x,y)<g(R)e^{-C m}\}
 \le
 \begin{cases}
 C m\exp(-c m^q/\Lambda),\\
 C\Lambda m^{1-q}.
 \end{cases}                                                   \tag{11}
$$
At a single sufficiently large fixed $m$ the second bound gives (3) for $R\ge64m$.

For the remaining scales there is a finite-energy estimate on a shortest lattice path $\mathcal P$ joining the sites inside $Q_n$,
$$
 C_h(x,y)\ge \exp\left(-C(R+1)-C\sum_{z\in\mathcal P}|h_z|\right).
                                                                    \tag{12}
$$
Indeed condition on all but two neighboring spins and use the strict two-spin determinant formula with the two local fields bounded by $|h_z|+6\beta_c$. The conditional means give a nonnegative additional covariance by FKG. Multiply along the path by the one-site conditioning inequality of the main note. A path of at most $3R$ edges suffices. For bounded $R$ this proves (3) by Jensen. Under the subgaussian hypothesis a union bound over the signs in $\sum |h_z|$ gives, for $t\ge C_\Lambda(R+1)$,
$$
 \mathbb P\{\log(G(x-y)/C_h(x,y))>t\}
 \le \exp(C R-c t^2/(\epsilon^2 R))\le C_\Lambda e^{-c_\Lambda t^q},
$$
since $\epsilon^2 R\le C\Lambda$ and $q<2$. For smaller $t$ choose a dyadic $m$ bounded above by $R/64$ and comparable to $t$ with $Cm+\log C'\le t$, where $C'$ bounds $G(x-y)/g(R)$. The first line of (11) applies once $t$ and $R$ exceed constants depending on $\Lambda$. All smaller bounded thresholds can be absorbed into the prefactor. This proves (2), and integrating its tail gives every fixed reciprocal moment.

## 4. A direct logarithmic moment estimate

First fix the exterior independently of the fields. No density comparison is required. We prove the following stronger version under just the second moment hypothesis. Put
$$
 D(a,b)=\log\frac{G(a-b)}{C_h(a,b)}\ge0 .
$$
For every fixed $1\le p<q$ one has
$$
 \|D(x,y)\|_{L^p(\mathbb P)}\le C_p(1+R/s)
 \quad (1\le s\le R,\ \epsilon^2 X_s\le1).                     \tag{13}
$$
The expectation in (4) is then bounded below by Jensen. In particular the proof avoids requiring simultaneous success on a chain of events correlated through the spin system.

We first record a deterministic consequence of [Joining (1)](joining.md). For a pair $a,b$ at distance $l$ take a finite set $Z$ of at least $\nu l^3$ intermediate points with both distances comparable to $l$. Use fixed comparison constants. Inserting the definition of $D$ in that inequality and applying Jensen to the exponential gives
$$
 D(a,b)\le B+8\log(1+D(a,b)),\qquad
 B=C+\log^+(1/\nu)+\frac1{|Z|}\sum_{z\in Z}(D(a,z)+D(z,b)).    \tag{14}
$$
Here $C\ge1$ depends on the distance comparisons. The same inequality holds for the expectation, by concavity. For any fixed $\eta>0$, it also gives
$$
 D(a,b)\le C_{\eta,\nu}+(1+\eta)
            \frac1{|Z|}\sum_{z\in Z}(D(a,z)+D(z,b))
$$
by absorbing the logarithm. We will only use this linear relaxation in the small-scale induction.

Choose $\eta,\rho>0$ small so that $\theta=1/2+\rho<3/4$ and
$$
 [2(1+\eta)]^p\,\theta^q<1.                                    \tag{15}
$$
Consider pairs at distance $l$ for which both endpoint cubes of radius $8l$ lie in $V$. For $l\ge l_0(\rho)$ use all lattice sites within $\rho l$ of the midpoint for $Z$. Then $|Z|\ge c_\rho l^3$, and both new distances are between $(1-\theta)l$ and $\theta l$. Each child pair satisfies the same containment since $9\theta<8$.

For a constant $A_0$ chosen below write $H(a,b)=(D(a,b)-A_0)_+$. From (5) and the trivial probability bound for $d>d_0$,
$$
 \mathbb P\{D(a,b)>A_0\}\le C \epsilon^2 X_l.
$$
This holds once $A_0$ is large enough since $G(a-b)\asymp g(l)$. On that event split each $D$ on the right of the linear relaxation into its excess above $A_0$ and at most $A_0$. Taking $L^p$ norms and dropping the event from the excess terms yields
$$
 \|H(a,b)\|_p
 \le C_{\rho,\eta,A_0}(\epsilon^2 X_l)^{1/p}
       +2(1+\eta)\sup_{\rm children}\|H\|_p .                  \tag{16}
$$
For $l<l_0$, the path bound (12) gives $\|H\|_p^p\le C_{l_0}\epsilon^2$ after increasing $A_0$ by a constant. Indeed the positive excess is bounded by a constant times the sum of the absolute fields along the path restricted to where that sum exceeds one. There $p<2$ suffices.

Along a branch after $j$ halvings, (1) implies $X_{l_j}\le C\theta^{qj}X_l$ with a **single** constant over the entire ratio. Iterating (16) and using (15) proves
$$
 \|(D(a,b)-A_0)_+\|_p\le C_p(\epsilon^2 X_l)^{1/p} .            \tag{17}
$$
There is no independence assumption on the bad events of different pairs.

To treat general $R$ take $m$ the least dyadic integer at least $128 R/s$. When $s<32768$, the path estimate and the second moments give (13) directly since $R\le32768 R/s$. Otherwise $r=\lfloor R/m\rfloor\ge64$. Every pair in successive patches of §2 has both required surrounding cubes in $V$, and $\epsilon^2 X_l\le C$ by (1) at its distance $l\le3r\le s$. The initial $L^p$ bounds are therefore constant. For pairs separated by $2^j$ indices take all the sites of the middle patch in (14), so $\log^+(1/\nu)\le C(j+1)$. Let $b_j$ be the maximum $L^p$ norm at that index distance. The map $t\mapsto\log^p(1+t^{1/p})$ is concave on $[0,\infty)$: its derivative is the product of $1/(1+u)$ and $(\log(1+u)/u)^{p-1}$ with $u=t^{1/p}$. Thus
$$
 b_j\le 2b_{j-1}+C(j+1)+8\log(1+b_j).
$$
All norms are finite by (12). First absorb half of $b_j$ to get $b_j=O(4^j)$, then substitute this into the logarithm to obtain $b_j=O(2^j)$ as in §2. This proves (13).

## 5. Uniformity after seeing the fields

We now allow the exterior pattern to be chosen after observing the field. The conclusions (2), (3), (4) and (13) hold with the minimum of the covariance over exterior patterns **inside** the probability or expectation. In particular they apply to every law of that pattern conditional on the fields. The only spatial inputs remain those of the main note.

**Uniform comparison of rows.** Suppose two finite-volume systems agree on the full lattice couplings and the site fields inside $Q_L(u)$, where $L\ge 4r$. They may use different exterior fields or boundary spins, including a free boundary. All interactions across the surface are nearest-neighbour, between zero and the original strength. Let $P\subset Q_{3r}(u)$ be any set. Then
$$
 \sum_{z\in P}|C_1(u,z)-C_2(u,z)|
 \le C r^3 g(r)\left(\frac{g(L)}{g(r)}\right)^{1/4}.           \tag{18}
$$
Indeed let $a_z$ be arbitrary numbers of modulus at most one supported on $P$. Add fields $t a_z$ to the two systems. The two means at $u$ differ by at most $C\sqrt{g(L)}$ for every real $t$, by bracketing their outside data between the extreme boundaries and using Ding–Song–Sun. Their second derivatives are bounded by
$$
 \sum_{z,w\in P}|T(u,z,w)|\le C r^6 g(r)^{3/2}.
$$
For a triple let $d$ be the shortest of its three distances, with a cutoff of one. The bound (6) of the main note is at most $C g(d)^{3/2}$ by (3). The same holds for repeats by boundedness. Sum over each possible shortest pair using $\sum_{|v|\le6r}g(1\vee|v|)^{3/2}\lesssim r^3 g(r)^{3/2}$, a dyadic sum since $3p_+/2<3$. Use a forward difference with step
$$
 t=\frac{(g(L)/g(r))^{1/4}}{r^3\sqrt{g(r)}} .
$$
Its two error terms are at most $C\sqrt{g(L)}/t$ and $C t r^6g(r)^{3/2}$. Choose $a_z$ to be the signs of the row differences at zero. This proves (18). It is important that one is free to choose the perturbing field separately for the comparison with each exterior.

**A local event forcing a uniform lower bound.** For $|u-v|=l$ take $Z$ the lattice cube of radius $l/10$ about their midpoint, for $l$ sufficiently large. The set has size at least $c l^3$, and both legs have lengths between $2l/5$ and $3l/5$. Fix a large integer $A$. Suppose $Q_{2Al}(u)\subset V$. Take the law with free boundary on this cube, with the realized fields there. Applying (5) with scale $\lfloor l/2\rfloor$ to each leg inside the cube, and using Markov's inequality for the fraction of failures, we get the following event depending only on the fields there. Except with probability at most
$$
 C\exp(-c/(\epsilon^2 X_l))\quad\text{or respectively}\quad
 C\epsilon^2 X_l ,                                              \tag{19}
$$
at least $9/10$ of the sites of $Z$ have both leg covariances at least $c_2g(l)$. Constants in (19) can be enlarged so the bounds are trivial above the smallness threshold of (5). None of $c_2$ or the probability constants depend on $A$ once it is large.

For **any** extension to the rest of $V$, apply (18) at $u$ and $v$ with $L=Al$, $r=l$. Choose $A$ so large that for each row fewer than $|Z|/10$ entries can change by $c_2g(l)/2$ or more. Both legs then meet the halved lower bound on at least $7|Z|/10$ common sites. These sites may depend on the extension. [Joining (1)](joining.md), or the binary lemma in the main note, now gives $C_h(u,v)\ge c_3g(l)$ for every extension on the **same** local event. We have avoided an interchange of a union over boundary patterns with a probability estimate for one pattern.

**Finishing the argument.** Put $D^*(u,v)=\max_\tau D_\tau(u,v)$. Equation (14) with the maximum taken on both sides holds with $D^*$ in all terms, since (14) holds first for each fixed exterior. In the direct proof of (13) use the containment condition with radius $2Al$ at both endpoints. Child cubes still fit because $(2A+1)\theta<2A$. Use (19) for the probability bound in (16). For bounded distances use the uniform path estimate (12). For the final patch argument take $m$ the least dyadic integer at least $B R/s$, with $B\ge 100 A$ fixed. For $s\ge 256B$ all required cubes of radius $2Al$ for neighboring pairs are contained in $V$, because $l\le3R/m$, the patch centers are in $Q_n$, and $R\le2n$. Smaller $s$ again use (12). This gives (13) for the maximum, hence (4) and (3), choosing $s$ a sufficiently small fixed fraction of $R$ in the crossover window and using (12) when that fraction is less than one. Under the subgaussian assumption apply (19) to neighboring pairs in §2 for $m\ge B$. On successful edges every retained lower bound is uniform over exteriors. Thus (11) and the rest of the proof of (2) apply to $D^*$ as well.
