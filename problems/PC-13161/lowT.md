# Finite wall removal and a coupling controlled by infinite projected walls

We consider the nearest-neighbour zero-field Ising specification on $\mathbb Z^3$ at sufficiently large finite $\beta$. This note gives the coupling part of a low-temperature reduction. It does not need a period, uniqueness of an infinite surface, a prescribed height graph or a comparison theorem for two-dimensional spin systems.

## 1. Setting and conclusion

A broken primal bond gives a closed dual plaquette. Use adjacency by a common point, including a corner, for plaquettes. Delete all finite connected components of the broken-bond set, reversing the spins enclosed by each deleted component. Denote the resulting spins by $\alpha$ and their remaining surface by $P$. We justify deletion below. Assume almost surely that every vertical column $\alpha_x=(\alpha_{x,k})_{k\in\mathbb Z}$, $x\in\mathbb Z^2$, eventually has prescribed opposite signs at its two ends, the same orientation for all columns. Either orientation works. Put
$$
 t_x=\#\{k:\alpha_{x,k}\ne\alpha_{x,k+1}\},\qquad
 D(x,y)=\sum_k 1_{\alpha_{x,k}\ne\alpha_{y,k}},\qquad
 e_x=t_x-1+\tfrac12\sum_{y\sim x}D(x,y)
$$
where $y\sim x$ means four-neighbour adjacency in the plane. Assume $\sup_x E e_x<\infty$. A flat profile switches once. Its height is the integer $k$ at the switch between $k$ and $k+1$.

A column is **bad** if $t_x>1$ or if its profile differs from that of one of its eight neighbours. Enlarge the bad set by the random finite supports in §3. Write $I$ for the union of the infinite **eight-connected** components of the enlarged set. The decoration is part of the definition of $I$.

**Coupling proposition.** Let $\mu$ be any Gibbs state satisfying the preceding assumptions. For each unit horizontal coordinate vector $g$ there is a coupling $(X,Y)$ of $\mu,\theta_g\mu$ with
$$
 \sum_k\Pr(X_{x,k}\ne Y_{x,k})
 \le C_\beta\sum_y e^{-c_\beta |x-y|_\infty}
               E\big[1_{y\in I}(1+e_y)\big].                       \tag{L1}
$$
Here $\theta_g$ reads the original spin at $x+g$ at the new position $x$. Thus a linear bound on the expected weighted mass of $I$ in planar squares suffices to get bounded total mismatch along a subsequence of square boundaries. The final section gives the consequence.

The reason for including decorations is that a wall enclosing a hole can translate the contents of that hole vertically. Two very tall collections of plaquettes on opposite sides may interact through many small terms. A bound on the effect of an isolated deletion proportional only to the size of the deleted bare wall would require an additional argument. We arrange that every active term outside a removed component undergoes a single common vertical translation.

## 2. Closed bubbles and a relative surface weight

A finite bubble $C$ is a nonempty finite connected plaquette set of even incidence at every dual edge. Its primal edge indicator is the mod-two gradient of an indicator of a unique finite vertex set $V_C$. Indeed unit square cycles generate the primal cycle space, so integration from infinity is path independent. The exterior of a sufficiently large cube is connected. We have $\operatorname{diam} V_C\le c |C|$ and $V_C$ lies inside the coordinate box of $C$ enlarged by one, by following straight rays. Each component of a broken-bond set has even incidence separately.

Each specified finite component can be removed by flipping $V_C$, at a weight ratio of $e^{-2\beta |C|}$ for presence versus absence. The DLR equations give the corresponding bound on occurrence, also with a product of these bounds for any specified list of distinct components. Different components need not have disjoint enclosed volumes. Mod-two flips still commute and only their respective boundary bonds change. There are at most $c_0^s$ connected plaquette sets of size $s$ at a fixed plaquette, by a walk along a spanning tree in the bounded-degree adjacency graph. Consequently only finitely many finite bubbles enclose any fixed vertex almost surely. This constructs $\alpha$ measurably and recovers the original spins from $\alpha$ and the finite bubbles. By construction $P$ has no finite component.

Conditional on $\alpha$, the finite bubbles have the hard-core gas law on the countable list of $C$ not touching $P$. Two bubbles are incompatible when they intersect, including touching at a corner. Activities are $w_C=e^{-2\beta |C|}$. To verify the claim, on the event that no other component touches $C$ and $C$ misses $P$, toggle $V_C$. This preserves $\alpha$ and all the other bubbles and gives the insertion odds $w_C$. The one-coordinate identities imply the finite-coordinate Gibbs kernels by finitely many insertions and deletions. Uniqueness also follows from the coupling estimate in §5, with three-dimensional supports, no obstacle change, and the elementary animal count above.

Here are explicit convergence details for the only series used in integrating this gas. Use ordered nonempty tuples $\Gamma=(C_1,\ldots,C_n)$, allowing repetitions. Their incompatibility graph joins indices of incompatible bubbles, with equal bubbles incompatible. Set $m_\Gamma=\sum_i |C_i|$ and
$$
 c_\Gamma=
 \frac{\prod_i w_{C_i}}{n!}
 \sum_{\substack{G\text{ connected spanning}\\
                 G\subseteq\text{incompatibility graph}}}
      (-1)^{|E(G)|}.
$$
Retain only connected tuples. For any fixed plaquette $f$,
$$
 \sum_{\Gamma:\,f\in\cup C_i}|c_\Gamma|e^{\beta m_\Gamma}
 \le C e^{-c\beta}.                                                \tag{L2}
$$
To see this, order the edges of the incompatibility graph strictly. Group connected spanning subgraphs by their minimal tree from the increasing-order greedy algorithm. Each group consists of the tree plus any subset of non-tree edges later than every edge of their tree path. The alternating sum has absolute value at most one per tree. Root a tree at a bubble containing $f$, overcounting by the possible choices of root. The $n$ choices convert $1/n!$ to $1/(n-1)!$. With tilted activities $v_C=e^{-\beta|C|}$ the rooted labelled tree sum of depth at most $h$ with specified root $C$ is bounded by
$$
 T_0(C)=v_C,\qquad
 T_{h+1}(C)=v_C\exp\left(\sum_{C'\text{ incompatible with }C}T_h(C')\right).
$$
This follows by partitioning the remaining labels among the unordered subtrees at the root. For large $\beta$ the animal count gives
$\sum_{C'\text{ incompatible with }C}v_{C'}e^{|C'|}\le |C|$.
Thus $T_h(C)\le v_Ce^{|C|}$ at every depth, proving (L2). The same proof with any fixed polynomial factor in $m_\Gamma$ works with exponential tilt $\beta/2$, or with tilt $\beta$ by starting the tree argument with $v_C=e^{-\beta|C|/2}$.

For a finite list of allowed bubbles the logarithm of the partition function is the sum of $c_\Gamma$ over tuples in that list. Expanding the product of the pair factors $1-1_{\text{incompatible}}$ and grouping a graph into its connected components gives the exponential of this series. The identity of power series holds at the stated activities by absolute convergence. In the countable gas let $V(P,U)$ denote the probability that no bubble touches a finite plaquette set $U$. Finite lists exhausting the allowed bubbles with other occupations set to zero converge locally to the unique gas law. Indeed the probability of any occupation is at most its activity, so neighbours of a fixed bubble left out of a finite test have vanishing total probability by summability. Every limit therefore satisfies the one-coordinate equations. The same bound controls the tail of the void test. The finite-list ratios and (L2) give
$$
 \log V(P,U)=-\sum_\Gamma c_\Gamma\,
           1_{\Gamma\text{ avoids }P}\,1_{\Gamma\text{ touches }U}.
$$
In particular this void probability is strictly positive.

Suppose a measurable injective change $\alpha\mapsto\alpha'$ modifies only finitely many spins, produces another field whose surface $P'$ has no finite component, and has measurable inverse on its image. Write $\Delta E=|P'\setminus P|-|P\setminus P'|$. Restrict the old and new configurations to bubbles avoiding both surfaces. Keeping every bubble fixed while applying the change to the background is a legal finite spin change. The DLR density on this restricted space changes by $e^{-2\beta\Delta E}$. This follows by partitioning by the finite set of flipped sites and old spin assignments there. Both partitions are countable, and injectivity guarantees disjoint images. Dividing out the two void probabilities yields the following relative density for the law $\widehat\mu$ of the residual field,
$$
 \frac{\widehat\mu(d\alpha')}{\widehat\mu(d\alpha)}
 =e^{-2\beta\Delta E}
   \frac{V(P,P'\setminus P)}{V(P',P\setminus P')}
 =\exp\left[-2\beta\Delta E+
    \sum_\Gamma c_\Gamma
     \big(1_{\Gamma\text{ avoids }P'}-1_{\Gamma\text{ avoids }P}\big)\right].
                                                                    \tag{L3}
$$
The notation means the density of the image sets pulled back by the change. The void formula is a measurable version defined for every admissible surface. Only tuples hitting the finite symmetric difference contribute.

## 3. A positive decoration for the integrated interaction

For the rest of the construction index $\Gamma$ modulo common integer vertical translations, for example with lowest dual vertex height $-1/2$. Keep all horizontal positions. For each plaquette take the columns incident in projection, one for a horizontal plaquette or the two squares bordering the projection of a vertical one. Let $B_\Gamma$ be the union of their closed horizontal sup-norm neighbourhoods of radius one. This set is four-connected and has at most $18m_\Gamma$ columns. Write $P_0$ for the flat surface at height $1/2$, and put
$$
 \begin{aligned}
 E_B&=\sum_{x\in B}e_x,\qquad
 a_\Gamma=1000m_\Gamma^2 |c_\Gamma|,\\
 \phi_\Gamma(P)&=-c_\Gamma\sum_{z\in\mathbb Z}
   \left(1_{\Gamma+z\text{ touches }P}
           -1_{\Gamma+z\text{ touches }P_0}\right).
 \end{aligned}                                                       \tag{L4}
$$
Here $\Gamma+z$ means vertical translation. All sums over $z$ in (L4) have finite support since the columns switch finitely often. The term depends only on the profiles in $B_\Gamma$ and is unchanged under a common vertical shift of them. We have
$$
 |\phi_\Gamma(P)|\le a_\Gamma E_{B_\Gamma},\qquad
 A_\beta^*:=\sum_{\Gamma:B_\Gamma\ni 0} a_\Gamma e^{\beta m_\Gamma}
       \le C e^{-c\beta}.                                           \tag{L5}
$$
Indeed if $E_B=0$, the profiles in the connected set $B$ are the same flat profile. Otherwise $E_B\ge1/2$. There are at most $|B|+2E_B$ faces of $P$ relevant to a contact, counting horizontal switches and vertical differences at edges internal to $B$. Each specified pair of faces can touch for at most three vertical translates. Counting also the flat reference gives at most $3m_\Gamma(2|B|+2E_B)$ terms with multiplicity, below $1000m_\Gamma^2 E_B$. For the second estimate in (L5) choose a tuple face projecting within the required bounded distance of the origin. By a vertical translation put it at one of finitely many fixed positions and use (L2) with the polynomial factor. Coefficients and supports are horizontally covariant.

Put $A=\sum_{B_\Gamma\ni 0}a_\Gamma$. Independently given $\alpha$, activate the index $\Gamma$ with probability
$$
 1-e^{-L_\Gamma(P)},\qquad
 L_\Gamma(P)=\phi_\Gamma(P)+a_\Gamma E_{B_\Gamma},\qquad
 z_\Gamma(P)=e^{L_\Gamma(P)}-1 .
$$
Discard the zero-coefficient indices once and for all. The estimate in (L5) is strict when $E_{B_\Gamma}>0$, since the combinatorial bound there is strictly smaller than the factor $1000m_\Gamma^2$. Thus $z_\Gamma>0$ precisely for $E_{B_\Gamma}>0$, even when the cylinder restriction in §8 sets the interaction term to zero. This allows a common countable record catalogue. The probability is bounded by
$1-\exp[-a_\Gamma\sum_{x\in B_\Gamma}2e_x]$.
It can therefore be generated by first making independent proposals of probability $1-e^{-a_\Gamma}$ for each of the $2e_x$ units at all $x\in B_\Gamma$, then thinning a successful proposal with the appropriate conditional probability. Proposal randomness for different indices is independent. The bound $\sup_x Ee_x<\infty$ and (L5) imply local finiteness of the active supports almost surely.

Adjoin every active $B_\Gamma$ to the bad set. Let $\mathcal U$ denote this union. For any finite spin change as in (L3), the series of changes of $\phi_\Gamma$ is absolutely convergent by (L2) before grouping. The changes of the terms $a_\Gamma E_B$ sum to $A\Delta E$, because $\sum_x(e'_x-e_x)=\Delta E$. The decoration law contributes a factor $\exp[-\sum_\Gamma(L'_\Gamma-L_\Gamma)]$ times the changed active factors $z'_\Gamma/z_\Gamma$, with an absent factor interpreted as one. This follows first on a finite list and then by exhaustion. More explicitly, only indices with supports or their one-step neighbours intersecting the finite changed set of columns can be affected. Their old and new total activation intensities are finite almost surely, and specifying the exact finite set of activations among them gives the exponential times the product of its odds. The new finiteness also follows from the absolute convergence of the changes. Outside this list the coin laws are unchanged.

In particular if a change leaves the weights of all previously active indices unchanged and introduces just a finite active list $\mathcal D$, the joint density ratio is
$$
             \exp[-(2\beta+A)\Delta E]\prod_{\Gamma\in\mathcal D} z_\Gamma(P').
                                                                    \tag{L6}
$$
The pairwise hard-core description below uses this exact cancellation. All active factors being changed are specified explicitly.

## 4. Geometric insertion and removal

### Collars and components

Let $S$ be a finite eight-connected component of $\mathcal U$. In $\mathbb Z^2\setminus S$ use eight-connectivity too. Denote its components by $D_0,D_1,\ldots,D_q$, where $D_0$ is infinite. The collar $K_i$ consists of the sites of $D_i$ at sup-norm distance one from $S$.

Each $K_i$ is eight-connected. For a proof, the finite cycle space over $\mathbb F_2$ of the eight-neighbour graph is generated by triangles. Replace diagonal edges by axial two-edge walks, then split unit squares along diagonals. If the collar split into two parts, take the crossing edges from $S$ to one connected part. Every triangle contains an even number of these edges, since any two vertices in the complement adjacent to a common vertex of $S$ and to each other are in the same collar component. Two crossings to different parts together with a walk in $S$ and a walk in $D_i$ would form a closed walk with odd count, a contradiction.

Every site of $K_i$ is good, hence the entire collar has a common flat height $H_i$. Any site of $S$ adjacent to $K_i$ has exactly that profile as well. Contacts of surface pieces across the partition into $S$ and the $D_i$ occur only through the flat horizontal faces at these collars. Indeed, a vertical face touching a face across the partition has its two incident columns within the closed eight-neighbourhood of a good collar site. Their profiles must agree. Vertical faces on the partition edges themselves are excluded for the same reason. Distinct $D_i$ cannot touch one another.

Each finite hole $D_i$ has finitely many residual faces and all its pieces must join the flat collar $K_i$, since there is no finite component of $P$. The exterior piece of $D_0$ containing $K_0$ is infinite. Otherwise adjoining the finite region in and inside $S$ would still give a finite component, since all contacts to the exterior go through this one connected collar. These arguments permit other infinite surface components in the exterior.

### Catalogue and reversibility

For a finite component record $S$, all its profiles relative to $H_0$, and the list $\mathcal D$ of active indices with supports in $S$. Every active support meeting $S$ is contained in it by connectivity. The relative heights $h_i=H_i-H_0$ of the holes can be read from the profiles on $S$ adjacent to $K_i$. Equivalently, test a candidate on the configuration with flat exterior at height zero and each hole filled by the flat profile of height $h_i$. Require good collars, no finite surface component, and enlarged set exactly $S$ with precisely the specified activations of positive weight. This template test is necessary by the collar observations. It is also sufficient as follows.

Delete the component by making $S$ flat at $H_0$, shifting every profile in each $D_i$ with $i>0$ by $-h_i$, and deactivating $\mathcal D$. No other component of $\mathcal U$ changes its support. Its own profiles and its adjacent collar profiles are either unchanged or shifted together. In particular its relative profile record, and every active weight there, are unchanged. This applies even when the other component surrounds $S$. To see it directly, each other connected component and its one-step collar are in a single $D_i$ since the component is at distance at least two from $S$. An infinite component must be in $D_0$. All contacts at the boundaries of the shifted domains are restored through flat collars. The new flat piece joins every hole collar to $K_0$, so no finite surface component is created.

Conversely, in a configuration where $S$ and its one-step neighbours miss $\mathcal U$, they form a single flat region at some height $H_0$. Insert the recorded profiles at that height, shift each finite hole by $h_i$, and switch on the prescribed list. Hole contents join their collars and the template ensures every inserted piece, including all these collars, connects to the exterior. Thus this inverse is legal with arbitrary decorations and other walls outside the exclusion neighbourhood. The operation changes spins at only finitely many sites, since each affected column has constant ends. Old active supports and their one-step neighbours undergo a common translation on their domain, so all their weights remain unchanged. The energy increment is
$$
 E(W)=\sum_{x\in S}(t_x-1)+
       \sum_{\substack{x\sim y\\ x,y\in S}}D(x,y)
     =\sum_{x\in S} e_x,
$$
with each unordered edge once. Crossing differences are zero. Formula (L6) gives the insertion odds
$$
 w(W)=\exp[-(2\beta+A)E(W)]\prod_{\Gamma\in\mathcal D} z_\Gamma(W).    \tag{L7}
$$
All quantities on the right are determined by the template. This argument treats any depth of nesting and does not assume that a height function describes the infinite surfaces.

For precision about (L3), the background insertion can first be defined on the event that all of $S$ and its one-step neighbours are good. Its image is identifiable from the prescribed profiles relative to the outer collar and the shifted hole collars. It is injective even before specifying the decoration avoidance test. Then restrict to the required coin patterns as in (L6). All profiles, component tests and changes are Borel by finite tests and countable limits.

### Count and activity bound

Put $s=|S|$, $L=\sum_{\Gamma\in\mathcal D}m_\Gamma$, and $\ell(W)=s+E(W)+L$. There is a numerical $K$ with
$$
 E(W)\ge 1,\qquad s\le K(E(W)+L).
$$
A multi-switch column costs at least two. Any unequal diagonal pair forces an unequal axial edge on a two-step path and hence every bad column lies within one step of an endpoint carrying axial cost or is a multi-switch column. Such endpoints belong to the same component. Additional supports have size at most $18m_\Gamma$ and each active support contains a positive cost. For instance $K=64$ suffices.

At fixed $s,E$ the number of undecorated profile records with $S\ni x$ is at most $C^{s+E}$. There are exponentially many connected supports by the tree walk. For each support take the horizontal and vertical faces in $S$ together with the horizontal collar faces of every $K_i$. This is a connected plaquette animal. In the template, paths going through a filled domain can be replaced by paths on its connected collar. The animal has size at most $9s+E$ and contains a specified outer collar face at the normalized height. It determines all column profiles in $S$ because the bottom sign is prescribed. This avoids a separate unrestricted height choice for every face.

For any fixed record, allow every index with $B_\Gamma\subset S$ as a possible decoration and ignore the requirement that the union be exact. By $z_\Gamma\le2a_\Gamma E_{B_\Gamma}\exp(2a_\Gamma E_{B_\Gamma})$ and (L5),
$$
 \sum_{\mathcal D} e^{\beta L}\prod_{\Gamma\in\mathcal D}z_\Gamma
 \le \exp[(2A+2A_\beta^*)E].
$$
In this sum retain distinct indices only. The estimate follows by bounding the product of the exponential factors uniformly and expanding the remaining product of $1+2a_\Gamma E_{B_\Gamma}e^{\beta m_\Gamma}$. The cost near the boundary of $S$ is computed with its flat collars.

For any fixed $\tau>0$ and sufficiently large $\beta$,
$$
 \sup_x\sum_{W:S(W)\ni x} e^{\tau\ell(W)} w(W)\le C e^{-c\beta}.       \tag{L8}
$$
Indeed, before summing at fixed $s,E$ use
$e^{\tau L}\le e^{\beta L}\exp[(\beta-\tau)(E-s/K)]$ on allowed lists. Together with (L7), the remaining exponential in $E$ is bounded by $e^{-(\beta-o(1))E}$ up to the record count, and the factor in $s$ is $\exp[(\tau-(\beta-\tau)/K)s]$. Both sums converge with exponential slack.

### What remains fixed

Write $H(S)=\mathbb Z^2\setminus D_0$ for the filled support. Its diameter is at most $c s$, since it lies in the coordinate box of $S$. By (L7) each specified finite record occurs with probability at most $w(W)$, without any conditioning. Thus by (L8) almost surely only finitely many filled supports cover a given site. Delete all finite records and call the resulting profile field $\zeta$.

This deletion is well defined. Two disjoint nonadjacent supports are either nested in a hole or have disjoint filled supports. For example, if the second is in a hole of the first, the first support together with its exterior is connected to infinity avoiding the second. All other holes of the first also connect to that exterior through the first support. If each support is exterior to the other, every hole of one connects to its own support avoiding the other. In a nested pair the inner operation commutes with the common vertical shift by the outer operation. At every fixed site all relevant deletions are consequently finite and order independent. The field $\zeta$ and the enlarged infinite set $I$ are unchanged under every finite insertion or deletion. At sites in $I$ the profile is untouched. Outside $I$ every site ends up good. In particular for any nearest planar neighbours,
$$
 \sum_k 1_{\zeta_{x,k}\ne\zeta_{y,k}}
      =1_{\{x,y\in I\}}D(x,y).                                      \tag{L9}
$$
No Gibbs assumption on the field $\zeta$ is needed.

Condition on $(I,\zeta)$. Record occupations have the hard-core one-coordinate kernels with weights (L7), exclusion at planar sup-distance at most one, and obstacles $I$ with the same exclusion distance. This follows by testing (L7) against arbitrary functions of the unchanged quantities and all other records. The field $\alpha$ can be reconstructed by applying the records from outer to inner at each site. In particular,
$$
 \sum_k 1_{\alpha_{x,k}\ne\zeta_{x,k}}
 \le B_x:=\sum_{W:x\in H(S(W))} E(W)1_{\{W\text{ present}\}} .       \tag{L10}
$$
For a flat hole, the height change or the profile difference in $S$ is bounded by the total axial variation in the record. Use a four-neighbour simple path from the chosen site or the hole to the exterior in its filled template, with the other holes flat. Its nonzero differences all belong to $S$. The triangle inequality for the column Hamming distance proves the bound, applied one record at a time from outside in. The column at the next insertion point is then flat. This order avoids multiplying a height shift by the number of switches of an inner record.

## 5. A coupling estimate for two hard-core gases

We give details to cover nonperiodic obstacles and conditioning on random exterior data. Consider a countable polymer list with connected finite supports $S_a$, size parameters $\ell_a\ge1$, activities $w_a$ and hard-core exclusion. Let $|S_a|+\operatorname{diam} S_a\le C_0\ell_a$. Incompatible supports and supports excluded by an obstacle are within some fixed distance $b$ of one another or the obstacle. The obstacle rule is local to this neighbourhood. Suppose
$$
 \sup_x\sum_{a:x\in S_a}w_a e^{\tau\ell_a}\le\varepsilon
$$
with $\tau$ large enough depending only on the geometry and $\varepsilon$ small enough. The respective occupations given all other occupations are zero if excluded and otherwise Bernoulli of parameter $w_a/(1+w_a)$.

Take two such laws, with common polymer list, activities and pairwise incompatibilities. Let $O$ contain all obstacle differences. A single coupling can achieve simultaneously
$$
 p_a:=\Pr(\text{occupations of }a\text{ differ})
 \le C w_a e^{\ell_a} e^{-\lambda\operatorname{dist}(S_a,O)}         \tag{L11}
$$
for some fixed $\lambda>0$, with a zero right side for empty $O$. The laws and obstacles may be conditional on a common random parameter, in which case (L11) holds conditionally.

Indeed minimize a sum of the mismatch probabilities with strictly positive summable weights over the couplings. In the conditional case keep the joint marginal of parameter and each gas prescribed, with the same parameter for the two. This set is tight and closed for weak convergence on the product of the parameter space and two occupation spaces. Use a Polish realization of the standard Borel parameter. The objective is bounded continuous. Replacing the pair of bits at one index by their conditional one-bit laws coupled by a common uniform preserves the two required marginals. At a minimizer it cannot strictly improve the cost on any measurable subset of parameters, since we could apply it just on that subset. Conditional on the parameter, simultaneously for every $a$,
$$
 p_a\le w_a\left(1_{\operatorname{dist}(S_a,O)\le b}
             +\sum_{a'\ne a:\,a'\text{ incompatible with }a}p_{a'}\right).
$$
Call the nonnegative linear part $K$. With $v_a=w_a e^{\ell_a}e^{-\lambda\operatorname{dist}(S_a,O)}$ we have $Kv\le v/2$. Indeed there are at most $C\ell_a$ sites within $b$ of $S_a$, and for a neighbour $a'$ the distance factor changes by at most $\exp[\lambda(b+C_0\ell_{a'})]$. Use the summability bound with $\tau>1+\lambda C_0$, then take $\varepsilon$ small so $C\varepsilon\ell_a e^{-\ell_a}\le1/2$. The same works with $v^0_a=w_a e^{\ell_a}$, omitting the distance factor altogether. The source term is bounded by $e^{\lambda b}v_a$. Iterating and using $p\le2v^0$ to control the remainder gives (L11). Identical obstacles give uniqueness. This proof applies also to three-dimensional plaquette supports, with graph distance or an equivalent lattice distance. Their activities satisfy the required bound by the tree walk count.

## 6. From polymer coupling to spin coupling

Choose a residual sample and its decorations from $\mu$, keep only $(I,\zeta)$, and use the translated pair of these quantities for $\theta_g\mu$. This is a coupling of the two parameters because the construction is horizontally covariant. Conditional on this common information, use (L11) for the finite records with $O=I\cup(I-g)$. The exact kernels were proved in §4. If no differing record has a filled support covering $x$ and $x\notin O$, the two residual profiles at $x$ agree. Indeed their base profiles agree by (L9), and the same nested records act there. Filled supports covering $x$ are ordered by inclusion, since supports are nonadjacent.

By (L8) and (L11), conditional on the parameters, the probability of a differing record with filled support covering $x$ is at most $C\exp[-c\operatorname{dist}(x,O)]$. To see this sum over $s$ and a possible anchor within $O(s)$ of $x$, taking out the distance factor at $x$ at a cost $e^{O(s)}$. The polynomial number of anchors is absorbed by choosing $\tau$ large. The conditional second moment of $B_x$ from (L10) is uniformly bounded. The one-bit equations give probability at most $w(W)$ for one record and at most $w(W)w(W')$ for two distinct records by conditioning on all others in turn. Thus the second moment is bounded by the sum of $E(W)^2 w(W)$ plus the square of the sum of $E(W) w(W)$ over filled supports covering $x$. Both are uniformly bounded by (L8). This uses no independence of nested records.

For $x\notin O$ combine (L10) for the two gases with Cauchy–Schwarz on the differing-record event. For $x\in O$ use (L10) directly and add the base difference (L9), which is bounded by $2e_x1_{\{x\in I\}}$ in the initial sample. On $I$ this cost is unchanged by deletion of any finite records. Consequently there is a coupling of the two residual fields $\alpha,\alpha'$ satisfying
$$
 E\sum_k 1_{\alpha_{x,k}\ne\alpha'_{x,k}}
 \le C\sum_y e^{-c|x-y|_\infty}E[1_{y\in I}(1+e_y)] .              \tag{L12}
$$
Here $e^{-c\operatorname{dist}(x,O)}\le\sum_{y\in O} e^{-c|x-y|_\infty}$, and the fixed unit shift costs only a constant.

Given the two residual fields, couple their bubbles by (L11) with obstacle differences $P\triangle P'$. The conditional law of the bubbles given the residual field is that of §2, since the decorations were fresh randomness given that field. If the original spins differ at a primal vertex $z$, either the residual spins already differ there or some differently occupied bubble has $z\in V_C$. By (L11) the latter event has conditional probability bounded by
$$
 C\sum_{f\in P\triangle P'}e^{-c\operatorname{dist}(z,f)} .
$$
In fact any bubble enclosing $z$ has a face at distance at most $C|C|$ from $z$, and the corresponding exponential and polynomial costs in summing (L11) are absorbed by the elementary bubble count. Each differing face has a primal endpoint with different residual spins and at most six faces use one vertex. Sum in the vertical coordinate and convolve the resulting planar exponential kernel with (L12). This gives (L1).

## 7. Consequence of the linear mass bound

Suppose
$$
 E\sum_{x\in Q_R}1_{\{x\in I\}}(1+e_x)\le C(1+R)                    \tag{L13}
$$
uniformly over translated planar squares $Q_R$ of radius $R$. By (L1), the sum over $Q_{2R}$ of expected column mismatch is $O(R)$. Choose some square radius from $R$ to $2R-1$ for which the sum on the exterior lateral ring is bounded independently of $R$. For this finite square take caps sufficiently far away that the mismatch sum on their two outer layers is also bounded, using the absolute column sums. These prisms exhaust the lattice as $R$ increases.

For a coupling of the two exterior laws of a finite prism, joint convexity of relative entropy bounds the entropy between the two interior marginals by the mean entropy of the finite conditional Gibbs kernels. Each crossing bond with differing exterior spin costs at most $4\beta$, by separately comparing exponents and log normalizers. This gives a uniform bound on the prism entropies. It implies absolute continuity by data processing on events and approximation by cylinder events. If $\mu$ is pure, so is $\theta_g\mu$, and distinct pure Gibbs states are mutually singular by their different almost sure tail limits of some conditional local expectation. Thus $\mu=\theta_g\mu$. Both horizontal generators can be used. In fact for a horizontally invariant $\mu$ satisfying (L13), invariance of the decoration construction implies $I=\varnothing$ almost surely. In that case $\zeta$ is flat at a single integer height. Given this height the finite gas is unique by (L11), as is the conditional bubble gas. Identification with a flat Dobrushin state additionally uses the reference construction below.

## 8. Flat references from finite horizontal cylinders

This section supplies a possible independent reference construction for the argument proving (L13). It also identifies the phase in §7. Keep the exterior spins of $Q_M\times\mathbb Z$ fixed at the flat profile of height zero, and take any Gibbs state inside this infinite cylinder. Existence follows by a limit with finite vertical caps. Denote such a state by $D_M$. Use the whole lattice to define broken bonds, including the fixed exterior plane.

### Finite-cylinder deletions

A pair of adjacent levels on the upper half-axis can be forced to be entirely plus across the cylinder with a strictly positive conditional probability depending only on $M,\beta$. Likewise force two minus levels below. The one-site finite-energy bound applied to the finitely many spins gives this assertion even conditioned on all other layers. Testing disjoint pairs shows complete horizontal barriers occur on both sides with geometric tails at fixed $M$. The exterior has the prescribed signs there as well. No connected broken surface can cross such a double layer. In a bounded height range the horizontal cross-section of the cylinder is finite. Thus all infinite surface pieces belong to the unique component containing the exterior flat plane, and it differs from that plane by finitely many faces almost surely. All finite bubble fillings are inside the cylinder. Indeed a finite component contains no face dual to a bond between two exterior sites, since any such broken bond is on the connected exterior flat plane. Every exterior site has a path to infinity in the exterior. Its filling parity for the finite component must therefore be zero. The residual field has the exterior flat signs beyond the barriers, by horizontal connection to the exterior at those levels in the residual field.

In §2 restrict the bubble list to $V_C\subset Q_M\times\mathbb Z$. The list remains invariant under vertical translations. In (L4) set $\phi_\Gamma$ to zero if some bubble of the tuple is excluded, retaining the same $a_\Gamma$ as in full space. Then (L5) is unchanged, and the cancellation in (L6) still uses the same constant $A$. All estimates for the weights $w_M(W)$ hold uniformly in $M$. The bad set in this reference is finite. The expected number of activations given its residual field is bounded by $2A\sum_x e_x$, which is finite almost surely at fixed $M$. Consequently all enlarged components are finite.

Deleting such a component preserves the prescribed exterior. If the support does not meet an exterior column, every such column belongs to the unbounded complement by the connected exterior. If the support meets the exterior, follow an exterior path from it to infinity and take the last exit. Its flat exterior endpoint lies on the outer collar, so $H_0=0$. For each hole containing an exterior site take an exterior path to infinity and the first entry into the support. Its previous point lies on the hole collar, giving $H_i=0$. Neither the flattening nor the hole shifts change any pinned column. Thus every occurring component may be deleted, even if not all insertions at the cylinder edge are allowed. After deleting all components the remaining profile is flat at height zero on the whole plane.

The inverse insertion on the image of a deletion has density (L7) with the cylinder weights. For any list of distinct specified finite decorated records $W_i$ and distinct specified physical bubbles $C_j$,
$$
 \Pr_{D_M}(W_i\text{ and }C_j\text{ all occur})
 \le \prod_i w_M(W_i)\prod_j e^{-2\beta|C_j|}.                     \tag{L14}
$$
First condition on the residual field and its independent decorations to bound the bubble occurrences by their activities. Then successively delete the specified records, using their injective inverses on the images. The other relative records are preserved by each deletion, including nested ones. Thus (L14) needs no canonical wall-deletion theorem. If a local test uses separate proposal coins and multiplies the bound (L14) by their success probabilities, its coins must be freshly sampled independently of these record decorations.

### Depth and the cylinder limit

Let $R_x=\sum_{W:x\in H(S(W))}\ell(W)1_{\{W\text{ present}\}}$. By expanding the product of $1+(e^{c\ell(W)}-1)1_{\{W\text{ present}\}}$ and using (L8), (L14), we get $\sup_{M,x}E_{D_M}e^{cR_x}<\infty$ for some $c>0$. Every face height of a normalized template is at most $C(s+E)$ in absolute value. This follows from its connected animal containing the outer collar at height zero, including the inner collar heights. Restoring records in outer to inner order shows every vertical switch above $x$ has absolute height at most $C(1+R_x)$. In particular the probability of a wrong residual spin at depth $h$ is at most $C e^{-c h}$ uniformly. The same holds for a residual face at depth $h$, using both incident columns. Bounding only the integrated number of mismatches in (L10) would not alone prove this height estimate.

For a homogeneous plus reference the residual field is identically plus. One way to see this is to take finite plus boxes. Every bubble filling is internal, and the animal count and deletion bound are uniform. At a fixed site the operation of flipping only bubbles of size at most $n$ is local, with uniform error $C e^{-c n}$. Passing to the plus limit and increasing $n$ proves the assertion. Spin reversal gives the minus case. Both references have the same full-space bubble gas without obstacles.

At a site of depth $h$ compare the conditional bubble gas of $D_M$ with the corresponding homogeneous gas by (L11). Obstacles are the residual surface and the cylinder exterior. A bubble whose filling is not contained in the cylinder has a horizontal face over an exterior column, by following a vertical ray from an outside point of its filling. Hence the obstacle test has exactly the locality bound needed in §5. Sum the disagreement estimate for bubbles enclosing the site as in §6. The exponential convolution of the expected residual face density gives $C e^{-c'h}$, and the exterior costs at most $C e^{-c'\operatorname{dist}(x,Q_M^c)}$. In particular any local limit $D$ has
$$
 0\le m-s_kD(\sigma_{x,k})\le C e^{-c|k|}                            \tag{L15}
$$
for the signs of the prescribed split. This argument gives the depth estimate from the gas itself.

For clarity the cylinder limit exists and is determined by the flat base and the full-space gas of §4. Take a subsequential limit of the occupation bits. For each fixed record its support, filled support and collars eventually lie inside the cylinder, so insertion is allowed whenever no incompatible record occurs. Its weight tends to (L7) because the finitely many activated tuple coefficients on that record eventually have their full-space values. Truncating incompatible records to bounded $\ell$ misses an event of uniformly exponentially small probability by (L8) and (L14). There are only finitely many records of bounded $\ell$ meeting a fixed site. The limiting one-bit kernels are therefore those of the full-space finite-record gas with no obstacles. This gas is unique by §5. Reconstruction from the flat base by the records is local in the limit of a cutoff on $\ell$, with uniform error tending to zero on each finite set by the filled-support bound. Thus the residual law converges. No finite surface component can appear in the residual limit because a specified finite isolated component is a cylinder event. Likewise the residual profiles have the required ends by the depth estimate.

To restore physical bubbles one can pass the one-bit kernels jointly with the residual field. A fixed bubble's exclusion by $P$ is a local test. The tail of its incompatible neighbours is uniformly small, and filling an observed site by bubbles above a size cutoff again has exponentially small probability. Thus the limiting physical law is exactly reconstruction from the limiting residual field and its unique conditional bubble gas. The spin law $D$ is Gibbs by finite range. All finite lists of specified decorated records reconstructing the limiting field have the stated exclusion rule. For any fixed column, almost surely only finitely many records covering its one-step neighbourhood by filled supports occur. Consequently its bad and activated memberships are those in the reconstructed finite records. No additional infinite enlarged component is created.

One detail of this last identification is the distribution of the decoration bits given the limit field. For a fixed tuple the conditional coin probability is a function of finitely many full columns, with agreement outside a bounded vertical interval except on an event of uniformly small probability by the depth bound. It is therefore legitimate to pass the identities for finitely many independent coins to the limit. The probability of an active support of mass greater than $n$ meeting a fixed site tends uniformly to zero by (L5) and the uniform first moments of the local costs. These moments follow from the exponential height bounds. Truncating both tests identifies the constructed record bits and the enlarged components from the limiting coins. In particular $I=\varnothing$ and $\zeta$ is flat at zero almost surely for $D$.

Conversely, any Gibbs law satisfying §1 with $I=\varnothing$ and this same fixed $\zeta$ has law $D$, by uniqueness of the two successive gases. The argument applies to $D$ conditioned on any positive-probability spin tail event. Such conditioning preserves the Gibbs equations and the same almost sure base and obstacle statements, because the fresh coin laws are unchanged. The first moments required in §1 remain finite uniformly by division by the probability of the event. This proves tail triviality of $D$. Vertical translation gives $D_h$ for every integer height $h$.

In §7, after horizontal invariance of a pure state has been established, $I=\varnothing$ implies $\zeta$ is a flat profile at some finite integer height. Conditional on this height the same fixed-base reconstruction gives exactly $D_h$. This is a countable mixture of Gibbs laws, so purity forces one height. This identification uses the infinite vertical cylinder definition of the axial Dobrushin states.

## 9. A deliberately loose sufficient temperature for this coupling argument

Here are numerical margins for the gas estimates of this note, using unit couplings and natural logarithms. One may take $\beta\ge 10^5$. This bound is not optimized. If an external proof of (L13) uses a further temperature condition it must be imposed as well.

* A dual plaquette has at most $4\cdot12=48$ possible neighbours including itself. A connected animal with a fixed face and size $n$ has at most $48^{2n}\le e^{8n}$ possibilities. For (L5) absorb $1000m^2\le e^{9m}$ into the tilted activities. In the tree proof use $v_C=e^{-(\beta-9)|C|}$. The rooted sum of $v_Ce^{|C|}$ at any face is at most $\sum_{n\ge1}e^{-(\beta-18)n}\le2e^{18-\beta}$. Multiplying by 48 and the parent size still gives the required tree bound. At the projected origin there are at most 45 possible marked faces modulo height, from nine columns with one horizontal and four bordering vertical faces each. Thus $A_\beta^*\le90 e^{18-\beta}\le e^{-\beta/2}$.
* At fixed $s,E$ the supports through a given site number at most $8^{2s}\le e^{5s}$. The anchored collar animal has size at most $9s+E$, and its count summed over these sizes is at most $e^{9(9s+E)}$. Thus $e^{90(s+E)}$ bounds the number of records before decorations. Take $\tau=\beta/512$ and $K=64$ in (L8). Including this count the total tilted weight at fixed $s,E$ is bounded by
$$
 \exp\big[(90+\tau-(\beta-\tau)/64)s
          +(90-\beta+2A+2A_\beta^*)E\big].
$$
Both coefficients are negative, the first at most $-\beta/100$ and the second at most $-\beta/2$. Summing over $s,E\ge1$ gives the upper bound $e^{-\beta/128}$ on (L8), also for the cylinder weights.
* In §5 use the planar sup distance or the sup distance between plaquette centres in $\tfrac12\mathbb Z^3$. Adjacent centres are within one, and a neighbourhood of radius one has at most 125 points. Take $b=1$, $C_0=2$, $\lambda=1$ and use $\tau=20$ in the coupling lemma. The two gases each have $\varepsilon<10^{-3}$. In the comparison of $Kv$ with $v$ the coefficient is at most $125 e\,10^{-3}\ell_a e^{-\ell_a}<1/2$. The tilts used in the sums over filled supports and bubble fillings fit within 20, since a site in a filled support or a filling is within twice the size of any one of its support points. All extra polynomial counts are summable with the remaining exponential slack.

## Historical scope

The use of bounded cost for a translation has a precedent in comparisons of different boundary conditions. [Coquille, van Enter, Le Ny and Ruszel, §§4.1–4.2](https://arxiv.org/pdf/1804.04889) distinguish a uniform energy comparison from an expected energy or relative entropy comparison in the two-dimensional long-range Ising problem. Their discussion and references [9] and [20] point to Dobrushin and Shlosman on low-temperature translation invariance and Gertzik on nonfinite interactions. In the isotropic two-dimensional pair example their first-moment summability condition reads $\sum_{x\in\mathbb Z^2}|x|\,|J_{0x}|<\infty$, corresponding to exponent greater than three for a pure power. [Merola](https://math-mprf.org/journal/articles/id880/) addresses the translation-invariance problem for a two-dimensional ferromagnetic Kac interaction. None of these statements is assumed to apply to an effective field of whole spin columns. This note works on the original three-dimensional Gibbs specification. The two older primary chapters were not available for a direct textual verification here, so no precise general theorem of theirs is invoked.
