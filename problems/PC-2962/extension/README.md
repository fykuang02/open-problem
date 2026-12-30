# Cubic correction to the critical activity of the beach model

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-2962](https://openrsi.foundation/openrsi-physics/commons/p/PC-002962/) · Proposed partial result · Pending expert review

## Statement and dependence on earlier work

Use the nearest-neighbor model on $\mathbb Z^d$ with weights $\lambda^{|s|-1}$ on $s\in\{-2,-1,1,2\}$ and allowed products at least $-1$. Write $\tau=4^{-d}$. I obtain the following candidate expansion for the **actual Gibbs threshold** as $d\to\infty$.

$$
\begin{aligned}
\lambda_c(d)&=1+\tau+K_d\tau^2+J_d\tau^3+O(d^6\tau^4),\\
K_d&=(d^2+d+4)/2,\\
J_d&=4+8d+\tfrac{45}2\binom d2+11\binom d3-12\binom d4.
\end{aligned} \tag{1}
$$

In fact the crossing $\lambda_*$ of the two specified restricted pressures in §1 satisfies, for sufficiently large $d$,

$$
|\lambda_c(d)-\lambda_*|\le 6\exp[-d^2/(\log d)^4]. \tag{2}
$$

This gives no explicit dimension threshold and leaves $\lambda_c(d)>1$ in every dimension open.

[Jacob Damböck, #10449](https://github.com/OpenRSI-Foundation/physics-commons/issues/10449) gives the leading shift $\tau(1+o(1))$. I build directly on the [records](https://github.com/JD-AI-Research-Labs/physics-commons-pc2962/blob/b5f393f84cf05c0c9a4fac23d2533d116d522dfe/geometry.md), [entropy comparison](https://github.com/JD-AI-Research-Labs/physics-commons-pc2962/blob/b5f393f84cf05c0c9a4fac23d2533d116d522dfe/weights.md) and [occupancy argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc2962/blob/b5f393f84cf05c0c9a4fac23d2533d116d522dfe/transition.md) of that work. My [earlier calculation](https://github.com/fykuang02/open-problem/blob/38e69fd5488bd4a8499182eb903456d5528aa5e6/problems/PC-2962/README.md) reached the quadratic term only for restricted pressures.

The key change is to keep the **same polymer exclusion on both sides** of the contour comparison. Exponentiating the sum of the correct one-island weights would already lose a term of order $d^2\tau^2$ per site. An arbitrary-domain pressure estimate puts the remaining boundary errors on the interface. I also enlarge the island scale, check the resulting entropy budget, and compute the cubic term. The details below include the parts of the earlier strategy needed with the changed scales. I use [Peled and Spinka (PS)](https://arxiv.org/pdf/2010.03177), Lemmas 4.1, 4.3 and 8.2–8.3 for lattice geometry and Häggström's sharp threshold as stated in PS §1.3.2.

## 1. The restricted gases on arbitrary sets

Throughout $1\le\lambda\le1+2\tau$. The symmetric patterns are $C=\{-1,1\}$, $P=\{1,2\}$ and $N=-P$. Let $a(I)$ sum the weights in $I$ and put $b=1+\lambda$. For a set $A$ let $A^{+r}$ be its closed lattice $r$-neighborhood, $A^+=A^{+1}$, and $\partial A$ its nearest-neighbor edge boundary. All distances are lattice distances.

For finite $Y$ write $\Xi_F(Y)$ for the gas of nonempty subsets $A\subseteq Y$ connected by steps of length at most two, $|A|\le d$, with mutual distance strictly greater than two. Sum products of the following weights, including the empty product.

$$
 w_C(A)=2\lambda^{|A|}2^{-|A^+|},\qquad
 w_P(A)=w_N(A)=b^{-|A^+|}.
$$

Stars here are always taken in the full lattice. For $C$ the defects have magnitude two and force the sign on each star. Intersecting stars agree on the sign. For $P$ the negative spins all have a positive neighbor by the cutoff and must equal $-1$, forcing positive neighbors to $+1$. This proves the weights relative to unrestricted product choices in $F$ when every star is available. Different components have disjoint stars, with no additional interaction since all spins of $F$ are mutually compatible.

Let $g_F$ denote the infinite-volume limit of $|Y|^{-1}\log\Xi_F(Y)$ on cubes and $p_F=\log a(F)+g_F$. Uniformly for all finite $Y$,

$$
 0\le g_F\le C_0\tau,\qquad
 \left|\log\Xi_F(Y)-g_F |Y|\right|\le C_0 d\tau |\partial Y|. \tag{3}
$$

Here and below constants are absolute. To prove this, distinct closed stars overlap at most twice, hence $|A^+|\ge k(2d+2-k)$ at size $k$. Through each site there are at most $(4\Delta)^{k-1}$ sets of this size with $\Delta=2d^2+2d$, by a plane spanning tree encoding. Thus the through-site sum $s$ is $O(\tau)$. For each fixed $h\in\{1,2,3,4\}$ the part with $h\le k\le d$ is $O(d^{2h-2}\tau^h)$ since
$k(2d+2-k)-h(2d+2-h)\ge(k-h)(d+2-h)$.

For details of convergence, expand the log gas as a sum over ordered lists of $m$ polymers, allowing repeats, of their product weight times $1/m!$ times the alternating sum of connected spanning subgraphs of the incompatibility graph. This formal identity follows by expanding every pair factor $1-1_{\rm incompatible}$ and separating connected components. The absolute alternating sum is at most the number of spanning trees. Indeed fix a total edge order and group connected graphs by their increasing greedy spanning tree. For a given tree the optional edges are precisely those later than every edge on their tree path, and the alternating sum cancels if any such edge is present.

The absolute sum at order $m\ge2$ of terms touching a fixed site is bounded by
$$
 \frac{m^{m-1}}{m!}\ s\,[d(1+\Delta)s]^{m-1}.
$$
Root a labeled tree at a polymer touching the site and sum descendants outward, using the union of the radius-two neighborhoods of their parent sites. At $m=1$ the bound is $s$. These bounds also give convergence with a factor $2^m$, so the formal identity holds at unit multiplier by exponentiating the convergent series. Divide the infinite-lattice terms equally among the distinct sites of their support. Their sum at a fixed site is independent of the site. The difference between the resulting bulk sum on $Y$ and the finite log gas consists only of terms meeting both sides. Their supports are connected by steps of length at most two, hence meet an endpoint of $\partial Y$ or its immediate neighborhood. Summing the rooted bounds there proves (3), including existence and identification of the limit.

## 2. Expansion of the crossing

Set $D=2d+1$, $z_C=\lambda\tau$, $z_P=b^{-D}$. Then
$$
\begin{aligned}
 g_C&=z_C+(d^2-1/2)z_C^2+c_3 z_C^3+O(d^6\tau^4),\\
 g_P&=z_P+[d^2(b^2-1)+d(b-1)-1/2]z_P^2+p_3 z_P^3+O(d^6\tau^4),\\
 c_3&=\tfrac13-d+26\binom d2+80\binom d3+48\binom d4,\\
 p_3&=\tfrac13+7d+250\binom d2+680\binom d3+432\binom d4.
\end{aligned}\tag{4}
$$
Removing polymers of size at least four costs $O(d^6\tau^4)$ per site by dropping their exclusions in an upper bound. For the remaining gas, terms with $m\ge4$ cost that order too by the tree bound using 3 in place of $d$ for the parent size. For $m\le3$ apply the same tree argument with the through-site estimates by size. Total size $k\ge4$ costs $O(d^{2k-2}\tau^k)$ per site for each of the finitely many size lists.

Here is a derivation of the coefficients and the finite enumeration in [check.py](check.py). Mark defect sites with a common variable, factoring out $z_F$ per site. Denote the residual weight of distinct sites $i,j$ by $A_{ij}$ and of a triple by $B_{ijk}$. The pair weight is one at distance greater than two. Otherwise for overlap $l$ it is $2^{l-1}$ in $C$ and $b^l$ in $P$. From the origin, $2d$ sites have $l=1$ and $2d^2$ have $l=2$. Put $H=\sum_{x\ne0}(A_{0x}-1)$. Expanding the log through degree three on large tori, or in cube interiors, gives second and third coefficients

$$
 \frac{H-1}{2},\qquad
 \frac13-H+\frac16\sum_{x,y}
 [B_{0xy}-A_{0x}-A_{0y}-A_{xy}+2],
$$

where $0,x,y$ are distinct and ordered. Indeed the cubic term of the log is the cubic partition coefficient minus the product of the linear and quadratic coefficients plus one third the cube of the linear coefficient. Coincident indices give $1/3-H$. Disconnected triples contribute zero. There are $O(d^4)$ connected triples through zero and their residual weights involve only bounded powers of $b$, so setting $b=2$ in the cubic coefficient costs $O(d^4\tau^4)$ in the pressure.

For connected triples let $l$ now be the sum of all three pair overlaps minus the common intersection size. Then $B_{0xy}$ equals $2^{l-2}$ or $2^l$ in $C$ or $P$ respectively at $b=2$. The triple uses at most four axes by its spanning tree. For each specified set of $r=1,2,3,4$ axes used exactly, the sums of the displayed bracket are respectively
$$
 (6,180,480,288),\qquad (90,1572,4080,2592).
$$
To reproduce, enumerate $0<|x|_1\le2$ in these axes and $y$ distinct from $0,x$ within two of either, requiring every axis to appear. Count twice when $|y|_1>2$ to include the reversed ordering. Pair and triple intersections lie in the chosen coordinate subspace, since a point off it cannot be distance at most one from two distinct centers there. This is a count of overlaps in the high-dimensional model, including when $r<3$. It gives (4) by multiplication with $\binom dr$.

For each finite gas the absolute derivative of its relative log partition function per site is $O(d\tau)$ since each polymer occurs with probability at most its weight and its log derivative is bounded by $D|A|$. The same Lipschitz bound passes to $g_F$. Thus $p_P-p_C$ increases with secant slopes at least $1/3$. Its leading approximation $(\lambda-1-\tau)/2+O(d^2\tau^2)$ gives a unique interior zero. Substituting $b=2+\tau+K_d\tau^2+J_d\tau^3$ in (4) and adding $\log(b/2)$ to $g_P-g_C$ cancels through degree three, as checked below. Taylor errors are $O(d^6\tau^4)$ since $D=O(d)$, $K_d=O(d^2)$ and $J_d=O(d^4)$. This proves (1) for $\lambda_*$. It remains to prove (2).


## 3. Keeping large interfaces and counting descriptions

Write
$$
 \ell=\log d,\quad B=d^3/\ell^2,\quad
 \eta=\exp(-d^2/\ell^4).
$$
Suppose the two pressures differ by at least $\eta$. If $C$ wins take background family $\mathcal B=\{C\}$ with $F_0=C$. Otherwise take $\mathcal B=\{P,N\}$ with $F_0=P$. Sample a finite cube under its spin weights with membership in $F_0$ imposed on the internal boundary. Extend by independent $F_0$ spins at their normalized weights. This section adapts the geometry of #10449, using the higher cutoff $B$ to accommodate the much smaller pressure gap.

For a set $I$ of spins let $R(I)$ be the common compatible spins. Direct enumeration gives the nonempty closed sets $A=R(R(A))$ with nonempty partner,
$$
 \mathcal A=\{C,P,N,\{1\},\{-1\},\{-1,1,2\},\{-2,-1,1\}\}.
$$
A pattern $A$ assigns $A$ on even sites and $R(A)$ on odd sites. The last four types are secondary with $a(A)a(R(A))\to3$.

At an even site $e$ let $I_e$ be its sampled singleton inside the cube and $F_0$ outside. At odd $o$ put $A_o=R(R(\bigcup_{e\sim o} I_e))$. For each $A\in\mathcal A$ record membership in
$$
 Z_A=\{o\text{ odd}: A_o\subseteq A\}^+ .
$$
These are regular even sets in the sense of PS. Every included odd site has all neighbors included. An included even site touches such an odd site and satisfies $I_e\subseteq A$. An excluded odd site has an excluded neighbor with $I_e\not\subseteq A$. An excluded even site has all neighbors excluded. The record of an odd site specifies its type via the least listed set. Its spin belongs to $R(A_o)$ and neighboring even spins to $A_o$. A locally constant record thus specifies a pattern obeyed there. All exterior sites have the record of $F_0$, since each exterior odd site touches an exterior even site and every neighbor has list contained in $F_0$, and exterior even sites touch exterior odd sites.

### Isolating and erasing

Let $D'$ consist of endpoints of edges changing any record. Split into components at distance at most 15. For one such component $D_i$, its seven-neighborhood is nearest-neighbor connected. Isolate it by keeping the records there and extending constantly from the boundary into each complementary component. Each such component has connected complement since every other component touches the kept set. By PS Lemma 4.3 its two-sided boundary is connected and has no change endpoints. Thus continuation works, preserving exactly the changes of $D_i$ and regularity, since each changed edge keeps both incident stars and other sites are locally constant. It agrees with the previous records within 15 of $D_i$, by following shortest paths to the kept set in a region with no other component. The record at infinity specifies the exterior type of this isolated component.

Count the changing edges with multiplicity over the seven sets as $L_i$. A finite nonempty side of a changing regular parity set contains both parities, so $L_i\ge d^2$ by PS Lemma 4.1. Call $D_i$ small for $L_i\le B$. In isolation the number of sites differing from the exterior record is bounded by
$$
 b_d=7(B/(2d))^{d/(d-1)}=O(d^2/\ell^2).
$$
Indeed each finite side obeys the lattice edge-isoperimetric bound by counting occupied lines and using Loomis–Whitney. Each such site is within one of $D_i$, since a site farther away would have its whole radius-two ball of order $2d^2$ with the same record. Thus at distances 2 through 15 all records equal the isolated exterior one.

Erase small components whose exterior type lies outside $\mathcal B$ by filling $D_i^+$ with that record. This removes exactly their changes. No exterior site is within 13 of such a component, because an exterior path to infinity would meet distance 14 and thus carry both the exterior background record and the nonbackground record of the isolated annulus. Spins are unchanged. At most $b_d$ sites per island can now violate its advertised pattern, since even membership in the exterior record sufficed at any site not changed. Each such violation is within one of an erased component. All records within 13 of retained endpoints are untouched.

### Contours

Let $D'$ now denote the retained endpoints and form $K$ from them by adjoining the odd sites of nonbackground type at distance at least two from $D'$. A contour $W$ is a nearest-neighbor component of $K^{+7}$. Extend records from $W$ constantly into each complementary component as before. The boundary layers have background records, since they are at least seven from all generators and any nonbackground odd site is within one of a generator. Denote the resulting regular even sets by $X_A$, the change endpoints by $D_X$ and the analogous generator set by $K_X$. The continuation introduces no changes and $W=K_X^{+7}$. Indeed the retained endpoints within $W$ are unchanged, and every nonbackground odd site inside $W$ is far enough from the boundary to retain its generator decision. Write $L=\sum_A|\partial X_A|$, and let $M_A$ count odd centers of each nonbackground type in $X$, with sum $M$.

Each contour has at least one change, since a constant extension would be a background record everywhere. Each retained small component gives an entire contour by itself. To see this, **isolate it anew after erasures**. The kept seven-neighborhood is untouched and the isolated exterior type belongs to $\mathcal B$. The distance-15 agreement is with the post-erasure records, by the same shortest-path argument since distinct remaining components are still separated by at least 16. Thus there is no added generator within distance 15. In this case $L\le B$ and $M\le b_d$. Otherwise every change component in $W$ has size $L_i>B$ and their number is at most $L/B$.

Only consider contours whose unbounded exterior label is $F_0$. In $X$ every exterior site of the cube has that record. For exterior sites in bounded holes, follow an exterior path to its first contact with $W$ to see this.

### Description count

For fixed $L,M$ and a fixed site $v$ consider contours meeting or disconnecting $v$ from infinity. Put $T_0=C_1d^{C_1}(L+M)$ for a sufficiently large absolute $C_1$, and $n_*=\max(1,\lfloor L/B\rfloor)$. They admit partial descriptions
$$
 X_A^-\subseteq X_A\subseteq X_A^-\cup U_A,\qquad
 U=\bigcup U_A\subseteq D_X^{+3},\qquad |U|\le C_2 L\ell/\sqrt d
$$
with every odd site of $U_A$ having at least $d$ neighbors in $X_A^-$. Their number is at most
$$
 T_0^{C_2}\exp\left(C_2 L\ell^2/d^{3/2}+C_2 n_* \log(eT_0/n_*)\right). \tag{5}
$$

Here are details to clarify the dependence on $M$. Given an anchor in $D_i$, apply PS Lemma 8.3 with reversed parity to the isolated seven sets. Some $J_i\subseteq D_i^+$ of size at most $C L_i\ell/d^{3/2}$ has open neighborhood meeting every changing edge. Then $Q_i=J_i^{+2}$ covers $D_i$ and lies in $D_i^{+3}$. The set $J_i^{+9}$ contains the connected $D_i^{+7}$, with each individual radius-nine ball meeting it. Thus $J_i$ is connected by steps at most 19 and contains some point within two of the anchor. Plane tree encoding in this graph costs $O(L_i\ell^2/d^{3/2})$ nats. Apply PS Lemma 8.2 to each regular even set separately using the rank-one unrestricted rule and that separator. For cost $O(|N(J_i)|\ell/d)$ the isolated records are known outside $Q_i$, in particular just outside it where they agree with $X$. Here $N$ denotes open neighborhood. Both costs are of the first exponential order in (5) upon summation.

Since $W$ is connected with size at most $(Cd)^7(2L+M)$ and meets opposite coordinate rays from $v$, the last site on the positive ray lies among the first $T_0$ positions. A generator within seven of that site either is a change endpoint or has a nonbackground label. In the latter case the path through the last site to its successor encounters a change. An initial anchor thus costs only a polynomial in $T_0$.

Starting with this first $Q_i$, queue every site of discovered $Q_i$ and every discovered nonbackground odd site outside these sets once. At each seed inspect its radius-15 ball in fixed order. Query each site outside known sets for membership in an undiscovered $D_j$, immediately encoding that component at a positive answer. After inspecting the ball, each record outside the encoded sets there follows by a shortest path from the seed. After the last exit from any $Q_i$ the record is known and stays constant, or else start from the known seed record if the whole path avoids the sets. Distinct $Q_i$ are separated and no undiscovered change in this ball remains. This finds all generators by distance-15 connectivity. The queue and all questions cost at most $T_0$ positions since $\sum |Q_i|\le C d^C L$ and there are at most $M$ other seeds. Pad the answer string to this length. At most $n_*$ positive answers and the composition of $L$ into the ordered sizes cost the second exponential in (5), by binomial counting. Finally the union of the separators controls the seven full sets by another application of PS Lemma 8.2. Its size is $O(L\ell/\sqrt d)$, giving the claimed uncertainty, neighbor guarantee and count.


## 4. Comparing gases across an interface

Fix one partial description and the counts $M_A$. A site outside $U$ is called specified. Let $S$ be the union of $U^+$, both endpoints of every edge with distinct specified records, and all specified odd centers of nonbackground type. Put $T=S^+$. These sets are fixed by the description,
$$
 D_X\subseteq S\subseteq K_X^{+4},\qquad T^+\subseteq W .
$$
Outside $S$ all neighbors have the same specified record as the site. Outside $T$ that record gives a background type, by looking at the site or a neighboring odd center outside $S$. On crossing edges of $T$, the endpoints have the same background record and obey it. Indeed $X$ agrees with the post-erasure records on $T^+$, and erased exceptions occur only under nonbackground labels. The regions outside $T$ with distinct labels are nonadjacent. For $F_0=P$ the region there with label $N$ avoids both the exterior and the internal boundary of the cube, by comparison with the neighboring exterior records.

For each $A\notin\mathcal B$ let $Y_A$ consist of the pairs $(o,o+e_1)$ for specified odd sites of type $A$, regarded as a set of sites. Also let $Y_0$ be those sites in the cube off its internal boundary whose full closed stars lie in $T$. Then
$$
 |Y_A|\le2M_A,\quad |Y_0|\ge2M-Cd^C L,\quad
 |\partial Y_0|+\sum_{A\notin\mathcal B}|\partial Y_A|\le Cd^C L. \tag{6}
$$
Indeed away from $D_X^{+12}$ all decisions about these sets and their neighbors see homogeneous specified records. In a nonbackground region every nearby odd center is in $S$, hence every nearby site is in $T$ and none is exterior (a path to a nearby exterior record would already encounter a change). Thus $Y_0$ and the corresponding $Y_A$ both fill this neighborhood. In a background region all those sets are absent. Counting the exceptional layer and using the matching $o\mapsto o+e_1$ proves (6).

### Background insertion

For an event of this type let $\mathcal F$ denote its possible spin restrictions to $T$ and $\omega$ their summed product weights. Flip all signs outside $T$ in the fixed $N$ region when $F_0=P$. This injects the complementary restrictions into legal exteriors for a fresh $F_0$ filling, preserving weight. In that filling allow the **full §1 gas on $Y_0$**. Every defect star lies in $T$ and every defect avoids the internal boundary. Adjacent constrained boundary sites in $T$ may be forced to matching unit spins, which still belong to $F_0$. Different defect sets correspond to disjoint fillings. Comparing total weights in a large box containing both the cube and $T^+$ gives
$$
 {\mathbb P}(\text{event})\le
 \frac{\omega(\mathcal F)}{a(F_0)^{|T|}\Xi_{F_0}(Y_0)}.
 \tag{7}
$$
Indeed the event weight is bounded by the product of the two projected weight sums, and the transformed complementary weight sum times the new filling sum lower bounds the full partition function. By (3) and (6) the log gas in the denominator is at least $2M g_{F_0}-Cd^C\tau L$.

### Defect bookkeeping

Group the exceptional spins violating the post-erasure pattern in $T$ by distance-two connectivity. Each such component $G$ lies in a single erased island with $|G|\le b_d$. It lies inside one $Y_A$ since the matching odd center of every exceptional site is specified with that type. Its full star set $G^+$ and all incident edges lie in $T$ with the same specified homogeneous pattern. To verify this, around the erased endpoints the record after erasure is constant to distance 13, far from retained changes. Odd sites there up to distance ten are nonbackground generators. Any distance-15 link between erased endpoints in that island can be followed by a shortest path staying within eight of them. Its odd sites are generators and its even sites touch generators. Thus the relevant neighborhood, including the radius-three layer around those endpoints, is in one component of $K^{+7}$. If a defect contributes to $T$ this is $W$. Nearby odd centers are then specified in $S$ and their neighbors in $T$. Distinct erased islands have exceptional sets at distance at least 14.

Fix the defect positions and spins, requiring compatibility of adjacent defects. On $G^+$ let $C_x$ be the singleton assigned at defects and otherwise the indicated pattern side restricted by its adjacent defect colors. The cost is
$$
 b(G)=\prod_{x\in G^+}\frac{a(C_x)}{a(A(x))}.
$$
Here $A(x)$ is $A$ or $R(A)$ according to parity. Components have disjoint stars. A site outside $G$ in its star set loses a fixed fraction of its side weight by the defining closure of the pattern. Each ratio inside is bounded. For symmetric patterns and $|G|\le d$ the sum of costs over allowed color assignments is at most $w_A(G)$, exactly by the sign or forced-unit calculation in §1.

For all types, the summed cost through a fixed site of components with $d<k=|G|\le b_d$ is at most $\exp(-c d^2)$. Indeed counting incidences and bounding pairwise common neighbors by two gives
$$
 |G^+\setminus G|\ge\frac{(2dk)^2}{2dk+2k(k-1)}-k .
$$
This exceeds $d^2/2$ in that range for large $d$, while rooted shapes, assignments and inside weights cost at most $\exp(C b_d\ell)=\exp(o(d^2))$. For $1\le k\le d$ the same boundary bound is at least $(d-1)k$, so the through-site cost for secondary patterns summed over all sizes is $o(1)$.

### Entropy upper bound

Count edges $oe$ in $T$ with $o$ odd, $e$ even, such that for some $A$ the site $e$ belongs to $X_A^-$ while the odd type at $o$ is not contained in $A$. Each such edge changes a record. The even color is restricted to a proper subset of the type at $o$ because it must belong also to $A$. Both statements use the original closure description near a retained change. Suppose each witness has at least $m_0$ counted edges.

Assign a witnessing contour to each restriction and split by the exceptional sets and colors above. For each class take its law proportional to spin weights. Its log weight sum equals entropy plus expected log activity. The argument of #10449, equation (8), gives the upper bound
$$
 |T|\log a(F_0)+\frac{|U|\log 7}{2d}-c m_0/d+
 \sum_{A\notin\mathcal B} M_A\log\frac{a(A)a(R(A))}{a(F_0)^2}
 +\sum_G\log b(G). \tag{8}
$$

For clarity, bound even-spin entropy by the sum of neighborhood entropies over odd sites in $T$, adding singleton even entropies for cut edges with even endpoint inside, and dividing by $2d$ by Shearer's inequality. Distribute even log weights with the same multiplicities. Conditional odd entropy is at most the sum of the individual entropies given neighboring even spins in $T$. Each uncertain odd center is within three of retained changes, hence its type is determined by those even spins using the exterior list rule. Its type entropy costs at most $\log 7$ before division. The other types are fixed. Given the type, each even neighbor contributes at most the log of the allowed side weight divided by $2d$, losing at least $c/d$ on each counted edge. The odd spin contributes at most the log of its partner weight. These bounds are the elementary weighted entropy inequality for a finite list. Near exceptional spins the chosen lists replace the respective sides without any counted edges nearby. All incident stars share the same specified type, giving the full log ratios in (8). Missing even neighbors occur only at odd sites of background type. For each such missing neighbor subtract $\log a(F_0)/(2d)$, adding this share for each extra even singleton. Counting degrees converts the baseline $2|T_{\rm odd}|\log a(F_0)$ to $|T|\log a(F_0)$.

When summing the classes in (8), **retain all exclusions between small components of the same symmetric pattern**. Dropping only the other incompatibilities bounds the resulting multiplicative cost by
$$
 \prod_{\substack{A\notin\mathcal B\\ A\ \mathrm{symmetric}}}\Xi_A(Y_A)
 \ \exp\{2M e^{-c d^2}+o(1)M_{\rm sec}\},
$$
where $M_{\rm sec}$ is the sum for secondary types. For the large and secondary components this uses the exponential of summed individual costs, rooted in the fixed sets $Y_A$. There is no multiplicity for possible erased geometries since each restriction was assigned one witness, and only the defect positions and colors were used to split the classes. By (3), (6) the log product is at most $2\sum_{A\ \mathrm{symmetric},\,A\notin\mathcal B}M_Ag_A+Cd^C\tau L$.

Combining with (7), each competing symmetric odd center thus pays $2(p_{F_0}-p_A)\ge2\eta$, up to the negligible large-defect error. Each secondary center pays a positive constant by its limiting weight product. Consequently the probability for one partial description and fixed counts is bounded by
$$
 \exp\{-c m_0/d-\eta M+C |U|/d+Cd^C\tau L\}. \tag{9}
$$

## 5. Absorbing the enumeration cost

For exact records use empty uncertainty in (9). Every changing edge is then counted since the even endpoint is the inner boundary site of each changing regular even set. Thus $m_0\ge L/7$ suffices. For a partial description let $q=\delta L/(d\ell)$ with a sufficiently small constant $\delta$. Each odd site omitting some membership uncertain there has at least $d$ counted edges by the neighbor guarantee. With at least $q$ such sites, (9) gives a cost of order $L/(d\ell)$ since $|U|/d=O(L\ell/d^{3/2})$. Otherwise list those sites and their records at logarithmic cost $O(q\ell)$ by the binomial bound. Take all other uncertain odd memberships as present. This determines all seven sets by regularity, so apply the exact bound choosing $\delta$ small enough. In both cases the resulting probability is at most
$$
 \exp[-c L/(d\ell)-\eta M].
$$

Multiply by (5) and $(M+1)^7$ for count vectors. When $L\le B$, $M\le b_d$ and all placement and polynomial costs are $O(\ell)$ in the exponent. When $L>B$, the position cost is bounded by
$$
 C\frac{L}{B}\big[\ell+\log(1+M/L)\big]
 \le C\frac{L}{B}\big[\ell+\log(1/\eta)+\eta M/L\big].
$$
Here $\log(1/\eta)/B=1/(d\ell^2)$, the reason for enlarging the island scale. The other polynomial factors have log cost $O(\ell+\log L+\log(1/\eta)+\eta M/L)$, also absorbed for $L>B$. The remaining exponential in (5) costs $o(L/(d\ell))$. Summing over $M$ for $L>B$ costs $O(1/\eta)$, again absorbed at this scale. Since $L\ge d^2$, summing over $L$ bounds the probability of any such contour at $v$ by $\exp(-c d/\ell)$. For fixed sufficiently large $d$ the probability with an added diameter lower bound $r$ goes to zero uniformly in the cube as $r\to\infty$, by summability and $|W|\le (Cd)^7(2L+M)$.


## 6. Passing to the Gibbs threshold

For completeness the last step follows #10449. Fill each contour by adjoining its bounded holes. Maximal fills are disjoint and nonadjacent. Indeed two connected contours are nested if one lies in a bounded hole of the other, by connectedness of the hole's complement. If both are in the other's exterior, any hole of one has an escape avoiding the other by passing through the first contour. Their fills cannot touch by an edge since both inside boundary sites would belong to the contours. Each maximal fill has connected two-sided boundary by PS Lemma 4.3, with no changing endpoints on that boundary. A path from outside all fills to infinity can replace each excursion into a fill by a walk on this boundary, which avoids all other fills. Consequently every exterior site has the record at infinity and each maximal fill has exterior label $F_0$. Outside all fills the spins follow $F_0$, since all erased exceptions are inside contours as in §4.

For $F_0=P$, any local limit in growing cubes has positive sign at the origin with probability at least $1-\exp(-cd/\ell)$. The local conditional rule in the bulk gives a Gibbs state. Its reversal is different, proving multiplicity. For $F_0=C$ every contour has exterior label $C$, since it is the only background type. Every magnitude-two site is within two of $K$ by the homogeneous record and erased-island properties. Thus every path of such sites with steps of length at most two lies in just one contour. The diameter estimate proves that reaching distance $r$ by such paths from any specified site has probability tending to zero uniformly as $r\to\infty$.

To transfer this to uniqueness, call magnitude-two sites occupied, with occupied set $O$. Retain precisely the lattice edges with at least one occupied endpoint. In the central law, $O$ avoids the internal boundary and otherwise has weights $\lambda^{|O|}2^{k(O)}$, with $k$ counting all components of this graph including singletons. For $P$ the occupancy weights are $\lambda^{|O|}2^{k_w(O)-1}$ where $k_w$ counts components after wiring the boundary to one site. This sums the independent signs of components, fixing the wired sign positive.

The latter occupancy law dominates the former. Indeed component count is decreasing and supermodular in edges, since adding an edge decreases it only on joining separate components. Retention preserves unions and sends intersections to subsets of intersections, so both counts are supermodular in $O$. By FKG the wired law decreases upon conditioning on empty boundary occupancy. The conditional density relative to the central law is increasing, since the drop in component count under wiring decreases as occupancy grows. Another FKG application proves the comparison.

For the spins, $P$ amounts to fixing the exterior to $+2$. With $-2<-1<1<2$, allowed neighbor intervals have both endpoints nondecreasing, so coordinatewise maximum and minimum preserve legal edges. Product weights satisfy the Holley lattice condition with equality for legal pairs of colorings and their legal maximum and minimum. This gives boundary monotonicity. The plus laws decrease on growing boxes to the maximal translation-invariant Gibbs law, and the reversals increase to the minimal one. Translation invariance and uniform local convergence away from boundary follow by sandwiching between centered boxes and the limiting law. Every Gibbs state lies between these two laws.

The free spin pressure as a function of $\log\lambda$ exists by tiling and subadditivity. Either boundary gives the same limit by adjoining two layers to a smaller free cube. At a site at distance one use the unit spin with the sign of its unique nearest site in the smaller cube, then use $+1$ everywhere farther away. This is legal since all unit spins are compatible. At a differentiability point, convex secant bounds imply equal limiting expected occupied fractions. Under a monotone occupancy coupling, the mean fraction of disagreements therefore tends to zero. Take a uniformly random site as origin. By union bound any fixed window agrees with probability tending to one. The plus occupancy marginal converges locally to that of the maximal law, so the latter inherits the central law's vanishing probability of long occupied paths.

An unpinned component has a fair sign. In the plus box a connection from the origin to the wired boundary requires a distance-two occupied path starting within one of the origin and reaching within one of the boundary. First bound this probability by reaching a fixed distance, then pass to the limit and send the distance to infinity. The maximal law has zero spin mean at every site. Its reversal has the same means, so stochastic order gives equality and hence uniqueness.

Finally, $\lambda_*\pm 6\eta$ are in the activity window for large $d$. At and above the upper endpoint the pressure separation within the window is at least $2\eta$, with $P$ winning, so multiplicity there bounds the threshold from above. Just below the lower endpoint $C$ wins by at least $2\eta$. Take differentiability points of the free pressure approaching that endpoint from below. Uniqueness at those points gives the matching lower bound by the sharp threshold. This proves (2) and hence (1).

## Verification and limits

Run `python -B check.py` with Python 3.10 or later. See [output](check_output.txt) and [research log](log.md). The code checks overlap enumeration and coefficient arithmetic. The contour encoding, entropy comparison and Gibbs argument require mathematical review. This work used OpenAI Codex for comparison, derivation, writing and computation. No grade or independent expert verification is claimed.
