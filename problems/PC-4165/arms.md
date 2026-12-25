# Exterior arms and a variance gap

This section gives a necessary and sufficient condition for absence of a bi-infinite path in the symmetric measure. It uses finite-window probabilities and two successive limits. We do not establish which value the criterion takes.

## 1. The spin lift and a conditional product measure

Identify hexagon centers with the triangular lattice $T$ with coordinates $(i,j)$ and edge directions $\pm(1,0),\pm(0,1),\pm(1,-1)$. For a perfect matching $M$ of the hexagonal lattice, color adjacent centers by **equal** spins if their common side is in $M$ and by opposite spins otherwise. This is consistent on each triangle, which has one equal and two unequal pairs, hence on the plane. Choose the remaining global sign by a fair coin. Thus every triangle sees both signs. The retained edges, precisely the unequal-spin interfaces, will be called contours. A spin cluster uses nearest-neighbor steps of the same sign.

We use the periodic-limit law of the question. The matching law is the symmetric unit-weight ergodic Gibbs measure. By [Glazman and Rey, Theorem 1.4 and Remark 3.5](https://arxiv.org/pdf/2412.11708#page=3), the contours almost surely either surround every face by infinitely many finite loops, or contain a unique bi-infinite path. The dichotomy is between two almost-sure alternatives. The independent global sign preserves the spatial symmetries. We do not need ergodicity of the spin lift.

Put
$$
 C=\{(i,j):i+2j=0\bmod 3\},\qquad
 \mathcal H=\sigma(\sigma_x:x\notin C).
$$
The set $C$ is independent and is preserved by rotations by $60$ degrees about the origin. Given $\mathcal H$, the spins on $C$ are independent. At $x\in C$ the spin is fair if the six neighbors alternate and is forced otherwise. Indeed, two consecutive equal neighbors force the opposite value. When the neighbors alternate, exchanging the two possible central values switches the three alternating matching edges of that hexagon. This involution preserves the matching law by the Gibbs property. It preserves the spin law as well, since one can choose the fair global sign at a site outside $C$. For any finite list of free sites, the switches preserve the neighbors and realize every sign choice with equal conditional probability. This proves the product assertion, including conditioning on the full complement of $C$.

In particular increasing events in these spins are conditionally positively associated, as are decreasing events. For finitely many independent bits this follows by induction, conditioning on the last bit and using nonnegative covariance of two functions monotone in the same direction on a two-point space. Limits of the finite arm events used below inherit the corresponding inequalities. This reasoning does not assume positive association of the original spin field.

## 2. One end on each side

Suppose the contour configuration has one bi-infinite path $P$ and all other contours are finite. Then there is exactly one infinite spin cluster of each sign, and each is one-ended. More precisely, after deleting any finite set of spin sites there is still exactly one infinite component of each sign in the remaining graph.

The path is a proper simple line in the plane by local finiteness of the lattice. On either side, the successive faces immediately bordering the path form a connected walk of one sign. At each turn the face stays the same or changes across the third, matched edge at that vertex. The two sides have opposite signs. Each tail goes to infinity, so there is an infinite same-sign component on each side even after finitely many sites are removed.

For uniqueness, let $K$ be the union of the closed hexagons corresponding to deleted sites. Enlarge it to a compact $K'$ by adding the closed interiors of all finite contours meeting $K$. Only finitely many such contours occur. Any infinite spin component lies on one side of $P$ and outside every finite contour, since it cannot cross a contour and a finite contour encloses finitely many sites.

On the sphere, $P$ with the point at infinity added is a Jordan curve. By the Jordan–Schoenflies theorem followed by a change of coordinates, there is a homeomorphism of the plane taking $P$ to a straight line. The image of $K'$ lies in a disk. Given two infinite components on the same side, choose a face center from each whose image is outside that disk. A compact path in the corresponding open half-plane outside the disk connects their images. Pull it back and perturb within the open complement of $P\cup K'$ to a polygonal path transverse to the lattice edges and avoiding the vertices.

This path can meet only finitely many other contours. For a loop it crosses, replace the portion from first entrance to last exit by a detour immediately outside the loop. The endpoints of the original path are outside that loop. The detour can be made disjoint from $K$, $P$ and all other contours since the loop is compact, misses $K$ and belongs to a locally finite disjoint family. Repeating removes all crossings. Recording the faces visited gives a spin connection avoiding the deleted sites. Hence the two components coincide. This proves the assertion on ends. In the other alternative of the dichotomy there is no infinite spin cluster, since any such cluster would have to escape a surrounding loop.

## 3. Finite annuli

Write $d(x)$ for graph distance from $0$. Fix integers $1\le R<S$. Partition the hexagonal cycle $d=R$ cyclically into six disjoint arcs $I_1,\ldots,I_6$ related by rotation, taking each side with its initial corner and without its final corner. Let $A_i^\pm(R,S)$ be the event of a path of sign $\pm$ from $I_i$ to $d=S$ in the induced graph on $R\le d\le S$. Define
$$
 \begin{aligned}
 p_i&=\mathbb P(A_i^+(R,S)\mid\mathcal H),&
 \mu&=\mathbb E p_i,&
 V_{R,S}&=\operatorname{Var}(p_i),\\
 a_{R,S}&=\mathbb P\left(\bigcap_i (A_i^+(R,S))^c\right).
 \end{aligned}
$$
The mean and variance are independent of $i$. Let $b_{R,S}$ be the probability that there are four distinct sites in cyclic order on $d=R$, having arms to $d=S$ of alternating signs in this annulus. We do not require separate paths of the same sign to be disjoint.

The following finite-window bound holds, where $[u]_+=\max(u,0)$.
$$
 \boxed{\displaystyle
 V_{R,S}\ \ge\
 \frac15\left[\frac{1-b_{R,S}}{3}-a_{R,S}^{1/6}\right]_+^2 .}
 \tag{A1}
$$

To prove this, mark each site of $d=R$ by its sign if it has an arm to $d=S$ and otherwise omit it from the cyclic list. In the absence of an alternating quartet this list has at most two changes of sign. In particular at most two of the six arcs can contain marks of both signs. The number of successful events among the twelve $A_i^\pm$ is then at most eight, and is always at most twelve. Sign symmetry and rotation give
$$
 12\mu\le 8+4b_{R,S}.
$$
The six failures for the positive sign are conditionally decreasing events. Thus for $p_*=\max_i p_i$,
$$
 \mathbb E(1-p_*)^6
 \le\mathbb E\prod_{i=1}^6(1-p_i)\le a_{R,S},
 \qquad \mathbb E p_*\ge1-a_{R,S}^{1/6}.
$$
Take $J$ to be the first maximizing index. By Cauchy–Schwarz and Jensen,
$$
 \begin{aligned}
 6V_{R,S}
 &=\mathbb E\sum_i(p_i-\mu)^2\\
 &\ge(\mathbb E p_*-\mu)^2+
       \tfrac15\left(\mathbb E\sum_{i\ne J}(p_i-\mu)\right)^2
 =\tfrac65(\mathbb E p_*-\mu)^2.
 \end{aligned}
$$
Combining the bounds proves (A1).

## 4. Successive limits

For each fixed $R$, let $S$ tend to infinity first. Each arm event decreases to the existence of an infinite ray from that arc in $d\ge R$ by local finiteness and the infinite path lemma. The same statement holds with a specified starting site. Conditional probabilities converge in $L^2$ by bounded monotone convergence, so $V_R=\lim_{S\to\infty}V_{R,S}$ exists. Write $a_R,b_R$ for the corresponding limits.

In both alternatives $b_R=0$. Indeed there are finitely many possible starting quartets at fixed $R$. In the case of a bi-infinite path, two infinite rays of the same sign can be connected in the exterior by Section 2 applied to $d<R$. With four alternating starting sites this would give two disjoint connections between alternating pairs of points in the exterior of the inner hexagon, impossible by planarity. One can compactify at infinity to view the exterior as a closed disk and perturb the two disjoint finite connecting arcs slightly off the boundary except at their endpoints.

In the case of a bi-infinite path, an infinite positive spin cluster meets the ball $d\le R$ with probability tending to one. A ray from any point of this intersection has a last visit to $d=R$ before staying in the exterior. Consequently $a_R\to0$. If there is no bi-infinite path then $V_R=0$ for every $R$ by absence of infinite spin clusters. We obtain the gap
$$
 \boxed{
 \begin{aligned}
 \text{no bi-infinite path}\quad&\Longrightarrow\quad
       V_R=0\quad\text{for all }R,\\
 \text{one bi-infinite path}\quad&\Longrightarrow\quad
       \liminf_{R\to\infty}V_R\ge1/45 .
 \end{aligned}}
 \tag{A2}
$$
In particular absence is equivalent to
$\liminf_{R\to\infty}\lim_{S\to\infty} V_{R,S}<1/45$.
There is no claim here that one can substitute $S=2R$ or interchange the limits.

## 5. Computing the variance from finite matching events

Only the spins outside $C$ within $R-1\le d\le S+1$ are needed to evaluate $p_i$ given $\mathcal H$. For such an assignment $\tau$, compute $u_i(\tau)$ by filling the forced sites in the annulus and averaging its positive arm indicator over the independent fair sites there. Assign zero on infeasible data. If $w(\tau)$ denotes the probability of the assignment, then
$$
 V_{R,S}=\sum_\tau w(\tau)u_i(\tau)^2
            -\left(\sum_\tau w(\tau)u_i(\tau)\right)^2 .
 \tag{A3}
$$
Equivalently this is the covariance of two arm indicators under independent resampling of the third color given the others.

To obtain $w(\tau)$, choose a finite tree of triangular edges connecting the specified sites, allowing extra sites. Enumerate the spin extensions to the tree. For each extension let $E$ be the dual hexagonal edges of its equal pairs and $D$ those of its unequal pairs on the tree. The probability of that extension is
$$
 \tfrac12\sum_{U\subseteq D}(-1)^{|U|}
             \mathbb P(E\cup U\subseteq M).
$$
The tree determines the spins up to the fair global sign. This also computes the probabilities of the finite arm events by enumeration. For a list of distinct edges $w_j b_j$ the inclusion probability is the determinant of $[K^{-1}(b_i,w_j)]_{i,j}$ with unit edge weights, using the inverse kernel of [Glazman and Rey, Theorem A.4, formula (13)](https://arxiv.org/pdf/2412.11708#page=21). The Fourier integral there has only two simple zeros of its denominator on the integration torus. In angular coordinates the singularities are bounded by a constant times inverse distance, so exclusion of disks of radius $\rho$ costs $O(\rho)$ per entry. Thus these are finite expressions evaluable to arbitrary precision, although direct enumeration grows rapidly. Formula (A3) gives no uniform rate for the inner limit in (A2).

## 6. An arc with nearly complete sign bias

There is a stronger directional test if the arc can depend on the exposed spins. The splitting argument is inspired by [Glazman, Harel and Zelesko, Section 1.4](https://arxiv.org/pdf/2508.20917#page=7). Their non-coexistence theorem does not directly apply to this conditional law, since the signs on the exposed sites are fixed.

For any nonempty consecutive interval $I$ of the inner cycle, including singletons and the full cycle, let $p^\pm(I)$ be the conditional probability given $\mathcal H$ of a $\pm$ arm from $I$ to the outer cycle. Set
$$
 H_{R,S}=\max_I\big(p^+(I)-p^-(I)\big)_+ .
$$
For $0<t<1/4$ one has
$$
 \mathbb P\left(H_{R,S}<1-t-\sqrt{3t}\right)
       \le t^{-7} a_{R,S}+t^{-1} b_{R,S}.                       \tag{A4}
$$

Indeed by Markov's inequality, outside a set of at most the stated probability, the conditional probability of no positive arm is less than $t^7$ and that of an alternating quartet is at most $t$. Work in such an environment. If one site has positive arm probability at least $1-t$, its negative arm probability is at most $t$ because the starting spin cannot have both signs. Otherwise every singleton has positive-arm failure probability greater than $t$.

In the latter case cut the cyclic list at a fixed location and start from its first site. Take the shortest initial interval with positive-arm failure probability at most $t$, then repeat from the next unused site. Each completed interval has failure probability greater than $t^2$ by conditional positive association of the failures for the interval without its last site and for the last site itself. At least four intervals can be completed. Otherwise, after $k\le3$ intervals the unused suffix has failure probability greater than $t$ (equal to one for an empty suffix). Positive association across the pieces bounds the whole failure probability below by $t^{2k+1}\ge t^7$, a contradiction.

For the first four intervals $J_1,\dots,J_4$, conditional positive association gives probability at least $(1-t)^2$ of positive arms from both $J_1,J_3$. It gives probability at least $p^-(J_2)p^-(J_4)$ of negative arms from both $J_2,J_4$. The intersection implies an alternating quartet. Hence
$$
 p^-(J_2)p^-(J_4)\le 1+t-(1-t)^2\le3t .
$$
At least one of these two intervals has negative arm probability at most $\sqrt{3t}$ while retaining positive arm probability at least $1-t$. This proves (A4). The argument applies separately to the opposite bias by sign reversal.

For fixed $R$ there are finitely many intervals. All their conditional probabilities have limits as $S\to\infty$, giving a limit $H_R$ of the maximum. Equivalently one may apply the same proof of (A4) directly to arms to infinity. In the bi-infinite case $b_R=0$ and $a_R\to0$, so $H_R\to1$ in probability. In the nested-loop case $H_R=0$ for each $R$. Thus the finite statistic has the dichotomy
$$
 \lim_{R\to\infty}\lim_{S\to\infty}\mathbb E H_{R,S}
 =\begin{cases}
 0 & \text{for infinitely many surrounding loops},\\
 1 & \text{for a unique bi-infinite path}.
 \end{cases}                                                     \tag{A5}
$$
For finite $R,S$ the maximization is inside the sum over environments with weights $w(\tau)$ of Section 5. Averaging over the global spin sign before maximizing would lose the conditional information.
