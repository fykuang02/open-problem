# PC-90640 · Switching close pairs in order of separation

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090640/)

**Partial result.** For rate-one random interchange on the cubic lattice there are no infinite loops in the sense of the question whenever
$$
 1-e^{-\beta}\le 1.03\,p_c .
$$
The 5 percent target remains open. This is a computer-assisted comparison proof. The final scalar bounds and a walk count use only integer arithmetic.

[Betz, Klippel and Kraft](https://arxiv.org/pdf/2408.00648) use blocking pairs. The earlier submissions include [Denis Titov, #5361](https://github.com/OpenRSI-Foundation/physics-commons/issues/5361) at 1.011 and [Xinyi Bai, #5440](https://github.com/wwwbxy123/physics-commons-solutions/blob/95a0e28ce7ded3e9a1b3a6515f40f262a5bddd5c/pc-90640/PROOF.md) at 1.027. I use Bai's glued comparison and cost decomposition, Lemmas 2.2 and 3.2, and the two-witness method of Lemma 4.2. The new interpolation switches the **shortest separations first**, using singleton mass to pay for them. A second conversion rate on pairs already reached by this moving cutoff compensates exactly for an earlier-pair error in the cost. The cost factor faced by a very short pair thus approaches one. Details follow, including the modifications required in the two local bounds.

## Interpolating law

Take a finite subgraph. Use a time circle of circumference one. The source is the full time line at the origin, the target all time lines at ambient distance at least $R\ge3$. Wire each terminal set internally. A glued link joins all four half-segments there. A true link joins them crosswise. Write $h$ for the indicator of a connection between terminals in this space-time graph. Gluing a true link or adding a glued link cannot decrease $h$. Edges meeting terminals are boundary edges. Give those the original Poisson law with every link glued. The others are interior edges.

Write $b=\beta$, $p=1-e^{-b}$. We work on $.230\le b\le .444$. The probability weights below are in units of $e^{-b}$. On each interior edge, independently, use the following law at cutoff $0<r<1/2$.
* Empty has weight $1+D(r)$, one uniform glued link has weight $b-D(r)$.
* For exactly two links the total law is unchanged. Parameterize a pair by the beginning of its shorter arc, uniform, and the separation $y\in(0,1/2)$ with weight $b^2\,dy$. For $y\le r$ both links are true with probability $t(r)$, otherwise glued. For $y>r$ both are glued.
* Counts $k\ge3$ have weight $b^k/k!$ with independent uniform glued times.

We choose $0<t\le1$ increasing with $t(1/2)=1$, $0\le D\le d=.03(e^b-1)$ decreasing to zero. At zero cutoff this is ordinary percolation on interior edges with parameter $p_0=p-e^{-b}D(0)$. At final cutoff it dominates the original loop test by gluing. It suffices to make $\mathbb E h$ nonincreasing.

Let $C$ sum over interior edges the expected increment between empty and insertion of a uniform glued singleton, with all other edges sampled at $r$. Let $C_0$ count only the contribution where no adjacent edge has true links. Write $G(y)$ for the analogous sum of the expected difference between a glued pair and the true pair at the same times of separation $y$, and $\bar G=r^{-1}\int_0^r G(y)\,dy$. These are nonnegative. Product differentiation gives
$$
 e^b(\mathbb E h)'=-D'C-b^2 tG(r)-b^2t'\!\int_0^rG(y)\,dy.                 \tag{1}
$$
This holds almost everywhere by absolute continuity: expand the finite product by edge differences, with multiple replacements of order $O((dr)^2)$ in total variation. The moving upper-limit term has continuous averaged integrand in the inserted separation off 0 and $1/2$, by stable time order outside null ties.

## Cost of restoring a singleton

Put
$$
 l_0=rb^2,\quad l_1=\frac{2rb^2}{b-d},\qquad
 M=(1+l_0)^8(1+l_1)^2,\qquad H=(1+l_0)^8(1+l_1/2).
$$
Then
$$
 C\le M C_0+10 t r b^2 H\,\bar G .                                    \tag{2}
$$
This is the cost decomposition of #5440 with true pairs uniform up to $r$ and different empty and singleton probabilities. The cost here is insertion of just one glued link, which can only reduce the cost since it can be extended to a glued pair. The following argument records why the same constants work.

Fix an insertion edge $e=uv$ with at most ten neighbors. Call its environment pivotal if connection is absent with $e$ empty but possible with a glued insertion. With no true neighbor this is precisely the event counted in $C_0$: the two continuous lines at $u,v$ belong to different terminal components. On this latter event at most eight neighbors are empty, and on each side at most one incident singleton is essential to its terminal connection. Indeed a simple path to the terminal uses only one incident edge when leaving that vertex.

Here is the counting argument with true neighbors. Make $e$ empty. Erase all neighboring true pairs for a baseline graph, and consider also the graph with all those pairs glued. We charge the pivotal environment to either a no-true-neighbor pivotal environment or a gain at a neighboring true pair. To do so we may erase true pairs or replace each by one glued singleton using one of its two times.

1. If erasing all pairs already connects terminals, erase successively until the first connection. At that last pair there is gain, since gluing dominates erasure. Charge it keeping the other changes already made.
2. If even gluing all pairs leaves terminals apart, it puts $u,v$ on opposite terminal components since the insertion can connect them. In the graph of baseline components, all added links touch one of the two distinguished components containing $u,v$. For each side missing its connection in the baseline retain just one link directly to its terminal component. Such a link exists by a simple path from that terminal to the first distinguished component. Erase all other pairs. This gives a no-true-neighbor pivot and the retained singletons are essential.
3. Otherwise take a simple connecting path in the quotient by baseline components using the added links. If it visits both distinct distinguished components, retain only the first link leading from its initial terminal to the first such component and the last one from the second to its terminal, omitting a link when that terminal already lies there. Since a middle link is omitted, this gives the same pivot charge. The retained links, if both needed, are from different edges since they attach to different distinguished components.
4. In the remaining case the path visits just one distinguished component, possibly containing both $u,v$. It uses at most two links. Erase the pairs off the path first, charging any first connection as in step 1. If one pair suffices on the path, gluing it now connects and gives gain. If two are needed, fix an order on edges, change the earlier to its path singleton, and charge its gain if this connects. Otherwise charge gain at the later pair. This last charge uses one earlier singleton. With the charged pair absent, the endpoint of $e$ shared with that pair reaches one terminal via the singleton. Deleting that singleton disconnects the terminal from the entire subset of $\{u,v\}$ connected to that endpoint, since the other distinguished component, if different, is off the path and is neither terminal. There is at most one such incident singleton in the image: a simple path from the terminal stopped on first reaching that subset must use it as its last edge.

The mass ratio for erasing a true pair is $trb^2/(1+D)\le l_0$, and for a specified retained time is $trb^2/(b-D)\le l_1/2$ by uniformity. Sum preimage weights over subsets of eligible empty and essential singleton edges and the two time choices. The pivot images cost at most $M$. For gain images remember the charged pair's times separately, distributed as for $\bar G$, and insert the empty $e$ into the image. The ratio is $trb^2/(1+D)$. Among the other nine neighbors there are either at most nine empty choices, or at most eight and a single eligible singleton. Average the order and its reverse. That singleton can only be used if earlier than the charged pair, so the factor is bounded by
$\max((1+l_0)^9,(1+l_0)^8(1+l_1/2))=H$ since $b-d<1$. Finally a charged pair has at most ten possible insertion neighbors. This proves (2) by a union bound. Boundary edges never need to be changed.

## Gain at the moving front

Put
$$
 Z=rb^2,\quad F=d/b+2br e^{-2br},\quad E=e^{br},\qquad
 g(r)=(1-2r)\left(\frac{1-Z}{E-Z}\right)^8
             \left(\frac{1-F}{E-F}\right)^2 .
$$
Then
$$
 G(r)\ge g(r) C_0.                                                     \tag{3}
$$
For a no-true-neighbor pivot a true pair leaves the terminals apart whenever its shorter arc $I$ contains no neighboring marks. The two short segments simply exchange which long segment they adjoin and carry no other links. We bound this avoidance probability in the pivotal subensemble.

For an adjacent edge conditional on not being true, the weight of having all times in a set $U$ is, up to a common normalization,
$$
 Z_*(U)=e^{b|U|}+D(1-|U|)-\frac{tb^2}{2}\int_{U^2}1_{\{\mathrm{dist}(x,y)\le r\}}\,dx\,dy.
$$
For a required first mark at $s$ in a prescribed subset (first in linear time), the corresponding density divided by $b$, with all other marks in the allowed region $U$ excluding earlier required positions, is
$$
 H_s(U)=e^{b|U|}-D/b-tb\,|U\cap\{\mathrm{dist}(x,s)\le r\}|.
$$
This follows by summing the $k$ possible labeled witness positions. For a boundary edge set $D=t=0$ in these formulas. For $U'=U\setminus I$ either weight increases from $U'$ to $U$ by at most $e^{b|U'|}(E-1)$. At $U'$ the weights are at least $e^{b|U'|}(1-Z)$ and $e^{b|U'|}(1-F)$ respectively. For the latter use $\min(x,2r)e^{-bx}\le 2r e^{-2br}$, as $2br<1$. Thus forcing avoidance costs factors at least $(1-Z)/(E-Z)$ on an ordinary edge and $(1-F)/(E-F)$ on a witness edge whose witness lies outside $I$.

For completeness, expose everything outside the two stars and $e$, conditioned on no neighboring true pair. Delete both stars temporarily. If the terminals are already connected there is no pivot. Otherwise a pivot means the sets of external components touched at $u$ and $v$ are disjoint and contain opposite terminals. For one orientation and one star with the opposite star fixed, each neighbor must hit only allowed components and some neighbor must hit the designated terminal. Partition by the first such neighbor in a fixed order and its first hitting mark. Earlier neighbors have their allowed sets reduced by that terminal. Applying the preceding ratios gives avoidance on that star at a cost of one witness and at most four ordinary factors compared to the pivot event with its witness outside $I$. Apply to both stars successively: each witness is selected from its own star and external components alone, so its outside restriction survives conditioning on the opposite star. Integrating over the uniform beginning of $I$ leaves at least $1-2r$ for the two fixed witnesses by a union bound. Sum both orientations to obtain (3).

## Choice of the switching rate

All functions here depend on $b$. Define
$$
 K(r)=10b^2 H g/M,\qquad
 t(r)=\bigg(1+\int_r^{1/2} K(u)\,du\bigg)^{-1},\qquad
 I_b=\frac{b^2}{e^b-1}\int_0^{1/2}\frac{t g}{M}\,dr .
$$
Choose $0\le\eta\le\min(.03,I_b)$ and set
$$
 D(r)=\frac{\eta}{I_b} b^2\int_r^{1/2}\frac{t g}{M}\,du .
$$
Then $D(0)=\eta(e^b-1)$, all law constraints hold and $p_0=p(1-\eta)$. In (1), $-D'M\le b^2 t g$ pays for the pivot term by (3). The remaining term is nonpositive by (2) since $t'=K t^2\ge 10 t H(-D')$. Thus the interpolation works on the entire finite graph.

## Certified numerical inequalities

Run `python check.py` with assertions enabled. The script certifies
$$
 \frac{50}{239}\le p_c<.3473,\qquad
 I_b>.0285\ \ (.230\le b\le .242),\qquad
 I_b>.029127\ \ (.242\le b\le .444).
$$
Here are details on the finite proof.

* For the lower percolation bound keep seven consecutive directions of a self-avoiding walk, identifying signed axis permutations by renaming axes in order of first use with first signs positive. Appending a direction is allowed if no suffix now returns to its starting point within the last eight steps. This includes every self-avoiding walk. Each representative has the same possible successor classes with multiplicity as any equivalent word. The nonnegative transition matrix $A$ counts all six trials with multiplicity. The script enumerates its 1832 classes, constructs $z=A^{30}\mathbf 1$, and checks $50Az<239z$ entrywise. Thus $z>0$ and walk counts grow at most as a constant times $(239/50)^n$. The union bound gives subcriticality for $p<50/239$.
* Map the three positive coordinate steps to the three directions $a,b,a-b$ of the triangular lattice. Every incident triangular edge has a unique lift at a given cubic vertex. Explore the triangular open cluster, assigning a lift on first discovery and testing each fresh edge by a fresh cubic bond at the assigned lift. Distinct projected edges use distinct independent bonds. An infinite cluster lifts to infinitely many connected sites. Thus use [Grimmett and Manolescu, Theorem 1.1(b)](https://arxiv.org/pdf/1105.5535) for the triangular threshold, the root of $3p-p^3=1$ in $(0,1)$, less than $.3473$.
* For each $b$-bin $[a,b']$ of width $1/2000$ and each $r$-bin $[u,v]$ of width $1/4000$, $g$ decreases in both arguments since $d/b$, $2br e^{-2br}$, $Z,E$ increase. $M$ increases as well. For an upper bound on $K$ use $10(b')^2$, the upper $g(a,u)$ with $d$ replaced by zero (increases $g$), and $H/M=(1+l_1/2)/(1+l_1)^2$ evaluated at the smaller $l_1=2ua$. Sum these upper rectangles backwards including the entire current bin, obtaining a lower bound on $t$ throughout the bin. Sum lower rectangles of $tg/M$ and multiply by $a^2/(e^a-1)$, since this last prefactor is increasing for $0<a<1$.
* The script uses integers scaled by $10^{12}$ with floor and ceiling divisions in the indicated directions. Grid products $br$ are exact on that scale. For the exponential up to argument $1/2$, the degree-13 Taylor sum with each term rounded down recursively loses less than two units per term and the omitted tail is below one unit. Adding 128 units gives a safe upper bound. No floating-point tests enter the certificate.

For $b<.230$ one already has $p<50/239$. The stipulated $p\le1.03 p_c$ implies $b<.444$. For $.230\le b\le.242$ choose $\eta=.0285$, giving $p_0<50/239$. For the rest choose $\eta=.029127>3/103$, giving $p_0<p_c$ strictly even at equality in the premise.

At zero cutoff a terminal connection contains a path of interior open edges from some neighbor of the origin to distance at least $R-1$ (take a simple path in the wired graph). Its probability is at most six times the infinite-lattice $p_0$ one-arm probability to radius $R-2$. This tends to zero uniformly in the finite graph. The loop event is bounded by the terminal connection at final cutoff, proving the result.
