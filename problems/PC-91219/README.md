# Convergent strong-field expansions and the escaping mixed-window boundary for a pulled polymer

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91219](https://openrsi.foundation/openrsi-physics/commons/p/PC-091219/) · Partial result for review

## Result

Use the square half-plane and the strict free-energy criterion in the question. Let $\mu$ be the connective constant, $c=\log\mu$, $d=1-2t$, $Y=\mu^{(1-t)/d}$, and $a_c$ the adsorption threshold. As $t\uparrow1/2$ the unbounded mixed interval is $(a_*(t),\infty)$, where

$$
 a_*(t)=Y+2-\frac2d+
 \frac1Y\left(\frac{4+2t}{d}-\frac2{d^2}-3\right)
 +O(d^{-3}Y^{-2}).
$$

For every $\eta>0$ and all sufficiently small $d>0$, the only other possible members of the mixed set are in $(a_c,a_c+\eta)$. The result leaves the existence of those members open. The large force and large adsorption expansions used below are convergent near inverse weight zero.

## Two cut decompositions

Write $P(g)$ for the end-pulled pressure and $\kappa(a)$ for the pressure at zero force. Normalize each length-$n$ weight by $e^{gn}$ or $a^n$ respectively, put $z=e^{-g}$ or $z=a^{-1}$, and mark length by $w$. The normalized weights are $z^D$, with
$$
 D=n-H_n\quad\text{or}\quad D=n-V .
$$
These costs add under concatenation of the pieces used below. We call an edge a cut when it is the only edge crossing a half-integer line of the following type.

* For pulling, use horizontal lines. A cut has to point north since the walk begins at height zero and stays in the half-plane.
* For adsorption, use vertical lines and additionally require that the unique crossing be an edge lying on the wall. All cuts have the same direction. Indeed the starting and ending columns are on opposite sides of every such line, so one reflection makes all cuts eastward.

In either case cuts occur in spatial order. Between consecutive cuts the walk stays in the slab from the arrival coordinate of the first through the departure coordinate of the second. In the pulled case, translating to the origin leaves a half-plane walk ending at its maximal height. In the adsorbed case it leaves a half-plane walk from wall to wall, staying between its initial and final columns in increasing endpoint order. Each middle piece has no cuts of its own, since crossings of its internal lines cannot occur outside the slab. Conversely every sequence of such pieces joined by the directed cuts gives a self-avoiding walk since the slabs have disjoint vertex sets. No assumption about monotone motion inside a slab is made. The prelude before the first cut and tail after the last also have no cuts, since their internal lines cannot be crossed by other pieces. For counting upper bounds the pulled tail can be translated to its local minimum height at arrival, and the adsorbed terminal pieces have the cut endpoint on the wall.

**Uniform control of pieces.** In a cut-free pulled piece with $U$ up steps, $B$ down steps and $H$ horizontal steps, $U\le2B$. Across each line the two crossing counts differ by at most one, and a single up crossing without a down crossing would be a cut. Thus $n\le3B+H\le2D$. In a cut-free adsorbed piece each horizontal wall step has an off-wall horizontal counterpart crossing its vertical line. Distinct wall steps use distinct lines by avoidance. Each downward step to the wall can be charged to a different upward step starting there since the pieces start on the wall. Both sets of charged steps end off the wall and are disjoint. Hence $V\le D$ and $n\le2D$. These estimates also apply to walks with no cuts at all.

Let $M(w,z)$ sum the middle-piece weights $w^n z^D$ in the relevant geometry, including the empty piece. All the cut-free series converge absolutely and locally uniformly for small $|z|$ and $|w|<2$ by the bound $4^n$ and $D\ge n/2$. The positive length radius near $w=1$ is determined by
$$
 w M(w,z)=1 .
$$
Indeed the generating function for walks with at least one cut is bounded coefficientwise by the finite end-piece factors times $2w\sum_{j\ge0}(w M)^j$. Taking empty end pieces gives a lower bound $w\sum_{j\ge0}(w M)^j$. The geometric expression has the indicated positive singularity for small positive $z$ by monotonicity. The cut-free contribution is analytic there. The implicit function theorem at $w=1,z=0$ gives the analytic root, since $M(w,0)=1$. The normalized pressure equals minus its logarithm, by the known existence of both pure pressures. This argument only uses radii and positivity, without a regularity assumption on any mixed pressure.

## Low defects

For pulling, no cut-free piece with $D\le2$ can have a down step. Such a piece would have no horizontal step and necessarily retrace an edge. The nonempty possibilities are straight horizontal runs of either sign, giving
$$
 M_{\rm pull}=1+2wz+2w^2 z^2+O(z^3).
$$
For adsorption, there is no nonempty middle piece at $D=1$. At $D=2$ the only excursion is up, right, down. In detail, leaving the wall needs at least two off-wall arrivals for a return without retracing. Additional horizontal wall steps would have to cross the excursion's sole internal line, whose two wall endpoints are already used by the excursion. A westward excursion alone violates the endpoint convention. Thus
$$
 M_{\rm wall}=1+w^3 z^2+O(z^3).
$$
Substituting $w=e^{-p}$ into $e^p=M(e^{-p},z)$ yields
$$
 P(g)=g+2e^{-g}-4e^{-2g}+O(e^{-3g}),\qquad
 \kappa(a)=\log a+a^{-2}+O(a^{-3}).
$$
All higher orders can be found from finite enumeration through length twice the requested order.

## The moving boundary

Apply the criterion of [#10914](https://github.com/OpenRSI-Foundation/physics-commons/issues/10914). Only supercritical wall weights can be mixed, and at $\kappa(a)=P(g)>c$ the test is $T(g)=(P(g)-c)/(P(2g)-c)>t$. By sub-ballisticity, $P'_+(0)=0$. Indeed for each fixed positive speed the unrestricted count above that speed has an exponential penalty relative to the total. A sufficiently small tilt cannot compensate, and the remaining walks cost at most tilt times speed in pressure. Let the speed decrease to zero. Since $P(g)>c$ for $g>0$ and $P$ is convex, equality in the midpoint inequality on $[0,2g]$ is impossible. Hence $T(g)<1/2$ at every finite positive $g$. Compact subintervals of positive force are therefore excluded as $t\uparrow1/2$.

For large $g$, $T$ increases to $1/2$ by the differentiable expansion above (the numerator of its derivative is $c+O(g e^{-g})$). Consequently there is one high-field crossing $g_*$ and strict membership just above it and thereafter. The continuous strictly increasing supercritical calibration and compact exclusion give the assertion about all other members.

Finally the crossing equation reads
$$
 d(g_*-\log Y)+2e^{-g_*}-(4+2t)e^{-2g_*}+O(e^{-3g_*})=0.
$$
Bracketing first by $\log Y\pm1$ gives $g_*-\log Y=O(1/(dY))$. The derivative of the left side is $d+O(Y^{-1})$ there. Substitution and the mean value theorem give
$$
 g_*=\log Y-\frac2{dY}+
 \left(\frac{4+2t}{d}-\frac4{d^2}\right)Y^{-2}
 +O(d^{-3}Y^{-3}).
$$
For $X=e^{g_*}$ one has $e^{P(g_*)}=X+2-2/X+O(X^{-2})$ and $e^{\kappa(a_*)}=a_*+1/a_*+O(a_*^{-2})$. Equating these gives $a_*=X+2-3/X+O(X^{-2})$, proving the formula. The term $-1/X$ in this conversion comes from wall excursions.

## Attribution and checks

[Zhang and Cui, #10914](https://github.com/OpenRSI-Foundation/physics-commons/issues/10914) reduce the question to an end-pressure ratio. [#11616](https://github.com/OpenRSI-Foundation/physics-commons/issues/11616) proves tail monotonicity and estimates the onset at t=7/16. [#13045](https://github.com/OpenRSI-Foundation/physics-commons/issues/13045) relates connectivity to diameter. I give a moving-t expansion in the wall variable, including the return-excursion correction.

See [Bradly et al.](https://arxiv.org/abs/1905.02489) for interior pulling, [adsorption and end pulling](https://arxiv.org/abs/1602.01310), [Duminil-Copin and Hammond](https://arxiv.org/abs/1205.0401) for sub-ballisticity, and the [pressure criterion](https://github.com/DelicateNorman/polymer-mixed-window/blob/ffe7497f8349e42fae37213cae1b4dc7e219f213/proof.md).

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The check enumerates short self-avoiding blocks exactly and tests the expansion algebra. No estimate of μ beyond its definition is required.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
