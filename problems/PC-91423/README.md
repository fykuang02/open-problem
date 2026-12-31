# A full-slope ramp raises the three-stop crystal bound to 1.19825

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91423](https://openrsi.foundation/openrsi-physics/commons/p/PC-091423/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

For [#14089](https://github.com/OpenRSI-Foundation/physics-commons/issues/14089) I obtain $C_*\ge 1.19825$, retaining the geometric inputs of [#15593, Sections 1–3](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91423/submission/proof.md). This is a refinement of its 1.198 bound and of the earlier strict improvement [#14871](https://github.com/OpenRSI-Foundation/physics-commons/issues/14871). It leaves a gap to the upper construction. The new point is to retain the mixed product of the two shifts in the drift estimate, allowing the maximal ramp slope and a lower cap.

### Rechecking the budget in the prior argument

Suppose a subsequential limiting hop count per particle is at most 1.19825 along asymptotically optimal barriers. With the cited energy upper construction and the axial displacement constraint, the transverse budget $M$ is at most .19825. Thus at any stop the signed transverse measure $\mu$ relative to the original cube, scaled by $n^2$, has $|\mu(f)|\le B=.099125$ for coordinatewise unit Lipschitz tests on the clipped unit square. This uses both endpoints.

Set $a=1/\sqrt2$, $b=1-a$. I invoke the rectangle estimates (3)–(6) of #15593. Here are all changes involving its previous budget .099.

* The face-label exclusions at halfway still apply since $c_-=a(1/4-b^2/2)$ and $2c_- - a(a/2-a^2/4)$ both exceed $B$. The tent baseline $F=1.5-2a-.00285$ gives total shift at most $(B-F)/(.654\cdot .119)<.21$. The same-end test is bounded below by $F+.059(.941)((1-.000001)/.762-1)-.118(.0035+2\cdot.000935)>B$. Thus the orientation persists on the band as before.
* At halfway $H$ write $T_H$ for the sum of the four shifts. The tent lower bound excludes $T_H\ge .10$ by $1.5-2a+a(.10)(b-.10)>B$ up to $b/2$, and $1.5-2a+ab^2/4>B$ above that, using each shift at most $b/2$. With $d=b+.05$ the concave right side of (7),
$$
 b/3+d^2 t-(a+d/2)t^2-2((.05+t/2)^3+.05^3)/3,
$$
exceeds $B$ at $.017$ and $.10$. Hence $T_H<.017$. Use (8) with $\phi=|y-z|+A_b(y,z)+A_b(1-y,1-z)$, $A_l=2(l-\max(y,z))_+$, to get
$$
 -\mu_H(\phi)\ge b/3+[b^2-(a+b/2).017]T_H .
$$

### Two-coordinate payment for drift

Use the two legs from the endpoints to $H$ through the stops $E$ at .47 and .53 exited fraction respectively, reflecting both transverse coordinates on the second leg. Denote the low rectangle shifts by $t_1,t_2$, their sum by $T$, the high shifts' sum by $U$, and the high side-length sum by $S$. The prior geometry gives $T+U<.21$, widths in $[.654,.762]$, and $S\le2\sqrt{.47}+.00128$ on the first leg, with at most .0035 added on the other.

Choose $c=.762$, $h=.10$, $z_0=1.31$, $v=z_0T$, and
$$
 G=2\sum_{u=y,z}\min(h,(u-c)_+),\qquad
 \Delta=A_{b+v}-A_b,\qquad K=h[2(1-c)-h]=.0376.
$$
Use $\phi+\Delta$ from the endpoint to $E$ and $\phi-G$ from $E$ to $H$, with the sign charging the earlier minus later measure. These are admissible since $b+v<a$ and each coordinate derivative of $\phi$ above $c$ is $+1$ almost everywhere. The leg costs at least
$$
 -\mu_H(\phi)+\mu_H(G)-\mu_E(G+\Delta).
$$
Since $4h+2v<1$, the rectangle upper estimate on $\mu_E(G+\Delta)$ costs at most .000010 for outliers as in #15593. Against the full square $I$, the low rectangle loses at least
$2v[(b+v/2)T-t_1t_2]$ in $\Delta$ by integrating nested squares, since each shift is below $b$ and $b+v<.654$. Its ramp gain is at most $c(t_1^2+t_2^2)$ by triangular areas.

The high rectangle adds at most $2(v+U/2)^3/3$ in $\Delta$ since $S\le 2a$ and the product of the intersecting side lengths is bounded by their squared mean when both are positive. Its ramp contribution is at most $KS-.654(.10+.064)U$. Indeed each shift is at most .173, the upper strip loses a ramp height before doubling of .10 throughout its top half and at least .064 on the rest, and the replacement lies below $c$. This absorbs the cubic increment in $U$, since $(v+U/2)^2\le(1.31\cdot .21)^2<.654(.164)$.

The remaining loss minus both gains is bounded below by
$$
 (2z_0 b-c)T^2+(z_0^2-2z_0^3/3)T^3
            +2(c-v)t_1t_2\ge0.
$$
All three coefficients are nonnegative. Keeping the same product in the square integral and ramp cost avoids estimating these terms independently. Thus $\mu_E(G+\Delta)\le KS-I(G)+.000010$.

At halfway the high square gives at least $2aK-2haU_H$ in $G$, where $U_H$ denotes that square's shift sum. The two legs use opposite high squares. Adding the two estimates and applying $b^2-(a+b/2).017>ha$ absorbs the total halfway loss. It follows that
$$
 M\ge 2b/3+.0376[4(a-\sqrt{.47})-2(.00128)-.0035]-.000020
 >.198254>.19825.
$$
This contradiction only certifies the budget tested. All inequalities concern subsequential limits as in the cited proof.
