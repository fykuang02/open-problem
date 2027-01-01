# PC-8769 · The logarithmic endpoint in planar curvature

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

[Physics Commons PC-8769](https://openrsi.foundation/openrsi-physics/commons/p/PC-008769/) asks for quadratic convexity under atomlessness. For the square lattice assume

$$
 \mathbb E \exp(b \tau / \log^{1/4}(e+\tau))<\infty\qquad(b>0).
 \tag{H}
$$

We extend the **conditional** argument in [#16136](https://github.com/OpenRSI-Foundation/physics-commons/issues/16136) ([fixed proof B](https://github.com/gitchw/physics-commons-contributions/blob/36500af718ea21f09dd051a42ef44103b9d05223/pc8769/proof.md), reviewed in [#16845](https://github.com/OpenRSI-Foundation/physics-commons/issues/16845)) from log exponents strictly below 1/4 to equality. With the same unchanged arguments of [Armstrong's planar manuscript A](https://raw.githubusercontent.com/scottnarmstrong/FPP-fluctuations/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/paper/planar/planar.tex), this gives

$$
 1-\mu((1-\lambda)z_1+\lambda z_2)\ge c_F\lambda(1-\lambda)\mu(z_1-z_2)^2
 \quad(\mu(z_i)=1,\ 0\le\lambda\le1).
$$

For example the survival function $\exp[-2t/\log^{1/4}(e+t)]$ satisfies (H) but none of the moments in B. We invoke strict convexity for atomless laws with a moment above one from [Armstrong and Bou-Rabee, strict convexity statements](https://raw.githubusercontent.com/nitromannitol/FPP-Geodesics/main/docs/LEAN-STATEMENTS.md). It is used qualitatively. We make no claim of a formal verification of this extension or independent proof of the unchanged response estimates. There are two new steps. One gives little-o in the rate estimate at the endpoint. The other gives a stronger directional test for selected paths than one can demand of all pairs of sites. In particular the first step by itself would leave a nonsummable angle error.

## 1. Small secants at the endpoint

Use B §§2–3 and write $L(r)=\log(e+r)$ and $P(r)=r/L(r)^{1/4}$. All four elementary inequalities B (2) hold with log exponent 1/4. The truncation, entropy estimates and doubling proof there require only that fixed log powers are absorbed by every positive power of distance. In particular, outside events of probability tending to zero, all pairs in a ball of radius $C n$ at distance $r$ have passage time within

$$
 C'\left(\sqrt{(r+1)L(n)}+L(n)^2\right)
$$

of the norm, by a polynomial union bound. We prove for the lower rate $I_v$ defined in B §3, uniformly in rational normalized directions in its charts,

$$
 \sup_{0\le x<y\le1/s}\frac{I_v(y)-I_v(x)}{y-x}
 =o((\log s)^{-1/4}). \tag{1}
$$

Take $n=s^4$ for integer $s$ and an ordinary geodesic to the lattice point nearest $nv$. Use the good event of B §3 (length at most $Cn$, at least $cn$ heavy edges, time at most $\mu(nv)+O(n^{3/5})$), intersected with the preceding pair bounds, of probability at least one half. Parametrize its interpolation on $[0,n]$ by **passage time**, scaled so the endpoint is at time $n$. The weights are positive almost surely. The maximum weight in the ball is $O(L(n)^2)$ on a further good event, and the probability can still be taken above one half. Each subinterval of parameter length $l\ge n^{1/20}$ has displacement of norm

$$
 l(\mu(v)+o(1)).
$$

Indeed subpaths minimize, endpoint rounding costs at most two edge weights, and the pair estimate first implies distance $O(l)$ by norm equivalence and then gives an $o(l)$ error. All errors here are deterministic and uniform on the good event.

Interpolate linearly at the finest dyadic partition with mesh at least $n^{1/20}$. The new curve has bounded velocity. Its uniform difference from the original is $O(n^{1/20})$ by the same pair estimate applied inside each mesh interval, using only the time upper bound there. Its velocity $W$ satisfies

$$
 n^{-1}\int_0^n |W-v|^2=o(1). \tag{2}
$$

Indeed the mean is $v+O(1/n)$ and its norm is uniformly $\mu(v)+o(1)$. Otherwise pass to a convergent subsequence of directions and weak limits of the bounded velocity distributions. Their mean is on the limiting norm sphere containing their support. Strict convexity forces a point mass by testing a supporting functional. There is no rate assumption on strict convexity.

Use the dyadic square estimate in B §3 on the curve after subtracting $tv$, which leaves chord errors unchanged. By (2), the sum of interval length times squared relative maximum chord error is $o(n)$. Explicitly the midpoint errors have this bound by orthogonal martingale differences of the velocity. For the maximum errors sum the deeper midpoint errors with weights $2^{-j}$ at depth $j$, then apply Cauchy–Schwarz with summable weights $2^{-j/2}$ as in B. This costs a constant. The same sum bound holds for consecutive-block velocity differences, restricted to levels with lengths $n^{1/10}\le l\le n^{1/5}$. Here is a justification that avoids dependence on dyadic alignment.

Decompose $W-\mathrm{mean}(W)$ into orthogonal dyadic differences. A difference constant on blocks of length $b$ contributes zero to block averages at length $l\ge2b$. For $l\le b$ its consecutive-average differences, squared and summed with weight $l$, cost at most $4l/b$ times its squared integral, since only boundaries of the $b$-blocks contribute. Take square roots and use convolution in the level index with the summable sequence $2^{-j/2}$. This proves the sum bound. At the tested endpoints the mesh interpolation is exact. Restoring the original path adds a negligible maximum-error term.

Thus at one of order $\log s$ levels both mean relative chord error and mean absolute difference of successive velocities are at most

$$
 \eta=\varepsilon_s(\log s)^{-1/2},\qquad \varepsilon_s\downarrow0
$$

where the deterministic envelope can decay as slowly as needed, say $\varepsilon_s\ge1/\log\log s$. Round endpoints on mesh $\eta l$. Encode the first step directly, then encode the **integer second differences**. Their total absolute coordinate sum is $O(n/l)$ by the velocity bound, rounding included. With the ceiling list of relative errors in units of $\eta$, the number of encodings is at most $\exp(Cn/l)$ by signed compositions, also absorbing the first step and level count. A chord tube with width equal to the encoded error plus four mesh units covers the path on each block. The total area including incident edges is at most $V=Cn\eta l$ since relative errors and velocities are bounded. For some fixed cover the good path exists with probability at least $\exp(-Cn/l)$.

On that cover independently replace a weight with the minimum of itself and a fresh copy with probability $\alpha=\eta^{-1/2}/l$. As in B §3, conditional on an old witnessing path, with probability at least half the saving is at least $cn\alpha$, which dominates $n^{3/5}$. The product likelihood ratio has second moment at most $\exp(V\alpha^2)$ because the minimum has density between zero and two relative to the old law. Cauchy–Schwarz gives an original-field lower probability $\exp(-Cn/l)$ at this saving after decreasing its constant. Concatenate translates by positive association and correct lattice rounding at bounded cost per copy in the limit as in B §3. This yields $I_v(c\alpha)\le C/l$. Since $c\alpha\ge2/s$, convexity and nonnegativity give the secant bound $C\sqrt\eta$, proving (1).

## 2. Contacts with an arbitrarily small coefficient

Keep B §4's contacts $E_x(h,c)$, their count $J(h)$ integrated over the lag $c$, and the strip conventions there. For every fixed $\epsilon>0$ we obtain

$$
 J(h)\le C_\epsilon e^{\epsilon P(h)}. \tag{3}
$$

In §4.1 of B replace $b_h$ by $d/L(h)^{1/4}$ with **fixed** arbitrarily small $d>0$. Keep $L_0=h^\xi$ with $0<4\xi<1/4$. Bound (1) at $s=\lfloor L_0^{1/4}\rfloor$ gives the required secant comparison for all sufficiently large $h$ at fixed $d$. The factors depending on geometry and the target crossing slack are fixed before $d$. The finite-size conversion uses $m=O((L_0/b_h)^3)=o(b_h h/L_0)$ as required. All tests through B (8) remain unchanged with log exponent 1/4. In particular coarse failure costs $C\exp(-c_1 P(r))$ and the bad chain costs $C\exp(-c_1R/L_0^4)$ at $R\asymp e^{b_h h}$. The first term of B (8) is at most $\exp(C_{14}dP(h))$ with a fixed multiplier, from the fixed polynomial marking and redraw costs. Choose a target $\epsilon$ small relative to $c_1$ and the fixed enlargements in B (8), then $d$ so $C_{14}d<\epsilon/2$. Substitution of $e^{\epsilon P}$ absorbs both errors since $L(R)^{1/4}/L_0^4\to\infty$. The fixed-strip polynomial bound and supremum argument of B prove (3). Larger targets follow. The integrated local shift cost B (10) now follows by the same dyadic sum with small fixed $\epsilon$.

Consequently B §5 applies up to the preliminary $C^{1,1/4}$ norm regularity, including the record estimates. In that section the additional log terms are absorbed by powers and the needed record variable $x=O(n^{1/3})$ remains $o(P(n))$.

## 3. A local test on subwalks

In the first direction argument of B §6 we cannot assume that the exponent gain between its (9) and (13) is positive. Use the following replacement for the ordinary strip, where the omitted face-parallel edges are important. At large radius $r$ put

$$
 \delta=L(r)^{-1/100},\qquad a=\lfloor\delta r\rfloor .
$$

If strip width is at least $100a$, impose the following local property in the clipped radius-$r$ square. For every ordered triple $u,w,v$ on a walk within three of the minimum between its endpoints, with all three vertices in the square and both successive distances at least $10a$,

$$
 \mu(w-u)+\mu(v-w)\le\mu(v-u)+C a. \tag{4}
$$

Failure of a sufficient local test has probability at most $C\exp(-cP(r))$. The walk may leave the square. We explain why a rare expensive edge cannot defeat the test.

First use the ordinary lower tests with error $a$ in an enlarged square, excluding cheap escapes as in B §4.2. This costs at most $C\exp(-c\delta^2 r)$ by B (2). Use sup-distance for geometric cutoffs.

For every site $z$ in the original square, require a connected barrier of cost $O(a)$ between sup-radii $a$ and $2a$ that meets every walk from the inner square to outside the outer square. Use the perimeter of a square of integer radius in this range, clipped at a strip face, omitting the portion along that face. If the square just touches or crosses a face the other three sides, clipped, still separate inside the strip since there are no parallel edges on that face. At most one face is involved. Distinct radii have disjoint edge sets. A fixed perimeter has mean cost $O(a)$, so by Markov at least half probability of cost below a fixed multiple. The probability all fail is exponentially small in $a$. Include all sites by a union bound.

For each pair of sites at distance greater than $6a$ require a connection of cost at most the norm of their difference plus $O(a)$ between their inner squares. The following construction has no specified single endpoint. Move both sites inward from faces if necessary by at most $a/3$ to get margin $a/4$. Take $\lceil L(r)\rceil$ parallel translates of their joining segment, spaced by $C_0 l$ in the perpendicular direction with $l=\lceil L(r)^{1/10}\rceil$. Their total shift is $o(a)$. On each, split into steps of lengths between $l$ and $2l$, rounding intermediate and terminal points to lattice sites. Join each rounded pair by a minimum within a ball of radius $C_2 l$ of its start. Choose $C_2$ large then $C_0>4C_2+10$. All balls fit the strip and a fixed enlargement of the square, with disjoint inputs for different translates.

For one step denote this cost by $Y$. Its mean is at most the norm plus $C\sqrt{lL(l)}$. Indeed the global geodesic fits except with probability $C\exp(-cP(l))$ by the cheap long path and prescribed upper tests in B §2. On failure use the second moment of the coordinate connection and Cauchy–Schwarz. Thus the total mean on one translate is at most the target norm plus $O(a)$, since rounding costs $O(r/l)$ and $\sqrt{L(l)/l}=o(\delta)$.

For clarity, cap all weights in these balls at $r^2$ and denote capped step costs by $Y'$. At $\theta=c_3/L(r)^{1/4}$ with small fixed $c_3$,

$$
 \mathbb E[(Y')^2e^{\theta Y'}]\le C l^2.
$$

Use the prescribed path of $O(l)$ distinct capped edges, expanding the square and using B §2's one-edge moment bounds with $\theta l=O(1)$. Consequently the centered log moment is at most $C\theta^2 l^2$. Within each of a fixed number of residue classes of step indices the variables are independent by the ball radii. Applying exponential Markov in each class for an excess of a fixed fraction of $a$ gives total failure probability $C e^{-c\theta a}$ for a single translate, since $\theta l=o(\delta)$. Cap failure within the translate is smaller by (H) and a polynomial union bound. Independence over the translates and a union bound over site pairs prove the claimed probability, with room to spare.

To prove (4), trim the walk from $u$ towards $w$ and from $v$ backwards towards $w$ to their first barrier hits. Both hits occur before reaching $w$. For distant endpoints the new connection also meets both barriers, so one can join the trimmed endpoints by paying for the two barriers and the connection. If $|u-v|_\infty\le6a$, use instead a single barrier about $u$ at radius between $7a$ and $8a$, which both pieces must hit since $w$ is at least $10a$ from $u$. Include these extra perimeters in the tests by the same estimate. In either case the retained segment is within three of optimal. Apply the lower tests to its two parts and absorb endpoint movements into $O(a)$. This proves (4). If one successive displacement is shorter than $10a$, the same conclusion follows by the triangle inequality. Thus the statement is sufficient even for a nested pair with close far endpoints.

## 4. Interface with the remainder of B

Use the notation of B §6 and A's sections on direction and saving. Combine three local requirements at each dyadic radius.

* Keep the coarse tests. Also keep the ordinary all-pairs tests with tolerance $\delta'_r\downarrow0$ sufficiently slowly. These are needed for the **fixed-scale switch** compactness argument. They are unnecessary in the dyadic angle sum.
* Use (4) for the angle sum whenever $n\ge100a$. Up to any fixed multiple of the strip width $n$ this holds at all large radii.

Here are details for the first bullet. Write $\log(1+J(Cr))=o(P(r))$ from (3) for each fixed enlargement. Choose $\delta'_r\ge\delta$ decreasing to zero so slowly that the fourth power dominates these ratios by a diverging factor, and $\delta'_r\ge1/\log\log(e^e+r)$. For example take decreasing tail envelopes of eighth roots of the ratios, using a diagonal construction over positive integer enlargements and monotonicity of $J$. Use the uniform contact upper bound (supremum over strips and offers at the fixed geometric constants), which has (3). The ordinary failure bound B (13) is $C\exp(-c(\delta'_r)^4 P(r))$. The replacement inequality B (6) at the largest failure, or at the fixed multiple of the initial scale used in B §6, thus absorbs the contact count and all polynomials. The resulting bounds B (14) and (15) hold with right side $C\exp(-c\sqrt l)$. This also follows for sums of prescribed weights by the dyadic split there. In particular these errors multiplied by $m$ tend to zero at scale $m/100$, and tend to zero at $\sqrt S$ for the fixed switch scale $S\to\infty$.

For the first pass take $m=\lceil\log n/(\log\log n)^4\rceil$ as in A. Above $r_0=\log n(\log\log n)^{10}$ the ordinary overwhelming tests of B §6 are unchanged. Below this scale the only need for a *summable over this range* error is in comparing support vectors at successive radii. A's inequality labelled s:angle is precisely (4) for the three visits, in either order of their two far endpoints or on opposite sides. A route within three of the priced optimum has the same allowance on any subwalk, by replacement. A's s:dual therefore bounds the total angle error on the intervening dyadic range by

$$
 C(1+\log\log\log n)(\log\log n)^{-1/500}=o(1).
$$

The switch detour at fixed $S$ uses convergence of all scaled distances on bounded sets as $S\to\infty$ and the lower cost test for remote exits, supplied by $\delta'_r$. The ray exclusion there uses the just established orientation for distances at least $m/4$. No sum of $\delta'_r$ over those dyadic radii is used.

With these changes we invoke the first width contraction and angular improvement in B §6 item 3 and the corresponding steps of A. The resulting rate estimate has arbitrary fixed logarithmic power. Thus the **second pass** uses B's original contact proof with exponent 200, and its original angle summation with $(200-1/4)/10>5$. All remaining uses in B §§7–8 require only stretched exponential upper errors, the unaltered lower bounds and the stated unchanged multiscale arguments of A. In particular the conditional step from B (16) to (17) involving the response estimate is still required. We claim no change to those proofs. This isolates the log endpoint modification and the limitations of the conclusion.

## Checks and scope

Run `python -I -B check.py` for deterministic checks of the consecutive-difference bound and the clipped perimeter at a strip face. The asymptotics, previous manuscript inputs and [ADH Question 11](https://arxiv.org/pdf/1511.03262) require mathematical review. General heavy tails and higher dimensions remain untreated.
