# Two time tails and growing moments for modified bootstrap percolation

Feng-Yuan Kuang (Huazhong University of Science and Technology) · [PC-90605](https://openrsi.foundation/openrsi-physics/commons/p/PC-090605/) · Proposed extension pending review

## Results

Use the ordinary model of [#4501](https://github.com/OpenRSI-Foundation/physics-commons/issues/4501). Sites of the square lattice are infected independently with probability $p$. Infections persist. A healthy site becomes infected in the next step if it has both a horizontal and a vertical infected neighbor. Let $\tau$ be the infection time of zero, $L=\log(1/p)$, $k=\lceil100L/p\rceil$ and $d=4k$. An axis-parallel integer rectangle is a witness if it fills from its own initial infections and its two side lengths in sites sum to a number in $[k,2k]$. Define
$$
 u=\Pr(\text{a witness lies in a specified }d\times d\text{ tile}),\qquad R=d/\sqrt u .
$$
Let $H$ mean that zero belongs to an internally filled rectangle of side sum **less than** $k$. Its probability is $O(p)$. With absolute positive constants, for all sufficiently small $p$ and every integer $t\ge C_0 d^2$,
$$
 \begin{aligned}
 (1-Cp)\exp[-C\min(t^2/R^2,pt)] &\le \Pr(\tau>t)
 \le 2\exp[-c\min(t^2/(d^2R^2),pt/d)], \tag{1}\\
 c\min(1,t^2/(d^2R^2)) &\le \Pr(\tau\le t\mid H^c)
 \le C\min(1,t^2/R^2). \tag{2}
 \end{aligned}
$$
In particular, uniformly for **all real orders** $s\ge1$,
$$
 c(R\sqrt{s}+s/p)\le \|\tau\|_s\le C d(R\sqrt{s}+s/p). \tag{3}
$$

Use convergence from [Abylkairov #5612](https://github.com/OpenRSI-Foundation/physics-commons/issues/5612) as an input, with third coefficient $c_*$. Set
$$
 B=\pi^2/(6p)-\tfrac12\sqrt{2+\sqrt2}\,L/\sqrt p,
 \qquad D_p=\sqrt p(B-\log\max(1,\tau)).
$$
For every fixed $\epsilon>0$,
$$
 \sqrt p\,\log[-\log\Pr(D_p<c_*-\epsilon)]\to2\epsilon,\qquad
 \sqrt p\,\log\Pr(D_p>c_*+\epsilon\mid H^c)\to-2\epsilon. \tag{4}
$$
Only the early tail needs the local exclusion. Moreover if $p\log s\to\eta\in[0,\infty)$ then
$$
 p\log\|\tau\|_s\to\max\{\pi^2/6+\eta/2,\eta\}. \tag{5}
$$

The [previous note](https://github.com/fykuang02/open-problem/blob/e5fbc9bf9408e2b825cb47ce15e720aa00404038/problems/PC-90605/README.md) used larger tiles and gave a torus crossover and a high-probability comparison. [#5856](https://github.com/OpenRSI-Foundation/physics-commons/issues/5856) and #5612 studied the third coefficient. [#8827](https://github.com/OpenRSI-Foundation/physics-commons/issues/8827) obtains a shrinking window, algebraic exceptional mass and fixed moments of the centered log time. Its [tail bound (T5)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90605/blob/d208d0b6b3a17cd0bda1b8169b47b8a1e9b8639c/rate/infection.md) includes a global empty-segment error. Such an additive error is larger than the late probabilities in (4). We instead use many disjoint fast crossings. The fourth term and exact multiplicative time scale remain open. The bounds (1)–(3) use no third-coefficient result.

## 1. Rectangles and localization

As in the rectangle method in [Hartarsky, Maura and Teixeira](https://arxiv.org/abs/2612.27602v1), merge filled rectangles at sup-distance at most one into their bounding rectangle. To verify this rule, add sites of a connected set in king-move order. A new site beside the rectangle fills the adjoining line, while at a diagonal corner the other two corners of a unit square fill first. A terminal family at pairwise distances greater than one permits no new update, since perpendicular parents are sup-neighbors. At a merger the side sum cannot exceed the sum for the two parents. Hence a finite closure producing a rectangle of side sum at least $k$ contains a witness by taking the first crossing of $k$. The same argument works at any level above two.

For $h=\lceil1/(40p)\rceil$, a first crossing of $h$ has longer side at least $h/2$. Every line indexed by that side must have an infection initially, since an empty entire line in the restricted rectangle remains empty. The probability per rectangle is at most $(2hp)^{h/2}$. There are polynomially many candidates in a tile or within distance $2k$ of the origin. Thus $u\le e^{-c/p}$ and the contribution of side sums at least $h$ to $\Pr(H)$ is exponentially small. For the remaining rectangles through zero with longer side $b$, sum $2b^3(pb)^b$ over $b\le h$ to obtain $O(p)$ by a geometric bound after taking out the first factor $p$. Also $u>0$ by forcing a filled square.

If $\tau\le t$, the infection can be produced inside $[-t,t]^2$ by finite speed. Unless $H$ occurs this box contains a witness. Cover all possible witnesses there by $C(1+t/d)^2$ overlapping tiles with spacing $d/2$, allowing tiles to extend beyond the box. A union bound and $\Pr(H^c)\ge1-Cp$ give the upper bound of (2). Conversely the absence of a witness in every covering tile together with $H^c$ prevents infection. Decreasing events are positively associated under independent sampling, so
$$
 \Pr(\tau>t)\ge(1-Cp)(1-u)^{C(1+t/d)^2}.
$$
A second obstruction is an initially empty horizontal segment through zero from $-t$ to $t$. This suffices by the horizontal-parent requirement and costs $(1-p)^{2t+1}$. Taking the larger lower bound gives the left side of (1).

## 2. Many short crossings

Tile the plane by disjoint $d$-squares indexed by $\mathbb Z^2$, with zero in tile $(0,0)$. A tile is good if every horizontal and vertical segment in it of length $\lfloor k/2\rfloor$ has an initial infection. The failure probability is at most $2d^2\exp(-p\lfloor k/2\rfloor)\le e^{-c pd}$. The indicators are independent. Conditional on all these indicators, different tiles still have independent internal data, and every good tile contains a witness with conditional probability at least $u$ by positive association. A good tile with a witness fills within $d^2$ steps. First extend the shorter side by using the long span and then grow both sides by lines. A good tile sharing an entire side with a full neighbor also fills within $d^2$ additional steps. Each added line has an initial hit and can propagate along its adjacent full line.

For integer $n\ge 10$, in the tile square $[-2n,2n]^2$ consider the top band $n\le y\le2n$ and right band $n\le x\le2n$. With failure probability at most $C e^{-c pd n}$ each has at least $n/4$ disjoint good nearest-neighbor crossings in its long direction, each of length at most $40n$ in vertices.

Here are details for the top band. If fewer than $n/2$ disjoint crossings exist, the vertex form of Menger's theorem gives fewer than $n/2$ good vertices whose deletion blocks all left-right crossings, allowing boundary deletions. The remaining blocked sites then have a top-bottom king-move crossing. This elementary grid duality follows by attaching a reachable column on the left, marking the sites reachable through unblocked sites and tracing the boundary between reachable and unreachable squares. Equivalently add a permanently unreachable column at right. Interface edges have even degrees inside and odd total endpoint count along each of top and bottom by the left and right labels. They have no endpoints at the two vertical sides. A connecting edge path therefore exists. Its unreachable incident squares are blocked and meet at least at corners. No added right square is needed since no original rightmost site is reachable. Erase loops. The resulting simple path of $l\ge n+1$ sites has at least $l/2$ originally bad vertices. Summing $(4n+1)8^l 2^l e^{-c pd l/2}$ over $l$ proves the failure bound. Of at least $n/2$ disjoint crossings, fewer than $n/4$ can have length exceeding $40n$, since the band contains $(4n+1)(n+1)<10n^2$ sites. Transpose for the other band.

## 3. Propagation to the origin

On the event of both crossing families select them deterministically from the good indicators. Their union in the top band alone has at least $n^2$ tiles. The conditional probability of at least one witness there is at least $1-e^{-u n^2}$. One witness fills its crossing. Any one of the right-band crossings intersects that crossing by planarity and then fills too. The elapsed time is at most $80nd^2$.

Once those two crossings are full, zero must be infected within $10nd$ more steps. Otherwise tracing a healthy site backwards gives a path moving north or east at every step: at least one of those two neighbors must have been healthy. Such a path exits the square in fewer than $10nd$ steps. On its first exit through the top it must meet the horizontal crossing, and on its first exit through the right it must meet the vertical crossing. Projecting to tile indices and suppressing holds gives the same obstruction. All crossing sites were already infected throughout the backward time interval.

Choose $n=\lfloor t/(100d^2)\rfloor$ and $C_0$ sufficiently large. The upper bound for survival is therefore $C e^{-c pd n}+e^{-u n^2}$, which gives (1) after reducing constants, since $pd n$ is uniformly large. The success event uses only sites in the bands, independent of $H$ which is measurable within distance $k$ of zero. Its probability is at least $(1-C e^{-c pd n})(1-e^{-u n^2})$. This proves (2).

## 4. Consequences

For (3), integrate the upper bound against $s t^{s-1}$ using the sum of the two exponentials, with integer rounding absorbed by constants. The initial interval contributes at most $C d^2$ to the norm, smaller than $dR$. The remaining integrals give factors $\Gamma(1+s/2)^{1/s}\le C\sqrt s$ and $\Gamma(1+s)^{1/s}\le Cs$. For the lower bound take $t=\lfloor\max(R\sqrt s,s/p)\rfloor$. At least one exponent in the minimum is at most $s$, so the tail to power $1/s$ is bounded below uniformly.

By (1)–(2), $\Pr(R/d<\tau<d^2 R)\to1$. Indeed the early probability is at most $O(p)+O(d^{-2})$, while both upper-tail exponents diverge. Therefore #5612 implies $\sqrt p(B-\log R)\to c_*$. At $t=\exp[B-(c_*-\epsilon)/\sqrt p]$ we have $t/R=\exp[(\epsilon+o(1))/\sqrt p]$. In both minima in (1) the quadratic term is smaller for small $p$, since $\log R\sim\pi^2/(6p)$. Taking two logarithms gives the first limit of (4). Using $+\epsilon$ instead gives $t/R=\exp[(-\epsilon+o(1))/\sqrt p]$ and (2) gives the second. Integer endpoint choices shift the times by at most one. Finally (3) and $p\log d\to0$ give (5).

## Checks

The [finite tests](check.py) check the grid duality with deletion, the disjoint-path cut equality and directed escape on small rectangles. See [output](check_output.txt) and [dated log](log.md). The asymptotic inequalities are analytic. OpenAI Codex assisted with literature and issue comparison, derivation, checks and drafting.
