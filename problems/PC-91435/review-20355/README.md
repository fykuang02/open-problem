# Palindromic collision periods give vanishing piston corrections

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91435](https://openrsi.foundation/openrsi-physics/commons/p/PC-091435/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, source comparison, drafting and checks. Partial result for independent review.

Use the setup of Xinglang Zhang and Zhiqing Cui [#14165](https://github.com/OpenRSI-Foundation/physics-commons/issues/14165). Denis Titov [#15422](https://github.com/OpenRSI-Foundation/physics-commons/issues/15422) proves convergence for primitive pairwise coprime triples and an additional family. His §4 exhibits $(12,20,49)$ with a bounded fast projection. We prove for this example
$$
                          E(\epsilon)=O(\epsilon).
$$
The argument uses [Zhang and Cui §2](https://github.com/DelicateNorman/heavy-piston-counts/blob/f9e5310a590b849829e0fab76c41a3aa5c0b8ea9/proof.md) and [Titov §1](https://github.com/DTitovAI/physics-commons-research/blob/68a374f60cd084fd0a87ba081b9aeee252e05fa5/pc-91435/proof.md). For background on the single-track geometry see [Aretxabaleta et al.](https://arxiv.org/abs/1712.06698).

## Test

Let $D=|a|$, $d=a/D$. Assume only tracks 1 and 2 have common odd hits on the schedule $a_i u$ in $0<u<2$. Set $n=(a_2,-a_1,0)$. Compute Titov's first variations $W,V$ starting at zero, with $W'=V$ between scheduled hits. A hit by $j$ adds $-a_j S(a_i u)$ to each $V_i$ for $i\ne j$, with $S(x)=x-2\lfloor(x+1)/2\rfloor$. At a double hit require $n\cdot W\ne0$ and take track 1 first for positive sign, track 2 first otherwise. Use $S=+1$ for a partner still waiting and $-1$ for one already hit. Record **only these piston labels**. If their word is a palindrome and $n\cdot W(2)=0$, then $E=O(\epsilon)$.

For $(12,20,49)$ the four projections are $-106,-116,116,106$. The word is palindromic and $W(2)=(8,40/3,-82/3)$.

## Rotation through one word

Write $z$ for the unit piston axis. Use signed spherical coordinates $(w,h)$ with $w_i=\epsilon hS(X_i)$ so wall passages require no change. Before any piston hit the direction is $q(\theta)=z\cos\theta+d\sin\theta$ with bead vectors embedded horizontally. A hit by $j$ multiplies the current great-circle formula by the rotation $R_j$ sending $z$ towards $-e_j$ by $2\arctan\epsilon$. Indeed reflect in $w_j=\epsilon h$ and change the sign of that coordinate, giving precisely this rotation on position and tangent. Thus scheduled words can be tested by applying their prefix products to $q$ and checking $w_j/(\epsilon h)=1$.

For the palindrome let $P$ be the full product. Its analytic logarithm near identity is odd in $\epsilon$ by reversal. Conjugation by the reflection changing the sign of $z$ also takes it to its negative. Hence it couples only $z$ to one horizontal direction, and the first-order sum of the generators gives
$$
 Pz=z\cos\Phi-b\sin\Phi,\qquad
 \Phi=2D\epsilon+O(\epsilon^3),\qquad b=d+O(\epsilon^2)
$$
with $b$ an even analytic unit vector and $P$ fixing the orthogonal complement of this plane.

In the first period put $s=\theta/(D\epsilon)$. Titov's fast time is $u=s+O(\epsilon^2)$, by $h=1+O(\epsilon^2)$. The first variation $X=au+\tau W(u)+o(\tau)$, $\tau=2\epsilon^2/(1+\epsilon^2)$, holds uniformly on this bounded interval by integrating the finite list of slope changes. In resolving a double hit one may continue the incoming prefix to either candidate time. The velocities differ from $a$ by $O(\tau)$ in fast time, and the shift of each hit from schedule is $O(\tau)$, so ignoring the first jump until the second changes positions by only $O(\tau^2)$. The projection at either candidate thus has leading term $\tau n\cdot W$, proving the indicated first-period order. These calculations also hold on a small extension past the period, where there is no piston hit.

At $\theta=\Phi$ we therefore have $n\cdot X=o(\epsilon^2)$. Since each track has completed $a_i$ piston hits, $X=2a+w/(\epsilon h)$. Directly
$$
 n\cdot Pq(\Phi)=(n\cdot b)\sin\Phi[-\cos\Phi+(b\cdot d)(\cos\Phi-1)] .
$$
The bracket tends to $-1$. It follows that $n\cdot b=o(\epsilon^2)$, hence **$O(\epsilon^4)$** by even analyticity.

## Uniform repetition

For every integer $m\ge0$ and $0\le\delta\le\Phi$ compare $P^m q(m\Phi+\delta)$ with $q(\delta)$. The horizontal difference is $O(\epsilon^2)$, its $n$ projection $O(\epsilon^4)$, and the vertical difference $O(\epsilon^4)$. Indeed replace $d$ by $b$ in both expressions, which then agree exactly. The error uses $d-b$, whose component along $b$ is $O(\epsilon^4)$ and whose perpendicular part is fixed by $P$.

Any fixed prefix preserves these three bounds except that the vertical difference becomes $O(\epsilon^3)$, since its horizontal block is $I+O(\epsilon^2)$ and mixed blocks are $O(\epsilon)$. Consequently the signed ratios $w/(\epsilon h)$ differ by $O(\epsilon)$ and their projected difference is $O(\epsilon^3)$, uniformly in the period. Here all prefix heights are near one and horizontal coordinates $O(\epsilon)$. In local time $s=\delta/(D\epsilon)$ the ratio derivatives are $a+O(\epsilon^2)$ by differentiating the same rotation formulas (the vertical derivative is $O(\epsilon^2)$).

### Why the comparison does not drift

Let $F$ be any prefix product (including the empty prefix), and $l_i$ the number of appearances of label $i$ in it. Let $\mathcal R(w,h)=w/(\epsilon h)$. On the branch obtained by continuing this prefix, define
$$
 Y_{m,F}(s)=2l+\mathcal R\!\left(FP^m q(m\Phi+D\epsilon s)\right).
$$
The true unfolded position on this branch is $2ma+Y_{m,F}$ if the preceding $m$ periods have had the stated word. The term $2l$ restores exactly the even multiples subtracted by this period's hits. In particular both $m$ and zero use the **same** $2l$ in this comparison. The full-period offset drops out because $n\cdot a=0$.

The key uniformity is the exact equality
$$
 P^m q(m\Phi+\delta)-q(\delta)
 =P^m(d-b)\sin(m\Phi+\delta)-(d-b)\sin\delta .
$$
Indeed the analogous great circle with direction $b$ instead of $d$ is taken back by exactly $m\Phi$. In the equality above the component of $d-b$ perpendicular to $b$ is horizontal, is fixed by $P$, and has $n$ projection $O(\epsilon^4)$. Its parallel component has length $|b\cdot d-1|=|d-b|^2/2=O(\epsilon^4)$. These estimates also hold after differentiating in $\delta$, since the same identity has cosines in place of sines. Multiplication by $F$ admits the block estimates above. Thus, uniformly over all integers $m$ and the finite collection of prefixes,
$$
 |Y_{m,F}-Y_{0,F}|\le C\epsilon,\qquad
 |n\cdot(Y_{m,F}-Y_{0,F})|\le C\epsilon^3,\qquad
 Y'_{m,F}=a+O(\epsilon^2).
$$
For example the horizontal projected numerator error after $F$ is $O(\epsilon^4)$ and a height error $O(\epsilon^3)$ multiplies a numerator of size $O(\epsilon)$. Division by $\epsilon$ gives the middle bound. For the derivative, $d/ds=D\epsilon\,d/d\delta$, and the horizontal and vertical derivatives in $s$ are $D\epsilon d+O(\epsilon^3)$ and $O(\epsilon^2)$. These are direct estimates against the same first-period formula each time. There is no sum of $m$ projection errors.

### Induction on the next collision

Assume the earlier periods and the current prefix have the required order. At $s=0$ with the empty prefix the unfolded local position is $O(\epsilon)$ by the comparison. For each incoming prefix the first-period formula satisfies $Y_{0,F}(s)=as+O(\epsilon^2)$ on the bounded continuation. Indeed its value at zero is $O(\epsilon^2)$ since $Fz$ has horizontal part $-2\epsilon l+O(\epsilon^3)$ by the rotation product and parity, and height $1+O(\epsilon^2)$. Now use the derivative bound. The next target in track $i$ is $2l_i+1$. Each candidate near its scheduled time is a unique root by positive derivative, and differs from that time by at most $C\epsilon$. Take $\epsilon$ small compared with the minimum positive separation between distinct scheduled times and the two endpoints. Isolated roots then have the prescribed order.

At a double time $u_0$, let $t_i$ be the two incoming candidate roots in period $m$, continued without either new hit. Then
$$
 a_1 u_0=2l_1+1,\qquad a_2 u_0=2l_2+1,\qquad |t_i-u_0|\le C\epsilon .
$$
The first-period variation gives $n\cdot Y_{0,F}(u_0)=\tau n\cdot W(u_0)+o(\epsilon^2)$. Equivalently evaluate at a first-period candidate and return to $u_0$ using $n\cdot Y'_{0,F}=O(\epsilon^2)$. The change from the first-period fast time to $s$ contributes no parallel projection since $n\cdot a=0$. At either candidate in period $m$ we have
$$
 \begin{aligned}
 n\cdot Y_{m,F}(t_i)
 &=n\cdot Y_{0,F}(u_0)
 +n\cdot(Y_{m,F}-Y_{0,F})(t_i)
 +\int_{u_0}^{t_i} n\cdot Y'_{0,F}(v)\,dv\\
 &=\tau n\cdot W(u_0)+o(\epsilon^2)+O(\epsilon^3).
 \end{aligned}
$$
The little-oh term is from one fixed first-period history. The other error is uniform in $m$. There are finitely many nonzero projected gaps, so all signs persist simultaneously.

For example at $t_1$ the left side is exactly $a_1(2l_2+1-Y_{m,F,2}(t_1))$. A positive sign means track 2 is still below its target and track 1 is first. A negative sign places the track 2 incoming root earlier. At the winning root the partner's deficit is $O(\epsilon^2)$. The winner's rotation sends its ratio from $+1$ to $-1$, leaving $h$ and all other positions unchanged there, while its count $l_i$ increases by one. The new branch therefore has a positive derivative bounded away from zero for the partner and reaches its target within $O(\epsilon^2)$ in $s$. No third scheduled time or new target of the winner can intervene. This proves the induction through each double hit.

At $s=\Phi/(D\epsilon)=2+O(\epsilon^2)$ every label has occurred $a_i$ times, with a fixed gap to the next scheduled event. The full product is $P$, giving the next branch with $P^{m+1}$ and empty prefix. This closes the induction starting at $m=0$. If $\pi$ cuts a period short, stop the branch at that angle, allowing the last event to be approached as a limit.

Finally $X=2ma+as+O(\epsilon)$ there by the same comparison. Since $m=O(1/\epsilon)$ and $\Phi/(D\epsilon)=2+O(\epsilon^2)$, subtracting $d\theta/\epsilon$ leaves $O(\epsilon)$. Zhang and Cui's endpoint identity $B=X(\pi)$ gives the result.

## Scope and verification

### How often the test succeeds

Following [Xiao Huang's review #20355](https://github.com/OpenRSI-Foundation/physics-commons/issues/20355), I checked the reported sparse examples by an independent exact enumeration. In this subsection $x,y,z$ denote integer positions, with $x<y$ the sole pair having common odd hits. Divide out the common gcd before testing. Let $g=\gcd(x,y)$. Both $x/g$ and $y/g$ must be odd. If $g$ is odd then $x,y$ are odd, $z$ is even and the central two letters at $u=1$ are distinct. The word cannot be a palindrome. Thus $g$ is even and primitivity forces $z$ odd. The remaining search conditions are $\gcd(g,z)=1$ and the given maximum entry bound.

Here is the integer filter used before constructing words. Put $S_0=S$ except that $S_0$ is zero at odd integers, and define
$$
 T(i,j)=j\sum_{\substack{1\le k<2j\\ k\ {\rm odd}}}(2j-k)S_0(ik/j).
$$
These are integers and pairing $k$ with $2j-k$ gives the shorter sum in the program. The contribution of track $j$ to the final displacement of track $i$, using neutral values at simultaneous hits, is $-T(i,j)/j$. Here $i,j$ stand for track values. At double time $(2p+1)/g$ the actual pair adds $\sigma_p(y,-x,0)$ to the velocity relative to neutral impulses, with $\sigma_p=1$ for $x$ first and $-1$ otherwise. Integrating these contributions to time 2 gives
$$
 \begin{aligned}
 n\cdot W(2)&=T(y,x)-T(x,y)
 +\frac{xT(y,z)-yT(x,z)}{z}+\frac{x^2+y^2}{g}H,\\
 H&=\sum_{p=0}^{g-1}(2g-2p-1)\sigma_p .
 \end{aligned}
$$
A palindrome reverses the order within each reflected double hit. Consequently $H=2\sum_{p<g/2}(g-2p-1)\sigma_p$, so $|H|\le g^2/2$ and $H\equiv g\pmod4$. Solving the first equation at zero projection therefore gives a necessary integer test. Every survivor is checked by the full first-period recurrence, requiring all double projections to be nonzero.

For maximum entry 376 the search above starts with 1,041,316 triples up to relabeling, leaves 1,910 for exact word checks and finds just three passes.

| Positions | Projected gaps at successive double hits |
| --- | --- |
| $(12,20,49)$ | $-106,-116,116,106$ |
| $(12,20,169)$ | $-690,-716,716,690$ |
| $(24,40,261)$ | $-276,612,-458,-1216,1216,458,-612,276$ |

The class is sparse in this finite box. These counts imply no asymptotic density statement. The argument leaves nonpalindromic words, unresolved first-order ties, and other coincidence patterns open.

### What the program checks

Run `python check.py` in this directory with Python 3.10 or newer, standard library only. The integer scan uses ticks of length $1/\operatorname{lcm}(x,y,z)$, with integral slopes and scaled displacements. A separate rational implementation rechecks all three passes.

The additional floating-point test follows signed rotations up to $\pi$ for all three triples at $\epsilon=10^{-3},5\cdot10^{-4},2.5\cdot10^{-4}$. Between events write the vector as $C\cos\theta+S\sin\theta$. The program finds the earliest increasing crossing of $w_i=\epsilon h$, updates $C,S$ with that rotation, and compares the resulting labels to the repeated word only after the simulation. At $\pi$ it evaluates $X_i=2\,\mathrm{count}_i+C_i/(\epsilon C_h)$, where the count records piston hits alone. The output gives complete words, trailing letters, and $\max_i |E_i|/\epsilon$. These nine runs are diagnostics. The uniform statement for all sufficiently small $\epsilon$ follows from the analytic induction.
