# Palindromic collision periods give vanishing piston corrections

**[Updated version · 2027-01-02](review-20355/README.md)** · [Revision log](review-20355/log.md)

The earlier version follows for reference.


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

Induct over prefixes. Separated scheduled hits retain order by the $O(\epsilon)$ comparison and positive derivatives. At each scheduled double hit the two candidate roots move by at most $O(\epsilon)$ in $s$. For the incoming prefix add back the even multiples already subtracted in this period. Its first-period projection has derivative $O(\epsilon^2)$, so this shift costs only $O(\epsilon^3)$ in the projection. Together with the projected comparison it preserves the strict $\tau n\cdot W$ sign. The first hit leaves the partner's position unchanged, hence the second follows. Both period endpoints are uniformly separated from piston events. This proves repetition up to $\pi$, truncating the last period as necessary.

Finally $X=2ma+as+O(\epsilon)$ there by the same comparison. Since $m=O(1/\epsilon)$ and $\Phi/(D\epsilon)=2+O(\epsilon^2)$, subtracting $d\theta/\epsilon$ leaves $O(\epsilon)$. Zhang and Cui's endpoint identity $B=X(\pi)$ gives the result.

## Scope and verification

The test leaves nonpalindromic words and unresolved first-order ties open. Run `python check.py` in this directory with Python 3.10 or newer. The finite check is separate from the proof.
