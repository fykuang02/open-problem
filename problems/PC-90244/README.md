# PC-90244 · Bounded positive end cost and rigidity of near-fast transfers

## New conclusions and conditional inputs

On sites $0,\ldots,n$ with $n\ge1$ consider the real equation
$$
 \dot x_j=u_{j-1}x_{j-1}-u_jx_{j+1}
$$
with absent terms omitted and signed square-integrable controls. The cost is $\int\|u(t)\|_2\,dt$, invariant under increasing time changes with controls rescaled as velocities. The infimum on $[0,1]$ for exact transfer $e_0\mapsto e_n$ is $d_n$. Wherever the control norm is zero the state has zero derivative. Passing to accumulated length collapses those times and gives the unit-speed version used below.

Use the real nearest-neighbor controls, arclength and exact endpoint distance $d_n$ of the question. I use the travelling profile and cut certificate in [Jinchen He, #2549](https://github.com/OpenRSI-Foundation/physics-commons/issues/2549), [pinned proof](https://github.com/Greyyy-HJC/PC-90244/blob/990bdcba06b10c3408edb3482f4f1ba720668735/proof.md), also used in the [finite-width analysis #4952](https://github.com/OpenRSI-Foundation/physics-commons/issues/4952). My conclusions are **conditional on that certificate**. I have not independently certified its interval computations. In particular equality of the two asymptotic speeds is prior work.

Let $L$ be that bulk cost per site. Then for two constants independent of $n$,
$$
 0<c\le d_n-nL\le C<\infty.                                      \tag{1}
$$
More strongly, even protocols that are free to change their shape have the following rigidity. Parametrize by unit coupling norm, call the duration $T$, and pad by zeros outside the chain. For each fixed $R,\epsilon>0$ there is $C_{R,\epsilon}<\infty$ such that, except for centre times of measure at most $C_{R,\epsilon}(T-nL)$ in $[R,T-R]$, there is one real phase $\alpha$ with
$$
 \sup_{|s|\le R}
 \sum_{j\in\mathbb Z}\left|
 |x_j(t+s)|^2-X(j+\alpha-s/L)^2\right|<\epsilon .              \tag{2}
$$
Here $X$ is the certified unit-normalized profile. In particular (2) holds on a fraction tending to one of every sequence with cost $nL+o(n)$. The result is for probabilities and does not assert uniqueness of signed controls or convergence of the two end regions.

## 1. Inputs from the profile

I detail the assumptions so that the additional reasoning can be checked independently. Use capital letters $X,U$ for the earlier continuous profile and control to distinguish them from an arbitrary protocol. They are positive, with exponentially decaying tails, and
$$
 b(v)=\sum_{i\le0}X(v+i)^2,\quad b'(v)=2U(v)X(v)X(v+1)>0,\quad
 \sum_i X(v+i)^2=1,\quad\sum_i U(v+i)^2=L^2 .
$$
The function $b$ increases from zero to one. For $s=b(v)$ put
$$
 S(s)=b(v-1),\quad A(s)=b(v+1),\qquad
 \sqrt{w(s)}=\frac{U(v)}{X(v)X(v+1)}.
$$
In §§1–3 of the pinned proof the functions $w,h,k$ are continuous positive on $(0,1)$, $w(1-s)=w(s)$, $h(s)=k(1-s)$, $k$ strictly increasing, and
$$
 \int_0^1 (h+k)=\frac12\int_0^1\sqrt w=L^2.
$$
The three-cut remainder
$$
 D(a,s,c)=\int_a^s h+\int_s^c k-w(s)(s-a)(c-s)
$$
is nonnegative for $0\le a\le s\le c\le1$, taking the product term as zero at $s=0,1$. For $0<s<1$ equality requires either $a=s=c$ or $a=S(s), c=A(s)$. To see the strict part from §3 of that proof, reflect to $s\le1/2$ and minimize first in $s-a$ by strict convexity. The minimized function of $c-s$ increases strictly at the start. Its derivative then decreases and increases with at most one change between these directions, since the curvature test there has a strictly increasing ratio on the interior branch and strictly positive curvature on a final boundary branch. The known interior zero with derivative zero must be the unique positive minimum returning to height zero. The initial branch has strictly positive derivative. This gives exactly the two equality cases.

Only the preceding profile properties are used below. The original application to engineered transfer is also discussed in [Stepanenko et al.](https://arxiv.org/abs/2511.11508).

The strict equality cases are also established explicitly in the [finite-width supplement §1](https://github.com/Greyyy-HJC/PC-90244/blob/990bdcba06b10c3408edb3482f4f1ba720668735/finite-width.md). We require them only in the open interval for the middle cut.

## 2. Arclength accounting

For any unit state put $p_j=x_j^2$, $P_j=\sum_{i\le j}p_i$ and
$$
 G_j(x)=\sqrt{w(P_j)}x_jx_{j+1},\qquad
 \Delta(x)=L^2-\|G(x)\|_2^2=\sum_{j\in\mathbb Z}D(P_{j-1},P_j,P_{j+1}).
 \tag{3}
$$
Use zero at endpoint cut values. The identity includes exterior cuts and follows by partitioning both integrals. For a unit-speed path $u$ of duration $T$, define
$$
 \delta(t)=1-\langle u(t),G(x(t))\rangle/L.
$$
Cauchy–Schwarz and (3) give
$$
 \int_0^T\delta=T-nL,\qquad
 \delta=\tfrac12\|u-G/L\|_2^2+\Delta/(2L^2)\ge0 .               \tag{4}
$$
Indeed $\dot P_j=-2u_j x_jx_{j+1}$. Integrate first with nonnegative continuous compactly supported approximants from below to $\sqrt w/2$, each against $-\dot P_j$. Every internal cut moves from 1 to 0, even if nonmonotone, so the sum tends to $nL^2$. The absolute integrand after summation is bounded by $L$ by (3), allowing passage to the limit.

By the exterior cut at $-1$, $\Delta\ge\int_0^{p_0} k$. Also $|\dot p_0|\le1$, so $T\ge1$ and $p_0\ge1/2$ on the initial half unit of arclength. Thus (1) holds from below with $c=(4L^2)^{-1}\int_0^{1/2}k>0$.

For the upper bound use the **entire** moving profile, for $-\infty<t<\infty$. Keep the $n$ internal cuts $P_j=b(j-t)$, fold all other probabilities onto the two ends, and take positive square roots. The controls $-\dot P_j/(2x_jx_{j+1})$ solve the equation by differencing and have magnitude at most $U(j-t)$ because each retained adjacent mass has only increased. On $[0,n]$ the cost is at most $nL$. On the two exterior time intervals, bounding the norm by the sum of magnitudes costs at most
$$
 \int_0^\infty (1+v)\big[U(v)+U(-v)\big]\,dv .
$$
This follows by counting the translated half-rays. The integral is finite. The path limits are exactly the two required endpoint vectors. Reparametrization by accumulated length has bounded speed and unit control norm in the interior, so extends to the finite closed interval by continuity and satisfies the integral equation there. Linear rescaling gives square-integrable controls on the unit interval. This proves (1).

## 3. Compactness of almost-saturating distributions

Here is the essential rigidity lemma: any sequence of finite distributions with $\Delta\to0$ has, after integer translations and a subsequence, an $\ell^1$ limit $X(j+\alpha)^2$.

First the largest site mass cannot tend to zero. If it did, cuts with $P_j\in[\eta,1-\eta]$ would contribute at most $\max p_j\sup_{[\eta,1-\eta]} w$ to $\|G\|_2^2$. For the remaining cuts the two budget integrals in (3) involve only points within $\eta+\max p_j$ of the endpoints and count each budget at most once there. Taking $\eta\downarrow0$ contradicts $\|G\|_2^2\to L^2$. Translate an atom bounded below to site zero and take pointwise limits $P_j\to q_j$ on the integers. In particular $q_{-1}<q_0$.

Beware possible jumps from 0 or into 1 in this limit. For fixed small $y>0$, the inequality with $a=0,c=s+y$ gives
$$
 \limsup_{s\downarrow0}s w(s)\le y^{-1}\int_0^y k.
$$
So that limsup is at most $k(0+)$ by shrinking $y$. Hence if $P_j\to0$ while $P_{j+1}\to c>0$, the corresponding remainder has liminf at least $\int_0^c(k-k(0+))>0$, impossible. The reflected argument treats the other end. In particular $0<q_{-1}<q_0<1$.

At either interior value next to a strict increase the limiting remainder is zero by continuity. The equality characterization forces the two neighboring cuts to be $S$ and $A$ of that value. Both are strictly internal and the increase propagates in both directions. Thus $q_j=b(j+\alpha)$ with $\alpha=b^{-1}(q_0)$. The differences sum to one, proving tightness and $\ell^1$ convergence of the probabilities. This proves the lemma. In particular their distance to the whole travelling family tends to zero without having to fix a translation.

## 4. Rigidity on bounded time windows

Consider a sequence of windows $[-R,R]$ with $\int_{-R}^R\delta\to0$. Their probabilities are equi-Lipschitz in $\ell^1$: the sum of absolute currents $2|u_j x_jx_{j+1}|$ is at most two by Cauchy–Schwarz, and the variation of the probabilities costs at most twice this sum. The distance to the family therefore tends to zero uniformly on the windows. Otherwise some interval of length bounded below stays away from the family, where the lemma would bound $\Delta$ below, contradicting (4).

Translate the time-zero states by integer shifts to make them tight. Tightness persists uniformly on bounded windows. In fact the expectation of any bounded cutoff changing by at most $1/K$ per site varies at rate at most $2/K$ by the current formula. Use a cutoff increasing from zero on a central interval to one beyond its $K$-site enlargement. Equicontinuity and tightness give subsequential uniform convergence in $\ell^1$. At every time the limit is a profile translate, since unbounded phase shifts escape every compact set of distributions. Call its continuous phase $\alpha(s)=b^{-1}(P_0(s))$, now writing $P$ for the limiting cuts.

For the approximating paths, the error in replacing the zeroth control by $G_0/L$ tends to zero in $L^2$ by (4). Since the limiting zeroth cut stays strictly internal on the compact window, its integrated equation passes to the limit and gives
$$
 \dot P_0=-\frac2L\sqrt{w(P_0)}\,p_0p_1
          =-b'(\alpha(s))/L .
$$
Thus $\alpha(s)=\alpha(0)-s/L$ throughout. The argument used $x_0x_1$ twice, so arbitrary signs cause no restriction.

By contradiction every window failing (2) must have integrated defect at least some $\eta_{R,\epsilon}>0$, uniformly in chain length. Integrating these defects over window centres and using (4) gives the claimed bound with $2R/\eta_{R,\epsilon}$.

## Reproduction

Run `python -I -B check.py` with standard Python. This checks the folding, control comparison and cut kinematics using the explicit trial cumulative function $(1+\exp(-2\sinh v))^{-1}$. The trial is only a kinematic check. No claim that it satisfies the calibration is made, and verification of the original computer-assisted certificate belongs to the cited work.
