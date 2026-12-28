# Cross-shape test at a fixed nearest-neighbour displacement

We use [Four transitions (1)](four.md) to give a test using a common
distribution on levels, a single prescribed starting point and two
bounded events. Their probability ratio need not be bounded.

## 1. The two events

Fix the **same** displacement $e=e_1$ for both shapes. For each $s\ge2$
and shape $J$ take the chain at $\beta=b_J(s)$ such that $\chi_J(\beta)=s$.
Define
$$
 F_J(s)=
 \frac{\Pr_e(X_2=X'_2)}{\Pr_e(X_4=e)} ,
$$
where the two chains are independent and ordered displacements are used.
These probabilities only refer to the **conditional** transition rule.
In particular one does not plug in the probability of accepting a current
pair. Each event uses four accepted transitions. No spatial scales
are selected by the observer.

Write $\mathcal A_J=\sum_iJ_i A_J(e_i)$ and
$T_J=\sum_{w\ne0}\sum_iJ_iP_{J,w}(e_i)$, as in
[Profile](profile.md). For every $s\ge2$,
$$
 \boxed{\quad
 F_J(s)\asymp_J 1/A_J(e)\asymp_J 1/\mathcal A_J(s)
            \asymp_J 1/T_J(s),\qquad c_J\le F_J(s)\le C_J\sqrt{s}.
 \quad}                                                        \tag{1}
$$
Use [Four transitions (1)](four.md), the incident bond comparison
[Information §6](information.md), [Domination §4](../thermal-weight/domination.md)
and the differential and bubble estimates of [Thermal](../fixed-ratios/thermal.md).
All constants are uniform over the axis chosen, and also if we replace
the two and four steps by $j$ and $2j$ for any $j\ge2$, even if chosen
differently at each level.

For $M\ge2$ define a reference probability $\omega_M$ on $[2,\infty)$ by
$$
 d\omega_M(s)=\frac{ds}{Z_M(M^2+s^2)},\qquad
 Z_M=\frac{\pi/2-\arctan(2/M)}M .
$$
The experiment uses the same density for both shapes. Integrating (1)
gives
$$
 W^{\rm rev}_J(M)=\int_1^\infty\frac{ds}{2(M^2+s^2)T_J(s)}
             \asymp_J M^{-1}\mathbb E_{\omega_M} F_J .           \tag{2}
$$
Indeed $Z_M\asymp1/M$, and levels below two cost $O_J(M^{-2})$ by
$T_J\ge\mathcal A_J$ and integration in $\beta$.
One immediate sufficient condition is $|\log(F_A(s)/F_B(s))|=o(\log s)$.
To see this restrict to $s\le M^4$, using (1) to bound the remainder
of either expectation by $O_J(M^{-1})$. On each bounded interval both
$F$'s are bounded above and away from zero.

## 2. An obstruction visible under ordinary level sampling

The pointwise sufficient condition can be relaxed. Let
$$
 H_J(M,u)=\omega_M\{F_J(s)\ge u\},\qquad
 B_J(M)=\max_{0\le l\le\lceil2\log_2 M\rceil,\ l\in\mathbb Z}
                           2^l H_J(M,2^l).
$$
Then
$$
 \log\frac{W_A^{\rm rev}(M)}{W_B^{\rm rev}(M)}
 =\log\frac{1+B_A(M)}{1+B_B(M)}+O_{A,B}(\log\log(3M)).           \tag{3}
$$
Indeed (1) implies
$H_J(M,u)\le\min(1,C_J M/u^2)$.
The mean is at least both $c_J$ and $B_J$. For an upper bound, integrate
the tail up to one, over the displayed dyadic bands, and above the largest
threshold. These cost at most $1$, $O(\log M) B_J$, and $O_J(1/M)$,
respectively. This proves (3). Only $O(\log M)$ thresholds occur.
The unknown normalizations of the original thermal laws never enter
their probabilities.

Here is a consequence for a possible failure. Suppose along a sequence
$W_A^{\rm rev}/W_B^{\rm rev}\ge M^\lambda$ for fixed $\lambda>0$.
For each large member of the sequence there is a displayed threshold
$u$ with
$$
 \frac{c M^\lambda}{\log M}\le u\le C M^{1-\lambda}\log M,\qquad
 H_A(M,u)\ge\frac{c M^{2\lambda-1}}{(\log M)^2}.                 \tag{4}
$$
Moreover for **every** $0\le a<\lambda$,
$$
 H_B(M,u M^{-a})\le C(\log M) M^{a-\lambda} H_A(M,u) .          \tag{5}
$$
Choose a maximizer for $A$. The integral bound above gives
$uH_A(M,u)\ge c\,\mathbb E_{\omega_M}F_A/\log M
\ge c' M^\lambda\mathbb E_{\omega_M}F_B/\log M$.
The lower bound on the latter mean and the two upper bounds on $H_A$
give (4). Markov's inequality at the lowered threshold gives (5).
There is no choice of $u$ depending on $a$ in this argument.

For example it suffices to establish the following in **both** orders.
For every small fixed $\epsilon>0$ and all large $M$, at each displayed
threshold $u$ with $H_A(M,u)\ge M^{-1+\epsilon}$, prove
$$
 H_B(M,u M^{-\epsilon})\ge M^{-\epsilon}H_A(M,u).               \tag{6}
$$
The level sets may move when the ratio of couplings
changes. Their overlap at equal $s$ need not be controlled for this test.
A failure sequence with exponent $\lambda$ contradicts (6) by (4)–(5)
with $0<\epsilon<\lambda/2$.

## 3. Signed mean and scope

For $M=2^{n+1}$, [the previous signed identity](../thermal-weight/comparison.md)
gives
$$
 2n\log2\,D_n
 =\log\frac{1+B_A(M)}{1+B_B(M)}+O_{A,B}(\log(2+n)).
$$
The subpower comparison of the two maxima is therefore equivalent to
$D_n\to0$. Dyadic and all-scale log-width tests are equivalent because
each width at $2M$ lies between one quarter and one times its value at
$M$. By [Thermal scales §1](../critical-comparison/thermal-scales.md),
if one susceptibility exponent exists, vanishing of this average would
transfer its existence and value to the other shape.

For $B$ a permutation and overall positive multiple $b$ of $A$, the
chains are related by that permutation at matched $s$ and
$W_B^{\rm rev}=W_A^{\rm rev}/b$ exactly. For general fixed positive
ratios we have no proof of (6), or of a bound ruling out (4)–(5).
The probability in (4) is allowed to go to zero. Even complete control
of the spatial conditioning at a single shape does not compare the
ordinary-level tails for two different shapes. No existence of an
exponent or universality of the other critical exponents follows here.
