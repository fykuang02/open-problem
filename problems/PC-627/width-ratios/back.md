# Backward intervals for the original thermal law

Use the zero-field Ising model and the notation of [Windows](windows.md).
In particular $t=\sqrt{s}$ is the square root of susceptibility, and
$$
 g_J(t)=t\mathcal A_J(t^2)=t/H_J(t^2),\qquad
 h_M(t)=\frac{t^2}{M^2+t^4},\qquad
 d\pi_J=\frac{h_M(t)}{W_J g_J(t)}\,dt,\quad t\ge1 .
$$
Here $J$ denotes a fixed positive coupling ratio with a chosen scale.
Consider two such shapes $A,B$. Suppose along a sequence $M\to\infty$
$$
 W_A^{\rm rev}(M)/W_B^{\rm rev}(M)\ge M^\lambda,\qquad\lambda>0.
$$
Necessarily $\lambda\le1/2$, by [Windows (1)](windows.md).
Choose $\rho>0,\ \alpha,\nu\ge0$ with $\rho+\alpha<\lambda$ and
$\nu<\lambda$. For every $1\le q=o(\log M)$, apart from a set of
original thermal probability $O(q/\log M)$ under $\pi_A$, we have
$$
 \boxed{\quad
 H_A((t+u)^2)> M^\rho H_B((t+v)^2)
 \quad\text{for all }-q\le u\le M^\alpha,\quad |v|\le M^\nu .
 \quad}                                                        \tag{1}
$$
In particular both offsets can have either sign on a common growing
interval. The constants in the estimates may depend on the fixed
shapes and exponents. No critical axial count assumption is imposed.

If $\lambda>1/4$, one may take $q=M^\delta$ with $\delta>0$ and
$$
                       3\rho+2\delta<4\lambda-1                 \tag{2}
$$
in addition to the restrictions on $\rho,\alpha,\nu$. The exceptional
probability then decays as a power of $M$. This part uses the new lower
curvature bound in [Curves (1)](curves.md). For example for any
$0<\delta<(4\lambda-1)/2$ one may take $\alpha=\nu=\delta$ and
$\rho$ small enough to obtain power-size intervals in both directions.

## 1. A fall from a much higher value is rare under thermal weighting

At one fixed shape write $g=g_J$. We have
$c\le g(t)\le Ct$ and $g'(t)\le D$ with $D>0$, by
[Windows (1)–(2)](windows.md). For each $0<\epsilon<1/2$,
$$
 \pi_J\{\exists\, w\in[0,q],\ t-w\ge1:
          g(t-w)> M^\epsilon g(t)\}
 \le C_{J,\epsilon}\frac{q}{\log M},\qquad 1\le q=o(\log M).
                                                                  \tag{3}
$$
Indeed the mass outside $[M^{1/4},M^2]$ is $O(M^{-1/4})$, using
$W_J\ge c/M$ and $h_M(t)\le\min(t^2/M^2,t^{-2})$. Cover the interval
by consecutive blocks of length $L=M^{\epsilon/2}$, allowing the last
one to extend past its endpoint. Call the points of the event in the
display bad. In a single block two bad points $t_1<t_2$ at distance at
least $q$ obey
$$
 g(t_2)\le M^{-\epsilon}(g(t_1)+D L)
        \le M^{-\epsilon/3}g(t_1)
$$
for large $M$, since the witness $t_2-w$ lies at or after $t_1$
and $g(t_1)\ge c$. Hence any $q$-separated set of bad points has
size $O_\epsilon(1)$ by $c\le g\le C(M^2+L)$ there. A maximal such
set covers the bad points by intervals of radius $q$.

In a block containing bad points, let $a$ be the infimum of $g$
on them. Their integral of $1/g$ is at most $C_\epsilon q/a$.
From a bad point with $g\le 2a$, the next interval of length $L$
lies in the block or its immediate successor, and its integral of
$1/g$ is at least
$$
 \int_0^L\frac{dz}{2a+Dz}
 =D^{-1}\log(1+DL/(2a))\ge c_{J,\epsilon}\frac{\log M}{a}.
$$
The last inequality uses that $a\log(1+b/a)$ increases with $a>0$
for every $b>0$, and $a\ge c$. The values of $h_M$ on the doubled
block differ by at most a fixed factor since $L=o(M^{1/4})$ and
$|(\log h_M)'|\le2/t$. Summing the weighted comparison with overlap
at most two gives (3). This proof uses only the **upper** derivative
bound on $g$.

## 2. From curvature to a power-size backward interval

For $s=t^2\ge2$ put $r(s)=\chi'_J(b_J(s))=2s^2\mathcal A_J(s)$,
where the prime on $\chi_J$ denotes the inverse-temperature derivative.
By [Curves (1)](curves.md),
$$
 \chi''_J(b_J(s))\ge -C_Js^3\sqrt{\mathcal A_J(s)} .
$$
Indeed each $K_j$ stays bounded away from zero and each
$A_i\le\mathcal A_J/J_i$. Hence
$$
 \mathcal A'_J(s)
 =\frac{\chi''_J(b_J(s))}{2s^2r(s)}
       -\frac{2\mathcal A_J(s)}s
 \ge -\frac{C_J}{s\sqrt{\mathcal A_J(s)}} .
$$
Here $\mathcal A_J\le\sum J_i$ was used to absorb the second term.
Differentiating $g=t\mathcal A_J(t^2)$ now gives
$$
 (g^{3/2})'(t)\ge -C_J\sqrt t,\qquad
 \frac{g(t-w)}{g(t)}
 \le \left(1+\frac{C_J w\sqrt t}{g(t)^{3/2}}\right)^{2/3}
 \quad(0\le w\le t-\sqrt2).                                     \tag{4}
$$
Under the assumed discrepancy $W_A\ge c M^{\lambda-1}$.
For any fixed $\eta>0$ the $\pi_A$ mass of $t>M^{1-\lambda+\eta}$
is $O(M^{-\eta})$ by the upper tail of $h_M$. Below this cutoff
(4) bounds the backward ratio at shape $A$ for $w\le M^\delta$
by $C M^\kappa$ with
$$
 \kappa=(1-\lambda+\eta+2\delta)/3 .
$$
Condition (2) permits a fixed $\eta>0$ small enough for
$\rho+\kappa<\lambda$.

## 3. Comparing the independent offsets

In the logarithmic case use $\kappa=\epsilon$ small enough for
$\rho+\kappa<\lambda$ and exclude the event in (3). In the power
case use §2 and its upper cutoff. Put $Q=M^\nu$ and
$R=\max(q,M^\alpha,Q)$. In either case $R\le M^\theta$ for some
fixed $\theta<\lambda$ at large $M$. For the power case this uses
$\delta<(4\lambda-1)/2\le\lambda$. The set $t<4R$ has $\pi_A$
probability at most $C R^3 M^{-1-\lambda}$, which decays as a
power since $\lambda\le1/2$.

At the remaining points all offsets are admissible and
$$
 g_A(t+u)\le C(M^\kappa+M^\alpha)g_A(t)
 \qquad(-q\le u\le M^\alpha)
$$
using $g'_A\le D_A$ for positive offsets. If any pair violates
(1), then $g_B(t+v)\le 2M^\rho g_A(t+u)$ and so
$$
 g_B(t+Q)\le C\big[M^{\rho+\kappa}+M^{\rho+\alpha}+Q\big]g_A(t).
$$
The last term uses $g'_B\le D_B$ and $g_A\ge c_A$. But translation
by $Q$ gives
$$
 \mathbb E_{\pi_A}
   \left[\mathbf1_{\{t\ge Q\}}\frac{g_A(t)}{g_B(t+Q)}\right]
 \le 16\,W_B/W_A\le C M^{-\lambda},
$$
because $h_M(t)\le16h_M(t+Q)$ for $t\ge Q$, and both pairs of
widths are comparable at their own shapes. Thus the probability of
any such violation outside the exceptional sets is at most
$C M^{\max(\rho+\kappa,\rho+\alpha,\nu)-\lambda}$, a negative power.
This proves both claims.

These are necessary consequences of a discrepancy. They leave open
whether the required separation is possible. The exponent $1/4$
in (2) is a threshold for this deduction. A discrepancy larger
than this remains unexcluded.
