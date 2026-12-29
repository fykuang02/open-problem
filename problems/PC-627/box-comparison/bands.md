# Choosing the two susceptibility levels independently

Use the notation of [Dense](dense.md), [Escape](escape.md) and
[Strips](strips.md). In this note $s,u$ are susceptibility levels,
$t$ is a square root of a level, and $D(x)=\prod_i(1+|x_i|)$.
For $\mathscr D$ as in Dense define
$$
 \mathscr R_J(t;x,y)=D(x)D(y)R_J(t;x,y)/t^4,
$$
with $\mathscr R_J^\perp$ defined by the transverse part of
[Contacts](../mixed-comparison/contacts.md). Thus levels which
differ by more than a constant factor can be compared. Write
$A_J(s)=\chi'_J(b_J(s))/(2s^2)$ for the **weighted** response
$\mathcal A_J$, and $L=\lceil\log M\rceil$.

## 1. An implication without exponent assumptions

Suppose $W_A^{\rm rev}(M)\ge M^\lambda W_B^{\rm rev}(M)$ along a sequence,
$\lambda>0$. Take $\delta=\lambda/20$. For each sufficiently large $M$
there are a dyadic $S$ with $M^{1/2}/2\le S\le M^2$ and a set
$T_A\subset[S,2S]$ of original $\pi_{A,M}$ mass at least $c/L$.
Fix **any two different** axes $i,j$ at $B$ and $0<\eta<1/2$ before
choosing the remaining sets and boxes. At least one conclusion holds.

* On $I=[SM^{-\delta},SM^\delta]$ the product of the two lengths
  at $B$ satisfies
  $$
     \frac{(\xi_i\xi_j)(\sup I)}{(\xi_i\xi_j)(\inf I)}
             \le (\sup I/\inf I)^{1-c_0}                       \tag{1}
  $$
  for a fixed $c_0>0$ depending on $B$.
* In a doubling interval $[P,2P]\subset I$ there is a set $T_B$
  with $\int_{T_B}du/u\ge c/L$. The
  following comparison holds on **two fixed boxes** for this $M$.
  The first positive box $U$ lies in the corner $[12\xi_k,13\xi_k]$
  in each coordinate. The second, $-W$, is negative. Here lengths
  are at the central level $u\in T_B$ of $B$. The sides along
  axes $i,j$ of **both** boxes are comparable to the corresponding
  lengths. On the remaining axis $k$ the first side is comparable
  to $\xi_k$ and the second has at least $c\xi_k A_B(u)$ sites.
  The absolute heights of both boxes are bounded by a constant
  times the corresponding lengths. Their absolute coordinate
  ranges have gaps $\gtrsim\xi_k$ on **each** axis $k$.
  For each $u\in T_B$ at least $(1-\eta)|U||W|$ pairs
  $(x,y)\in U\times(-W)$ satisfy
  $$
    \boxed{\quad
    \inf_{|b-\sqrt u|\le M^\delta}\mathscr R_B^\perp(b;x,y)
      > M^\delta
        \sup_{\substack{s\in T_A,\ |a-\sqrt s|\le M^\delta\\
                         (z,w)\in\mathscr D}}
                   \mathscr R_A(a;z,w).\quad}                    \tag{2}
  $$
  The passing pairs may depend on $u$. The same set of pairs
  works against **all** the $A$ centers. In fact the unweighted
  comparison on this product still holds if one omits $D(x)D(y)$
  on the left and $D(z)D(w)$ on the right and restricts the
  supremum to the same product, by the power slack in the proof.

If the two length powers in level $u$ exist at $B$, (1) is impossible
for large $M$ because their sum is at least one. If the two
susceptibility powers exist and are **different**, with
$\gamma_A>\gamma_B$, one gets (2) on a set of dyadic scales
of positive lower density in the dyadic index, for
each prescribed pair of axes **without** assuming length powers.
This is proved in §4. Neither statement proves that (2) is impossible.

## 2. Thermal sampling at one shape, logarithmic sampling at the other

From [Windows (1)](../width-ratios/windows.md),
$W_A/W_B\gtrsim M^\lambda$ and $W_A\gtrsim M^{\lambda-1}$.
The density of $\pi_A$ in $ds$ is bounded by
$C\sqrt s/[W_A(M^2+s^2)]$. Thus the ranges $s<M^{1/2}$ and
$s>M^2$ together cost $O(M^{-1/4}+M^{-\lambda})$. One doubling
interval $[S,2S]$ has mass at least $c/L$. Put
$$
 h=S/[(M^2+S^2)W_A].
$$
Removing levels with $A_A(s)>L^2h$ there costs $O(L^{-2})$.
Keep the remaining $T_A$. In particular $L^2 h\gtrsim S^{-1/2}$
since $A_A(s)\gtrsim1/\sqrt s$ on the interval.

On $I$, discard $u$ with $A_B(u)<M^{\lambda/2}h$.
Their **logarithmic measure** is $O(M^{\delta-\lambda/2})$.
Indeed $u/(M^2+u^2)\ge M^{-\delta} S/(M^2+S^2)$ there, so their
contribution to $W_B$ is at least their logarithmic measure times
$W_A M^{-\delta-\lambda/2}/2$. At all other levels we have
$$
 g_B(\sqrt u)=\sqrt u A_B(u)\gtrsim M^{\lambda/2-\delta/2}/L^2.
 \tag{3}
$$
This gives a comparison with independent choices at the two shapes.
No lower bound on a Euclidean density of $T_A$ is required.

For $|a-\sqrt s|\le M^\delta$ at $s\in T_A$,
[Shape (11)](../mixed-comparison/shape.md) implies
$A_A(a^2)\le C L^{7/2}M^\delta h$. Therefore
[Probes (4)](../mixed-comparison/probes.md) bounds the supremum
in (2) before multiplying by $M^\delta$ by
$C L^{16} M^\delta h$. For the other shape,
$|b-\sqrt u|\le M^\delta$ implies $b^2/u\to1$ uniformly.
The gain (3) makes this interval short compared with $g_B(\sqrt u)$.

## 3. Large boxes at B

Take $c_0$ equal to half the $c$ in [Escape (1)](escape.md) for
the chosen axes. If (1) fails, the integral of $Q_u(E_u)$ on $I$
is at least $c\log(\sup I/\inf I)/2-O(1)$. Discarding partial
doubling intervals at the ends and the exceptional set of §2 costs
$O(1)$. Thus on some entire doubling interval $[P,2P]$ a set of
logarithmic measure bounded below has $Q_u(E_u)\ge c/4$ and (3).
At each such center let $F$ be the sites with $d(x)\le D$ and
$|x_l|\ge a_0\xi_l$ for $l=i,j$, using the fixed constants of
Escape. Then $Q_u(F,F)\ge c/4$. On the last axis $k$ also impose
$|x_k|\ge c_1 A_B(u)\xi_k$. The loss can be made less than $c/16$:
use $Q_u\lesssim p\otimes p/A_B(u)$ and the plane maximum, with
the lattice error $O(1/g_B(\sqrt u))$. Call the remaining set $F'$.

Use the proof of [Dense §7](dense.md) with $F'$ in place of $H'$.
Here are the adjustments. Use a fixed number $n>128/c$ of
equally spaced centers at $12+(l-1/2)/n$, $1\le l\le n$.
Exclude absolute heights within $1/(3n)$ of the selected center
in length units on any axis. Each pair can be lost for at most
six choices, so some retained set $H$ has $Q_u(H,H)\ge c/8$.
For the positive small dyadic box $U$ at this center, conditional
variance on $H$ gives
$Q_u(U,H)\ge p(U)Q_u(H,H)/(2p(H))\gtrsim1$. The mass $p(U)$ is
bounded below by [Profile (5)](../width-comparison/profile.md).
Fold the partners into the negative orthant by [Mirrors (2)](mirrors.md).
The two selected axes have fixed macroscopic ranges, leaving only
$O(L)$ dyadic boxes in total at one level. Thus some $W$ has
$Q_u(U,-W)\gtrsim L^{-1}$. Use constant subdivisions as fine
as needed for the relative gaps and the interpolation below.
Over the whole doubling interval each length varies by at most six
as in Escape. Hence **across all the levels** the first box and
the two prescribed coordinates of the second have $O(1)$ choices.
There are $O(L)$ choices for the last coordinate. Pigeonholing gives
the fixed boxes and $T_B$ of the stated measure. All side lengths
are $\gtrsim M^{\lambda/2-\delta/2}/L^2$ by (3).

The central weighted peak on this product is at least
$c' m_B(\sqrt u)/L$. Apply [Dense (1)](dense.md) with side exponent
$\kappa=\lambda/3<\lambda/2-\delta/2$ and loss $M^{-\delta}$ to keep a fraction $1-\eta$. This product is in
$\mathscr D$ since the signs are opposite. The elementary size
bounds there hold since $u\le M^{2+\delta}$ and all sites have
size $O(u)$, so in particular the unweighted peak exceeds $M^{-40}$.
Uniformly on this product the weighted oscillation of $R_B$ is at most
$$
 C L^{27/2}m_B(\sqrt u) M^\delta/g_B(\sqrt u)+O(M^{-70})
$$
by the sum of the two nonnegative increments in
[Dense §4](dense.md) and [Persistent (2)](../mixed-comparison/persistent.md).
The aligned part costs at most $Cu L^9$ by
[Contacts (8)](../mixed-comparison/contacts.md). Both errors are
negligible compared to $m_B(\sqrt u) M^{-\delta}/L$ by (3).
Dividing by $b^4\asymp u^2$ gives a lower bound
$c' M^{\lambda/2-\delta}h/L$. This beats the upper bound in §2
times $M^\delta$ with strict power slack. The weights vary by at
most a fixed factor on the product. Even the **raw** entry comparison holds there
after dropping both the geometric weights and the two fourth-power
normalizations. Indeed $b^4/a^4\gtrsim M^{-2\delta}$, so the ratio
still exceeds $c M^{\lambda/2-4\delta}/L^{17}>M^\delta$.

Moreover $T_B$ contains at least $c'\sqrt P/(L M^\delta)$ centers
with disjoint intervals in $\sqrt u$ by covering with intervals
of twice the radius. The $A$ set has at least
$c'M^{\lambda-\delta}/L$ such centers since the thermal density
in $\sqrt s$ is at most $CM^{-\lambda}$ by $g_A\gtrsim1$.

## 4. Difference of susceptibility powers alone

Suppose $\gamma_A>\gamma_B$ exist. By
[Thermal scales §1](../critical-comparison/thermal-scales.md),
$W_J(M)=M^{-1/\gamma_J+o(1)}$. Here we take $p=2$ with the
normalization for the given $J$. Monotonicity squeezes intermediate
$M$ between successive dyadic scales. Fix
$0<\lambda<1/\gamma_B-1/\gamma_A$. The discrepancy holds at
**all** sufficiently large $M$. Also $S=M^{1+o(1)}$ in §2.
Indeed for each $0<\epsilon<1$ the part with $s>M^{1+\epsilon}$
costs at most $2W_A(M^{1+\epsilon})/W_A(M)$ in probability,
and the part with $s<M^{1-\epsilon}$ costs at most
$2M^{-2\epsilon}W_A(M^{1-\epsilon})/W_A(M)$ by kernel comparison.
Both are polynomially small.

For $M=2^n$, call $n$ good if $Q_u(E_u)\ge c/2$ on at least
a fraction $c/4$ of $[M,2M]$ in logarithmic measure. A bad index
gives average mass at most $3c/4$ and all averages are at most
one. By [Escape (1)](escape.md) with fixed lower limit, at least
$cN/4-O(1)$ of the first $N$ indices are good. The doubling
interval lies in $I$ at every sufficiently large good index. Use it directly for §3, bypassing (1). The
selected $s,u$ obey $s/u=M^{o(1)}$. This does not assert
$s/u\to1$.

Finally, in either application, if $I_B(P)=P^{o(1)}$ in
[Strips (7)](strips.md), discard the levels with
$\Theta_B(u)>C I_B(P)$ **before** the box selection, with $C$
large so the discarded log measure is sufficiently small.
One can increase the third coordinate cutoff to
$c_2 \xi_k/I_B(P)$ when this improves it, by [Strips (2)](strips.md).
At those centers all six side lengths then agree with the
corresponding correlation lengths to subpower factors.
No heat estimate is needed for the two prescribed axes.

## 5. Many lower scales at every large $M$

There is a normalized version for every sufficiently large $M$ when
the two susceptibility powers exist and differ in the direction
of §4. Take $c\le1$ from Escape, $\zeta=c/8$, $\delta'=\zeta\lambda/20$.
At least $c'\log M$ dyadic intervals $[P,2P]\subset[M^\zeta,M]$
have good indices, by the preceding count. Keep $T_A$ from §2
common to all of them. Equation (2) holds on each such interval
with $\delta'$ replacing $\delta$ and boxes and $T_B$ chosen
separately there. Here we no longer require $[P,2P]\subset I$.

Indeed put $q_J=1-1/\gamma_J$, so $0\le q_J\le1/2$,
$q_A-q_B>\lambda$ and $h=M^{-q_A+o(1)}$. In a good doubling interval
discard $A_B(u)<P^{-q_B-\lambda/4}$. Its logarithmic measure is
at most $C P W_B(P)P^{-q_B-\lambda/4}=P^{-\lambda/4+o(1)}$.
The remaining levels have $A_B(u)\ge M^{\lambda/2}h$ and
$g_B(\sqrt u)\gtrsim P^{3\lambda/4}\ge M^{3\zeta\lambda/4}$.
The first bound follows from $P\le M$ and the second from
$1/2-q_B>\lambda$. Repeat §3 with side exponent
$\zeta\lambda/3$ and loss $M^{-\delta'}$. The oscillation
relative to the retained lower signal is then bounded by
$C L^{29/2} M^{2\delta'-3\zeta\lambda/4}$, which vanishes.
The aligned part is negligible since $\sqrt u\gtrsim M^{\zeta/2}$
and $g_B(\sqrt u)\gtrsim M^{3\zeta\lambda/4}$. The upper bound
at $A$ uses intervals of radius $M^{\delta'}$ and thus costs
$C L^{16}M^{\delta'}h$. This proves the normalized comparison.
In this last version dropping the fourth-power normalizations
is not justified.

### Using only an upper logarithmic power at $B$

More generally put
$$
 q=\limsup_{P\to\infty}\frac{\log(PW_B(P))}{\log P}.
$$
It lies in $[0,1/2]$. For each $\lambda>0$ take any unbounded set
of $M$ satisfying $M W_A(M)\ge M^{q+2\lambda}$. The same conclusion
of §5 holds at all sufficiently large $M$ in this set, even if
neither susceptibility power has a limit. Indeed $q+2\lambda\le1/2$
and the discrepancy hypothesis with exponent $\lambda$ holds by
comparability of ordinary and reverse widths. Replace $q_B$ in §5 by
$q$. The discarded log measure is bounded above by
$C P^{-\lambda/4+o(1)}$ uniformly for $P\ge M^\zeta$. Now
$$
 h\le 1/(2 M W_A(M))\le M^{-q-2\lambda}/2
$$
by maximizing $S/(M^2+S^2)$, which suffices for the proof.
In particular, ruling out the normalized test of §5 for both
orders of two shapes would give equality of their **upper**
width powers. Equality of upper powers alone would still allow
a discrepancy at a sparse sequence of common scales.
