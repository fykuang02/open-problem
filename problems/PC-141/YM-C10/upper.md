# Two frames on each exterior link at the square

## Result and inputs

For the four-dimensional periodic $\mathrm U(N)$ Wilson measure with exponent
$N\beta\mathcal A$, $\mathcal A=\sum_p\operatorname{ReTr}U_p$ counting
each face once, put $u=\mathbb E\operatorname{Re}\operatorname{tr}U_p$
where $\operatorname{tr}=\operatorname{Tr}/N$. At $\beta=10$ and side
$L\ge16$ the following strict upper bounds hold on both parities.

| Minimum rank | Upper bound |
|---:|---:|
| 3 | 0.974962 |
| 4 | 0.974947 |
| 6 | 0.974936 |
| 8 | 0.974932 |
| 10 | 0.974930 |
| 12 | 0.974929 |
| 16 | 0.974928 |
| 32 | 0.974927 |

In particular the joint upper limit as $N,L\to\infty$ and
$\beta\to10$ is **strictly below 0.974927**. The margins and continuity
argument are given below.

We use Jinchen He's transported scores, signed grouping, phase test
and all-spectrum quadratic in [#15438, upper.md](https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/upper.md).
That argument gives $0.97496$ at rank at least eight.
[The subsequent joint test](https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/endpoint.md)
gives $0.974955$. Here each of the 24 links leaving the four
vertices of the distinguished square has two independent *coefficients*
for the same link variable. The corresponding forces are correlated.
We include every mixed term, in particular the six faces for each
same-link pair. We also use a signed lower bound, new six-edge tests,
and products of root mean squares.

## 1. Mixed terms for two frames

Order the distinct geometric links of a stencil with the edges
of the distinguished loop $W$ first, in traversal order. On each
oriented link $e$ permit frames $F$ from the loop base to the tail,
using only strictly earlier geometric links. On the distinguished
loop take only the prefix frame at each edge. For each slot $i=(e,F)$
write $D_i^a$ for differentiation along
$U_e\mapsto F^*e^{itH_a} F U_e$, with $\{H_a\}$ an ordinary-trace
orthonormal Hermitian basis. Define $V_i$ by
$\operatorname{Tr}(H_a V_i)=-D_i^a\mathcal A$.
For real weights $c_i$ summing to one on the distinguished loop
only, put $S=\beta\sum_i c_i V_i$. Each derivative is Haar divergence
free by conditioning on the remaining links. Since all exterior
derivatives kill functions of $W$ and each prefix derivative gives
the same left variation of $W$, integration by parts gives
$$
 \mathbb E\operatorname{tr}(SJ)=\mathbb E\mathcal D J,
 \qquad
 \mathcal D J=N^{-2}\sum_a
 \left.\frac{d}{dt}\operatorname{Tr}\big(H_a J(e^{itH_a} W)\big)\right|_{t=0}.
$$

In the covariance of two forces, integrate by parts on the later
geometric link. This leaves the earlier frame unchanged. For two
slots on one link both frames are independent of that link. Thus
the calculation of the mixed second derivative holds with both
frames fixed. For distinct links, the fixed-frame mixed derivatives
commute, so one may use either slot first in the face enumeration.
Choose a face traversal starting along the first slot $i=(e,F)$.
Cut before $e$ and just before the second slot $j=(e',G)$ if
traversed forward, just after it if traversed backward. The sign
$\sigma$ is $+1$ or $-1$, respectively. With the arcs denoted by
$v,w$, take $A=FvG^*$ and $B=GwF^*$. The mixed contribution before
the basis sum is $\sigma\operatorname{ReTr}(H_a A H_a B)$.
When the two links coincide, use the same orientation in both
slots, sign $+1$, empty $v$ and full face $w$. Indeed the derivative
of the first force inserts $G^*iH_a G$ immediately before $U_e$,
giving $A=FG^*$ and $B=GwF^*$. No independence of the forces is
used.

The basis sum uses $\sum_a H_a A H_a=\operatorname{Tr}(A)I$.
The diagonal terms contribute six equal face means. Consequently
$$
 \mathbb E\operatorname{tr} S^2
 = \beta\left[6u\sum_i c_i^2
 +\sum_{i<j}\sum_{f\ni e_i,e_j}2\sigma c_i c_j
    \mathbb E\operatorname{Re}(\operatorname{tr}A\,\operatorname{tr}B)\right].
 \tag{1}
$$

For the new slots the second frame is $W^{-1}F$.
The prefix and complementary transports end at the same vertex.
They involve only edges of $W$ and so satisfy the strict dependency
condition even though both slots refer to one exterior link.

## 2. A signed affine majorant

Write $a=\operatorname{tr}A$, $b=\operatorname{tr}B$ before any
word reduction. Since $AB$ is a conjugated plaquette, matrix
Cauchy–Schwarz after subtracting scalar projections gives
$$
 |\operatorname{tr}(AB)-ab|\le\sqrt{(1-|a|^2)(1-|b|^2)}
 \le1-|ab|.
$$
Using both $|ab|\ge\operatorname{Re}(ab)$ and
$|ab|\ge-\operatorname{Re}(ab)$ yields
$$
 (u-1)/2\le\mathbb E\operatorname{Re}(ab)\le(u+1)/2.
 \tag{2}
$$
After cyclic backtrack deletion, an empty word gives exactly $u$.
Group all other pairs by joint lattice symmetry and simultaneous
reversal. In particular the two traces retain their relative
positions. At $\beta=10$, denote the total linear coefficient of
$u$ from the diagonal and empty words by $g$ and the other signed
coefficients by $t_{AB}$. The first score bound is
$$
 B_0(u)=\tfrac12\sum |t_{AB}|+
          \left(g+\tfrac12\sum t_{AB}\right)u.
$$

For a second bound we retain the lower half of (2) on negative
coefficients. For positive coefficients we use $R_A R_B$ where
$R_W$ bounds $(\mathbb E|\operatorname{tr}W|^2)^{1/2}$.
Specifically, if a loop has a score bound $B$, and $N\ge n$, take
$$
 R_W=\min\left(1,\sqrt{(B+2/n^2)/(1+B)}\right).
 \tag{3}
$$
To recall the phase test (U6), set $C=\operatorname{Re}W$,
$T=\operatorname{Im}W$, $x=\operatorname{tr} C$, $y=\operatorname{tr}T$
and $J=xT-yC$. Then $\mathcal D J=x^2+y^2-N^{-2}$, since the
derivatives on the two scalar traces give
$-N^{-2}\operatorname{tr}(C^2+T^2)$. Also
$J^2+(xC+yT)^2=(x^2+y^2)I$. Taking traces, expectations and
Cauchy–Schwarz yields $(z-N^{-2})^2\le Bz(1-z)$ for
$z=\mathbb E(x^2+y^2)$, which implies (3).

We first certify $u<0.9753$ by the square test below with $B_0$.
For $W$ equal to the square or one of the three six-edge words,
the checker uses its own stencil value $B_0(0.9753)$ with positive
slope. For a remaining word of length $l$ with distinct geometric
edges, use its prefix stencil with weights $1/l$ and bound the
individual signed face contributions by one. This gives
$B=10(6l+\sum_f m_f(m_f-1))/l^2$ where $m_f$ counts the word's
edges in face $f$. For repeated links without a separate score
take $R_W=1$. The final affine majorant is
$$
 B_1(u)=gu+\sum_{t_{AB}<0}t_{AB}(u-1)/2+
                     \sum_{t_{AB}>0}t_{AB} R_A R_B .
$$

## 3. The square test

We give the details of He's (U3)–(U5) to specify the polynomial
checks. For a candidate cutoff $b$ write $t=C-bI$, $\delta=x-b$,
$v=\operatorname{tr}t^2$, $k=\operatorname{tr}t^3$, $h=1-b^2$,
$p=1/4$, $q=3/32$, $j=b+ph/2$, $r=j/h$. Now test
$J=T(I-pt+qt^2)$. Differentiating powers gives
$\mathcal D(\operatorname{Im} W^m)=
\operatorname{Re}\sum_{a=0}^{m-1}\operatorname{tr}W^a\operatorname{tr}W^{m-a}$.
It follows that
$$
 \mathcal D(Tt)=-h/2+2b\delta+v+\delta^2/2-y^2/2,
 \qquad
 \mathcal D(Tt^2)=-h\delta+2bv+k+b\delta^2+\delta v
                         -y\operatorname{tr}(tT).
$$
For two independent draws $X,Y$ from the spectrum of $t$ at a
fixed configuration, $k-\delta v=\mathbb E[(X-Y)^2(X+Y)]/2
\le2(1-b)(v-\delta^2)$. Substitute this lower bound on $\delta v$,
then use $\delta^2\le v$ since its coefficient is $q(2-b)-p/2\le0$.
Completing the square in $y$ and applying
$(\operatorname{tr}(tT))^2\le\operatorname{tr}(t^2T^2)$ yields
$$
 \mathcal D J\ge j+(1-2bp-qh)\delta+\operatorname{tr}(t^2 K(t)),
 \quad K(z)=-3p/2+3bq+2qz-\frac{q^2}{2p}(1-(b+z)^2).
$$
Define $H$ by
$$
 (1-(b+z)^2)(1-pz+qz^2)^2=h-(2b+2ph)z-z^2H(z).
$$
The verifier checks that $(2rK+r^2H)(1-b-s)>0$ for $s\ge0$
by the discriminant of the terms of degree at most two and the
nonnegative higher coefficients. Thus $\mathbb E\operatorname{tr}
(S-rJ)^2\ge0$ implies
$$
 B_i(u)\ge j^2/h+
 \left[2r(1-2bp-qh)+r^2(2b+2ph)\right]\,(u-b).
$$
For each listed $b$, the affine upper bound has strictly smaller
slope and the margin $j^2/h-B_i(b)$ is positive. This excludes
$u\ge b$. At $n=32$, $b=0.974927$ the margin exceeds $0.000082395$.

For nearby $\beta$ the raw score coefficients and the simple word
bounds acquire the factor $\beta/10$. The same finite lists of
classes and rank floors work, taking the square roots in (3)
before any numerical rounding. All upper bounds and slopes are
continuous in $\beta$, so both strict tests persist with uniform
positive margins on a neighborhood of ten. The last affine
comparison gives a positive separation from the cutoff itself
by dividing the margin by the difference in slopes, which has a
finite uniform upper bound there. This proves the strict joint
claim.

## 4. Reproduction

Run `python -I -B upper.py` beside [fork_weights.txt](fork_weights.txt)
and compare with [upper_output.txt](upper_output.txt).
The four integer rows have denominator $10^9$. The first three
use radius three and contours $(1,1,2,-1,-1,-2)$,
$(1,2,-1,3,-2,-3)$ and $(1,2,3,-1,-2,-3)$ in that order.
The last uses radius six around $(1,2,-1,-2)$ with the additional
24 slots appended in original link order. This file order only
indexes weights. The analytic dependency order is on geometric
links. The checker verifies every frame using that order.

The enumeration uses [He’s breadth-first convention](https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/upper_check.py).
Start at the successive loop vertices, use neighbors
$+1,-1,\dots,+4,-4$, and retain all internal edges. The shorter
tail frame wins with first encounter resolving ties. Sort added
links by frame length, tail and signed direction. Both reduced
traces rotate to a common vertex, followed by one shared signed
permutation and optional simultaneous inversion. All incident
faces fit inside the checked coordinate spans, ensuring exact
torus incidences. The extra simple-loop estimates also check
their one-step collars.

The coefficients were sought by floating-point L-BFGS-B with
smoothed absolute values, using [He’s sixth weight block](https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/upper_weights.txt)
as the initial square stencil. The six-edge searches started
from uniform loop weights. The proof only uses the resulting
integer witnesses and exact rational arithmetic. Square roots
are bounded upwards by integer square root at scale $10^{12}$
plus one unit. Deleting the 24 additional weights while keeping
the other coefficients fixed fails to certify even $0.974955$
in the rank-32 test. This control does not assert optimality.
