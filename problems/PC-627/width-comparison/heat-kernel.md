# Diffusive decay of the iterated current kernel

Use the conventions of [Four steps](steps.md). The state space is
$X=\mathbb Z^3\setminus\{0\}$, the speed measure is $\mu(x)=A(x)$, and
$d(x)=\max_i |x_i|/L_i$ with $V=\prod_i L_i$. All constants may depend on the fixed
positive shape $J$. Work at $s=\chi\ge2$. The kernel $P$ takes a fresh pair
of currents with root displacement $x$, conditions on disconnection, then
outputs the displacement between the two sinks in random order. The state
$s$ of the Ising model stays fixed during iteration.

We prove
$$
 \boxed{\qquad
 P^k(x,y)\le \frac{C\,A(y)}{V k^{3/2}}\qquad (k\ge5,\ x,y\in X).
 \qquad}                                                       \tag{1}
$$
The time variable here counts auxiliary experiments. It is unrelated to
the dynamics of the physical spins.

We use reversibility and positivity as an operator on $\ell^2(\mu)$
from [Kernel (1)](../signed-drift/kernel.md). In particular the spectrum
is in $[0,1]$. Put
$$
 \mathcal E(f)=\langle f,(I-P)f\rangle_\mu
   =\tfrac12\sum_{x,y\in X}\mu(x)P(x,y)(f(x)-f(y))^2 .
$$
First, the [fourth-step bound](steps.md) and
[Domination (1)](../thermal-weight/domination.md) give
$$
 P^5(x,y)/A(y)=\sum_z P^4(x,z)P(y,z)/A(z)\le C/V.              \tag{2}
$$
The improvement in $k$ needs a spatial estimate.

## 1. Escape from a fixed central region

For each fixed $R\ge1$,
$$
 \inf_{s\ge2,\ x\in X}P_x\{w:d(w)>R\}\ge c_R>0 .              \tag{3}
$$
Here is a proof allowing arbitrarily small $A(x)$. Use the
[centered matrix](../thermal-weight/domination.md) at roots $0,x$,
with the unconditional row $p=G/s$, conditional ordered sink law $D$,
auxiliary probability $r$, and
$F=(p\otimes r+r\otimes p)/2-D\succeq0$. Since all $p(u)>0$, take
Hilbert vectors $v_u$ with Gram matrix $F_{uz}/(p(u)p(z))$
(by quotient and completion of finite sequences). As $D_{uu}=0$,
$\|v_u\|^2=r(u)/p(u)$. Thus
$$
 D_{uz}=\tfrac12 p(u)p(z)\|v_u-v_z\|^2 .
$$
For any $u,z$, a draw $b\sim p$ is at distance greater than $R$ from
both with probability at least $\eta_R>0$. For example, take three
disjoint intervals of the first coordinate divided by $L_1$, each of
length two, with gaps exceeding $2R$. At least one interval avoids both
forbidden intervals. Each has mass bounded below by [Profile (5)](profile.md)
after restricting the two other coordinates to $[-L_i,L_i]$.
Here and below (5) extends to bounded levels $s\ge2$ by monotonicity of
$G$, strict positivity, and boundedness of the lengths there.
Multiply
$\|v_u-v_z\|^2\le2\|v_u-v_b\|^2+2\|v_b-v_z\|^2$
by the indicator of that event and integrate over three independent
$p$ draws. Since $\sum D=1$, we get $\eta_R\le4P_x\{d>R\}$.

## 2. Comparison outside the central region

On the full lattice let $u=p*p$ and
$$
 Q(x,z)=\tfrac12[u(z-x)+u(z+x)] .
$$
This is the sink displacement law before conditioning. Extend each row
of $P$ by zero at $z=0$. For $x\in X$ the entrywise deficit is
$$
 Q(x,z)-A(x)P(x,z)\ge0,\qquad
 \sum_z[Q(x,z)-A(x)P(x,z)]=1-A(x)\le e^{-d(x)/2}              \tag{4}
$$
by [Domination §3](../thermal-weight/domination.md). By [Profile (5)](profile.md),
$u(w)\ge c_D/V$ for $d(w)\le D$ at any fixed $D$, by restricting one
summand of the convolution to $d\le1$.

Fix $R$ sufficiently large and let $O=\{d>R\}$. If $x,y\in O$ and
$d(x-y)\le4$, then on $d(z-x)\le1$ both $Q(x,z),Q(y,z)$ are at least
$\eta/V$ for a constant $\eta>0$ independent of $R$. The ball has at
least $V$ points. By (4), at most $4Ve^{-R/2}/\eta$ of those points fail
one of the inequalities $A(x)P(x,z),A(y)P(y,z)\ge\eta/(2V)$. Take
$R>2$ with this loss at most $V/2$. Averaging the squared triangle
inequality on the remaining points yields
$$
 |f(x)-f(y)|^2\le C\,[e_f(x)+e_f(y)],\qquad
 e_f(x)=A(x)\sum_zP(x,z)|f(x)-f(z)|^2 .
$$
There are at most $C V$ choices of $y$ for each $x$. Hence
$$
 V^{-1}\sum_{\substack{x,y\in O\\ d(x-y)\le4}}|f(x)-f(y)|^2
 \le C\mathcal E(f).                                           \tag{5}
$$
No path through the missing origin is used.

## 3. An inequality at each integer scale

Write $\|\,\cdot\,\|_j$ for the $\ell^j(\mu)$ norm. For any integer
$l\ge1$ and real $f\in\ell^1(\mu)\cap\ell^2(\mu)$,
$$
 \boxed{\quad \|f\|_2^2\le C l^2\mathcal E(f)
                    +\frac C{V l^3}\|f\|_1^2 .\quad}           \tag{6}
$$
Cover $O$ by the six half-spaces $\{\pm x_i>R L_i\}$ and treat each
separately. Tile such a half-space starting at its boundary with cells of
integer sides $\lceil L_i\rceil$ and group them in cubes of $l^3$ cells.
Each cell has size $N$ between $V$ and $8V$. Within one group, decompose
the unweighted sum of squares into variations within cells, variations
of cell means, and the squared overall mean times the group size.

The first term equals the sum of within-cell ordered pair differences
squared divided by $2N$. The second is at most $C N l^2$ times the sum
of squared differences of adjacent cell means. Indeed the corresponding
inequality on a line of $l$ means follows by telescoping each pair
and applying Cauchy–Schwarz. Apply it successively to the three
coordinates, using Jensen for averages over earlier coordinates.
Each adjacent difference squared is at most the average of the squared
differences over the two cells. All pairs used have $d(x-y)\le4$.
Thus summing the first two terms over groups and half-spaces costs
$C l^2\mathcal E(f)$ by (5). For the last term use the squared
absolute sum on each group divided by $Nl^3$, and sum. On $O$ we have
$\mu\ge1-e^{-R/2}$, so the cost is at most $C\|f\|_1^2/(V l^3)$.

Finally on $X\setminus O$ multiply
$f(x)^2\le2(f(x)-f(y))^2+2f(y)^2$ by $\mu(x)P(x,y)$ and sum over
$y\in O$ and the interior $x$. By (3) and stationarity the interior
squared norm is at most $C_R(\mathcal E(f)+\sum_{y\in O}\mu(y)f(y)^2)$.
This proves (6).

## 4. Iteration

Fix $x\in X$ and put $f_j(y)=P^j(x,y)/\mu(y)$, so that
$f_{j+1}=Pf_j$ and $\|f_j\|_1=1$. Write $a_j=\|f_j\|_2^2$.
By (2), $a_j\le C/V$ for $j\ge5$. The nonnegative spectrum gives
$a_j-a_{j+1}\ge\mathcal E(f_j)$. In (6) choose
$l=\lceil(2C/(Va_j))^{1/3}\rceil$, enlarging $C$ so $l$ is comparable
to $(Va_j)^{-1/3}$. Then
$$
 a_j-a_{j+1}\ge c V^{2/3}a_j^{5/3}.
$$
Convexity gives $a_{j+1}^{-2/3}-a_j^{-2/3}\ge c' V^{2/3}$.
Consequently $a_j\le C/(V j^{3/2})$ for $j\ge5$. For $k\ge10$,
split the steps into two nearly equal parts and apply Cauchy–Schwarz
to the two row densities, using reversibility. For $5\le k<10$ use (2)
and the Markov property. This proves (1).
