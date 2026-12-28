# Four steps of the displacement chain

At fixed susceptibility $s\ge2$ use $p=G/s$, the three lengths
$L_i=\max(1,\xi_i)$, their product $V$, the disconnection probability
$A(x)$ and the conditional displacement law $P_x$ of [Profile](profile.md).
On $\mathbb Z^3\setminus\{0\}$ apply the transition $P(x,y)=P_x(y)$
repeatedly, with fresh currents and sinks at each step. The shape $J$
and the level $s$ stay fixed. Constants can depend on $J$.

For every starting displacement $x\ne0$ and every set $E$ of $k$ nonzero
displacements with $1\le k\le V$,
$$
\begin{aligned}
 P^2_x(E)&\le C(k/V)^{2/3},\\
 P^3_x(E)&\le C(k/V)\big[1+\log(V/k)\big],\\
 \sup_{w\ne0}P^4_x(w)&\le C/V .
\end{aligned}                                                     \tag{1}
$$
In particular the third step has maximum mass $O((1+\log V)/V)$.
The fourth step removes the logarithm even if the length ratios are
unbounded. The last inequality persists for any larger number of steps
by averaging rows.

## 1. An unconditioned convolution

Order the lengths as $\ell\le m\le n$, so $V=\ell mn$. Write
$u=p*p$ on the full lattice. The sinks before conditioning have
independent offsets with law $p$, which is even. Dropping the
disconnection event in the numerator gives
$$
 P_x(w)\le\frac{u(w-x)+u(w+x)}{2A(x)},\qquad
 \sum_{y\ne0}\frac{P_x(y)}{A(y)}\le C.                          \tag{2}
$$
The second inequality is [Domination (1)](../thermal-weight/domination.md).
It also holds for $P^r_x$ at every integer $r\ge1$ by averaging.
For $u$ the [bubble bound](../fixed-ratios/thermal.md) gives
$$
 \|u\|_\infty\le\|p\|_2^2\le C/(sn).
$$
When all $\xi_i<1$ use $\|p\|_\infty=1/s$ directly.

For a nonnegative summable sequence $f$, let $f^*(j)$ be its $j$th
largest value. By [Profile (8)](profile.md),
$p^*(j)\le C V^{-1/3}j^{-2/3}$. Separate $p$ into its $k$ largest entries
and its remainder. In $p*p$, terms involving the first part place at
most $2C^2(k/V)^{2/3}$ on any $k$ sites by applying the set bound twice,
once to translated sets. The convolution of two remainders has maximum
at most $\sum_{j>k}p^*(j)^2\le C V^{-2/3}k^{-1/3}$. Thus
$u(E)\le C(k/V)^{2/3}$ for any $k$ sites. By (2), the same two bounds
on the maximum and on sets hold for $P^r_x$ for every $r\ge2$. Indeed
average translated copies of $u$ with weights of total mass at most
$\sum_y P^{r-1}_x(y)/A(y)$. This proves the first line of (1).

In particular, both $u$ and any such $P^r_x$ have rearrangement bounded by
$$
 C b_j,\qquad
 b_j=\min\{(sn)^{-1},V^{-2/3}j^{-1/3},j^{-1}\}.                  \tag{3}
$$
The last bound uses probability normalization. For
$v_E(y)=(2k)^{-1}\sum_{w\in E}[u(w-y)+u(w+y)]$, the same estimates hold
by averaging translates and reflections. The maximum is also at most
$C V^{-2/3}k^{-1/3}$ by the set bound for $u$.

## 2. The reciprocal weight

Write $d(y)=\max_i |y_i|/L_i$. By
[Domination §3](../thermal-weight/domination.md), $1/A(y)\le 1+2/d(y)$
off zero. The number of nonzero points with $d(y)\le t$ is at most
$$
 \prod_i(1+2t L_i)-1\le C(nt+mn t^2+Vt^3).
$$
Thus the $j$th largest value of $1/d$ is at most
$C[n/j+(mn/j)^{1/2}+(V/j)^{1/3}]$. The first two terms account for
points on axes and coordinate planes. Their contribution is bounded by
$$
 \sum_{1\le j\le V} b_j^2\big[n/j+(mn/j)^{1/2}\big]\le C/V.     \tag{4}
$$
Indeed, the first term costs at most $(sn)^{-2}n(1+\log V)$.
For the second use
$b_j^2\le (sn)^{-1/2}(V^{-2/3}j^{-1/3})^{3/2}$.
After multiplying by $V$, the two costs together are bounded by
$$
 C\left(\frac{\ell m}{s^2}+\sqrt{m/s}\right)(1+\log V)\le C,
$$
using $n\le C s^{25/26}$ from [Planes (4)](../fixed-ratios/planes.md).
Monotonicity covers the bounded levels before that estimate applies.

## 3. The last two convolutions

By (2), for $r=2,3$ we have
$$
 \frac{P^{r+1}_x(E)}k
 \le \sum_{y\ne0}P^r_x(y)\,v_E(y)\,[1+2/d(y)] .                 \tag{5}
$$
Bound the sum by multiplying the decreasing rearrangements term by term.
This follows by integrating indicators of superlevel sets, whose
intersection has size bounded by the smallest of their sizes.
For $j>V$ the last factor is bounded and the first two factors are
at most $1/j$, giving $O(1/V)$. For $j\le V$ use (4) for the two
lower-dimensional terms and absorb $1$ into $(V/j)^{1/3}$.

When $r=2$ the remaining contribution is at most
$$
 C\sum_{j\le V}
 (V^{-2/3}j^{-1/3})(V^{-2/3}\max(j,k)^{-1/3})(V/j)^{1/3}
 \le \frac{C}{V}\big[1+\log(V/k)\big].
$$
Here the sum through $k$ uses $\sum_{j\le k}j^{-2/3}\le3k^{1/3}$.
This proves the second line of (1), hence
$(P^3_x)^*(j)\le C[1+\log(V/j)]/V$ for $j\le V$.
When $r=3$ use this new bound in the remaining contribution with $k=1$.
It is at most
$$
 \frac{C}{V^2}\sum_{j\le V}[1+\log(V/j)](V/j)^{2/3}
 \le \frac{C}{V}\int_0^1(1-\log t)t^{-2/3}\,dt=\frac{12C}{V}.
$$
This proves (1).
