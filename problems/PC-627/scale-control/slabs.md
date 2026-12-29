# One reflecting plane and critical correlations along the axes

Fix the zero-field Ising model on $\mathbb Z^3$ with one log-weight term
$\beta J_i\sigma_z\sigma_{z+e_i}$ per bond and $J_i>0$. At a subcritical
susceptibility $s$ use the row $G_s$, lengths $\xi_i$, plane sums
$S_i(m)=\sum_{x_i=m}G_s(x)$ and $B_i=S_i(0)$ of
[Planes](../fixed-ratios/planes.md). Put
$$
 g_{i,s}(k)=G_s(k e_i),\qquad
 H_{i,s}(r)=\sum_{0\le k\le r}(k+1)g_{i,s}(k).
$$
Replace $s$ by $c$ for the critical free row. All constants below can
depend on the fixed shape $J$. We work at large $s$.

For **each** direction, uniformly in the integer $1\le n\le\xi_i$,
$$
 \boxed{\qquad n\le C B_i H_{i,s}(n),\qquad
             \xi_i^2\le C s H_{i,s}(\xi_i).\qquad}                \tag{1}
$$
In particular, for
$$
 a_i=\liminf_{k\to\infty}\frac{-\log g_{i,c}(k)}{\log k}
$$
we have
$$
 \boxed{\quad
 \limsup_{s\to\infty}\frac{\log\xi_i}{\log s}
       \le \frac{1}{\min(2,a_i)},\qquad
 \min_i a_i\le \frac32 .
 \quad}                                                         \tag{2}
$$
The last bound holds for every axis that attains the longest length
along an unbounded sequence of levels. It is a statement about a lower
logarithmic envelope, without any isotropy or exponent assumption.

**Joint bound.** In fact $1\le a_i\le71/27$ and the harmonic mean of
the three $a_i$ is at most $3/2$. Write $D=\sum_i1/a_i$. Then
$$
 D\ge2,\qquad
 D=2\ \Longrightarrow\
 \xi_i=s^{1/a_i+o(1)},\quad
 G_c(x)=\big(\max_i |x_i|^{a_i}\big)^{-1+o(1)}
 \quad (|x|\to\infty\text{ for the row}).
$$
In this equality case the thermal susceptibility, critical isotherm,
spontaneous magnetization and directional length powers exist and are
$1,3,1/2,1/a_i$, respectively. Sections 4–5 give the argument.
We do not know if equality occurs. Section 3 also gives a lower
bound for a weighted axial square sum that retains the aspect ratios
at all intermediate scales. Section 6 extends the sum to anisotropic
weights, even at a subcritical final level.

## 1. A cut in a half-space

Suppress $i,s$ and write $x_i$ for the height. Let $\theta$ reflect in
the site plane $P$ at height $n$. We adapt the reflected current argument of
[Duminil-Copin and Panis, Lemmas 2.3–2.5 and (2.28)](https://arxiv.org/pdf/2404.05700#page=10).
Here we use only this one plane. The mass of the row on the far side
provides the lower bound for the cut.

Indeed for any finite $D\subset\{x_i<n\}$ containing zero,
$$
 c_0\le \frac1s\sum_{m\ge n}S(m)
 \le \sum_{\substack{x\in D,\ y\notin D\\x\sim y}}G_D(0,x).
 \tag{3}
$$
The first inequality uses $S(m)\ge B e^{-m/\xi}/2$, $s\le3B\xi$
and $n\le\xi$. The second is [the Simon–Lieb cut (2)](../fixed-ratios/current.md)
summed over endpoints above or on $P$, dropping the $\tanh$ factors and
bounding the row from each exit by $s$. Its first-exit proof works on
every such $D$.

Take a large finite free box $\Lambda$ symmetric about $P$. In a sourceless
current fold the upper edges onto the lower half, keeping edges on $P$
separate. Let $U$ consist of the sites strictly below $P$ not connected
to $P$ in the folded multigraph. We record the finite estimates
$$
 \Pr(0\notin U)=G_\Lambda(0,\theta 0),\qquad
 \mathbb E\big[\mathbf1_{\{0,x\in U,\ y\notin U\}}G_U(0,x)\big]
 \le [G_\Lambda(0,x)-G_\Lambda(0,\theta x)]G_\Lambda(y,\theta y)
 \tag{4}
$$
for $x$ below $P$, $y\sim x$ in $\Lambda$. Pairs repeated at the same
site have correlation one. The integrand is zero off the event.

Here are details to specify the use of the reflected switch with unequal
couplings. Given the folded multiplicities, label copies and color them
by the original half. Both colors have the same edge weight since
reflection preserves each bond orientation. The factorials in current
weights give equal weights to the color assignments with the prescribed
parities. On connection of a site $v$ below $P$ to $P$, interchange
colors along a path selected using only the folded multigraph, ending
at its first visit to $P$. In the unfolded graph this toggles the
sources at $v,\theta v$ and leaves the other parities unchanged.
In the switched ensemble with sources $v,\theta v$, connection to $P$
is forced. This gives the first formula, also with zero replaced by any
$v$. The argument applies on reflection-symmetric induced subgraphs as
well.

Given $U$, the current on $U\cup\theta U$ has the free sourceless law
there, since all crossing multiplicities are zero and the remaining
connection requirements are on the complement. Thus inserting
$G_U(0,x)$ on this event replaces the source set by $0,x$ while
keeping the original vacuum partition sum in the denominator.
With these sources, on $0\in U$ the folded component of zero contains
$x$ by parity. Expose this component together with its reflection.
For $y$ outside it, the remaining current is sourceless on the
complement. Its probability of connecting $y$ to $P$ is at most
$G_\Lambda(y,\theta y)$ by the first switch and Griffiths, including
the value one on $P$. For $y$ inside the exposed component the event
fails. The total weight with sources $0,x$ on $0\in U$, divided by the
vacuum sum, is $G_\Lambda(0,x)-G_\Lambda(0,\theta x)$. In fact the
excluded weight switches at $x$ to sources $0,\theta x$, which force
connection to $P$. Here the two lower sources either both connect to
$P$ or neither does, by parity. This also covers $x=0$. This proves
(4), the half-space form of the cited finite bound.

Use (3) with $D=U\cap[-R,R]^3$ on $0\in U$, taking $\Lambda$ large
enough to contain the cube and its neighbours. The terms exiting the
cube cost at most $6\sum_{\|x\|_\infty=R}G_s(x)$ by Griffiths.
For exits into the complement of $U$, enlarge $D$ to $U$ in the
correlation and apply (4). The left side after taking expectation is
at least $c_0(1-g(2n))$, bounded below by a positive constant by finite
energy. First exhaust $\Lambda$ at fixed $R$, then let $R\to\infty$.
The shell term vanishes by summability. Extending the remaining sums
uses $G_s(x)\ge G_s(\theta x)$ for $x$ below $P$ by coordinate
monotonicity. For $h=n-x_i\ge1$, $G_s(y-\theta y)\le g(2h-2)$.
Summing the transverse coordinates gives
$$
 c\le \sum_{h\ge1}[S(|n-h|)-S(n+h)]g(2h-2).                   \tag{5}
$$

## 2. The axial moment

For $1\le h\le n/2$, the bracket in (5) is at most $4Bh/n$.
Indeed $S(l)-S(l+1)$ is nonnegative and nonincreasing for $l\ge0$
by log-convexity, hence at most $B/(l+1)$. Sum $2h$ differences.
For $h>n/2$ and $n\ge4$ the last factor is at most
$g(\lfloor n/2\rfloor)$. The sum of all the brackets equals
$S(0)+2\sum_{l=1}^{n-1}S(l)+S(n)$ by cancellation, at most $2nB$.
Since $H(n)\ge c n^2 g(\lfloor n/2\rfloor)$ and the small-$h$ indices
$2h-2$ are distinct, (5) gives $1\le CBH(n)/n$.
For $n<4$ use $B,H(n)\ge1$. Taking $n=\lfloor\xi\rfloor$ and using
$B\le s/\xi$ gives (1).

For another finite-level consequence, the axial mass satisfies
$$
 \sum_{0\le k\le r}g_{i,s}(k)\le C\log(2+r).
 \tag{6}
$$
Indeed apply [the infrared bound](../fixed-ratios/thermal.md) to the
variance of the spin sum on a segment of $N=2r+2$ sites, divided by
$N$, for integral $r$. The triangular overlaps dominate half the
left side. Integrating $C/|p|^2$ in the two transverse frequencies
costs at most $C\log(2\pi/|p_i|)$, and the remaining squared geometric
sum divided by $N$ is bounded by $C\min(N,1/(N p_i^2))$. Splitting
at $1/N$ proves (6). In particular $a_i\ge1$ by monotonicity and
passage to criticality at fixed $r$.

For $k\ge1$, split $H_{i,s}(\xi_i)$ at $k$. By (6) and monotonicity it
is at most $C k\log(2+k)+C\xi_i^2 g_{i,s}(k)$. Hence for some $b,c>0$
$$
 k\log(2+k)\le b\,\xi_i^2/s
       \quad\Longrightarrow\quad G_s(k e_i)\ge c/s .            \tag{7}
$$
This improves on the order $s/(\xi_1\xi_2\xi_3)$ from the
[box profile (5)](../width-comparison/profile.md) in a regime with
$\xi_1\xi_2\xi_3\gg s^2$ at the indicated distances. We do not assert
that any shape realizes such a regime.

## 3. Critical decay and unequal lengths

For any $0<a<\min(2,a_i)$, $H_{i,c}(r)\le C_a r^{2-a}$ for
$r\ge1$. Since $H_{i,s}\le H_{i,c}$, (1) implies $\xi_i^a\le C_a s$,
proving the first bound of (2). When $a_i\ge2$ this and
$\xi_i\gtrsim\sqrt{s}$ give logarithmic power $1/2$. If
$H_{i,c}(\infty)<\infty$, (1) gives $\xi_i\asymp\sqrt{s}$.

At any large level where $i$ attains $Z=\max_j\xi_j$, put
$n=\lfloor Z\rfloor$. Write $V=\xi_1\xi_2\xi_3$. By the
[box profile (5)](../width-comparison/profile.md) and (1),
$$
 g_{i,c}(n)\ge c s/V\ge c' s/n^3,\qquad
 H_{i,c}(n)\ge c n^2/s,\qquad
 n\,g_{i,c}(n)H_{i,c}(n)\ge c' Z^3/V\ge c'.                     \tag{8}
$$
If $a_i>3/2$, take $3/2<a<\min(2,a_i)$. The last product is
$O(n^{3-2a})$, which rules out an unbounded sequence of such levels.
At least one axis attains the maximum along an unbounded sequence.
This proves (2). By continuity and divergence of $Z$, for every large
integer $k$ choose any level $s_k$ with $Z(s_k)=k$. Order the three
lengths as $Z\ge Y\ge X$. Put $Q_k=k^3/V(s_k)=k^2/(Y(s_k)X(s_k))$,
so $Q_k\ge k/X(s_k)\ge1$. For $g_*(k)=\max_i g_{i,c}(k)$ and
$H_*(n)=\sum_{k=0}^n(k+1)g_*(k)$ we obtain, at all large $n$,
$$
 \begin{aligned}
 n\,g_*(n)H_*(n)&\ge c Q_n,\qquad
 H_*(n)^2\ge c\sum_{k=k_0}^n Q_k,\\
 \sum_{k=1}^n k^2 g_*(k)^2&\ge c\sum_{k=k_0}^n Q_k/k
                              \ge c'\log n .
 \end{aligned}                                                   \tag{9}
$$
The second assertion follows by differencing $H_*^2$, whose increments
are at least $(k+1)g_*(k)H_*(k)$. For the third, sum
$Q_k/k\le C k g_*(k)H_*(k)/k$ and use Cauchy–Schwarz with
the factors $k g_*(k)$ and $H_*(k)/k$. The latter squared sum is at
most $C\sum_{k=0}^n(k+1)^2 g_*(k)^2$ by Hardy's inequality. Directly,
for $b_l=(l+1)g_*(l)$ bound $(\sum_{l=0}^k b_l)^2$ by
$C\sqrt{k+1}\sum_{l=0}^k\sqrt{l+1}\,b_l^2$ and sum in $k$ first.
For example an $O(\log n)$ upper bound on the square sum forces the
logarithmic fraction of scales with $Z(s_k)/X(s_k)\ge u$ to be
$O(1/u)$, uniformly in the selected levels. This is a weighted axial
estimate. Comparison with the full bubble would need additional control
of transverse correlations.

Finally let $Z\ge Y\ge X$ order the lengths at a level with $Y=n$,
which exists for each large integer $n$. By
[Growth (G1)](../layer-comparison/growth.md), $s\ge c ZY^{5/49}$.
For each of the two axes of lengths at least $Y$, the same box
profile gives $g_{i,c}(n)\ge c s/(ZYX)\ge c n^{-93/49}$.
Thus at least two fixed axes have $a_i\le93/49$, with no claim that
the ordering is independent of scale. The same growth estimate gives
$ZY\le C s^{49/27}$, since $(ZY)^{(1+5/49)/2}\le ZY^{5/49}$.
At a level with $X=n$ all three axes therefore satisfy
$$
 g_{i,c}(n)\ge c\,s/(nZY)\ge c'\,s^{-22/27}/n
            \ge c'' n^{-71/27},
$$
where $X\gtrsim\sqrt{s}$ by [Planes §5](../fixed-ratios/planes.md).
Continuity and divergence of $X$ give this bound for every large
integer $n$. This verifies finiteness of all three $a_i$.

## 4. A joint constraint and its equality case

Let $b_i=\min(2,a_i)$, $a_*=\max_i a_i$ and $D_b=\sum_i1/b_i$.
For every subsequential limit $r$ of the vector
$(\log\xi_i/\log s)_i$ as $s\to\infty$ we have
$$
 \frac12\le r_i\le\frac1{b_i},\qquad
 1+\max_i a_i r_i\le\sum_i r_i .                                \tag{10}
$$
The first bounds use (2) and the infrared lower bound on the lengths.
For the second we only need a small rectangle. Here is a direct
argument independent of the extrapolation to larger boxes in the
profile proof. For $X$ of law $G_s/s$, the chance that
$|X_i|<\xi_i/64$ is at most $(1+\xi_i/32)B_i/s\le 1/\xi_i+1/32$.
The chance of $|X_i|>6\xi_i$ is at most $2e^{-6}$ by the geometric
plane tail. For large $s$ all three coordinates simultaneously lie
between these cutoffs with probability at least $1/2$. There are at
most $13^3 V$ such sites. By coordinate monotonicity a single site
of mass at least $1/(2\cdot13^3 V)$ gives
$g_{i,c}(\lfloor\xi_i/64\rfloor)\ge c s/V$ for all $i$.
Compare with the eventual upper bound
$g_{i,c}(n)\le n^{-a_i+\epsilon}$, take logarithms and then let
$\epsilon\downarrow0$. The same argument applies simultaneously to
all three axes along the common subsequence. Such limits exist along
subsequences by boundedness.

Set $t=\max_i b_i r_i\le1$. Then
$$
 1+t\le\sum_i r_i\le t D_b,\qquad
 1+a_*/2\le\sum_i r_i\le D_b .
$$
Consequently $D_b\ge2$. If two $a_i$ were at least two and one
strictly greater than two, then $D_b\le 2$ since every $a_i\ge1$,
contradicting $1+a_*/2\le D_b$. If
$a_*>2$, subtract $1/2-1/a_*$ from the second bound on $D_b$.
Together the cases give
$$
 \boxed{\quad D=\sum_i\frac1{a_i}
 \ \ge\ 2+\frac{(a_*-1)(a_*-2)_+}{2a_*} .\quad}                \tag{11}
$$
If $D=2$, then $a_*\le2$, $D_b=2$ and $1+t\le2t$ forces $t=1$.
Equality in $\sum r_i\le tD_b$ gives every $r_i=1/a_i$. Since this
holds for every subsequential limit,
$$
 \xi_i=s^{1/a_i+o(1)},\qquad V=s^{2+o(1)} .                     \tag{12}
$$

Write $R(x)=\max_i |x_i|^{a_i}$. In general the critical row satisfies
$G_c(x)\le R(x)^{-1+o(1)}$ as $|x|\to\infty$, by coordinate
monotonicity and the eventual upper bound on the maximizing axis.
When $D=2$, take $s=R(x)^{1+\epsilon}$ for arbitrary fixed
$\epsilon>0$. By (12) the point $x$ lies inside the correlation box
for all sufficiently large $R(x)$. The box profile gives
$G_c(x)\ge c s/V=R(x)^{-1-\epsilon+o(1)}$. Sending $\epsilon$ to zero
proves the claimed two-sided logarithmic law, including existence of
each axial decay power.

The lattice count of $R(x)\le u$ has order $u^D$ for $u\ge1$.
Thus for $N(v)=\#\{x:G_c(x)\ge v\}$,
$$
 \limsup_{v\downarrow0}\frac{\log N(v)}{\log(1/v)}\le D,
 \qquad N(v)=v^{-2+o(1)}\ \text{if }D=2 .
$$
By [Field counts, Theorems 1 and 2](../layer-comparison/field-counts.md)
we obtain $\delta_+\le 2D-1$ and $\gamma_+\le D-1$. At equality
$D=2$ the same results give $\delta=3$, $\gamma=1$ and
$\beta_{\rm mag}=1/2$. Combining $\gamma=1$ with (12) yields the
thermal length powers $\nu_i=1/a_i$.

## 5. Bounded amplitudes at the equality threshold

Suppose in addition to $D=2$ that $g_{i,c}(n)\le C n^{-a_i}$ for all
three axes and $n\ge1$. Then
$$
 \xi_i\asymp s^{1/a_i},\qquad V\asymp s^2,\qquad
 G_c(x)\asymp (1+R(x))^{-1}.                                    \tag{13}
$$
Indeed put $u_i=\xi_i^{a_i}$. For $a_i<2$, (1) and
$H_{i,c}(\xi_i)\le C\xi_i^{2-a_i}$ give $u_i\le Cs$. For every $i$
the profile and the assumed axial bound give $u_i\le C V/s$.
There can be at most one axis with $a_i=2$ by §3. If present,
the other two lengths have product at most $C s^{3/2}$ by $D=2$,
so $\xi_i^2\le C V/s\le C\xi_i\sqrt{s}$, giving $u_i\le Cs$ there too.

With $u=\max_i u_i$ we now have $csu\le V=\prod_i u_i^{1/a_i}\le u^2$
and $u\le Cs$. Hence $u\asymp s$ and $V\asymp s^2$, which forces all
$u_i\asymp s$. Taking $s$ a sufficiently large fixed multiple of
$1+R(x)$ in the profile gives the lower row bound in (13).
The upper follows from monotonicity. These conclusions depend on the
stated hypotheses. Whether different fixed positive shapes have equal
critical powers remains open.

## 6. Summing on anisotropic scales

Choose any fixed trial powers $1\le p_i\le2$ with
$\sum_i 1/p_i=2$. They need not be decay exponents. Set
$$
 T(u)=\max_i \xi_i(u)^{p_i},\qquad
 N_{ij}=\lfloor 2^{j/p_i}\rfloor,\qquad p_*=\max_i p_i .
$$
At a subcritical final level $s$, take any sufficiently large integer
$m\le\lfloor\log_2 T(s)\rfloor$. For the critical row take any
sufficiently large $m$, writing $g_{i,c}$ in place of $g_{i,s}$ below.
Without assuming equality in (11), we obtain
$$
 \boxed{\quad
 \sum_i\sum_{k=1}^{N_{im}} k^{2p_i-1}g_{i,s}(k)^2
 \ \ge\ c\sum_{j=j_0}^m w_j Q_j^{(p)}
 \ \ge\
 \begin{cases}
 c' m,&p_*<2,\\
 c'\log m,&p_*=2 .
 \end{cases}
 \quad}                                                         \tag{14}
$$
Here $w_j=1$ if $p_*<2$ and $w_j=1/j$ otherwise. For each $j$ choose
any level $u_j\le s$ with $T(u_j)=2^j$ and put
$Q_j^{(p)}=2^{2j}/V(u_j)$. In the critical case choose the levels on
the whole subcritical interval. Continuity and monotonicity ensure
these choices, also for $2^m=T(s)$. The constant $j_0$ is chosen large
enough that the levels are in the range of (1) and the box profile,
since all lengths are bounded on bounded level intervals. The constants
may depend on the trial powers and $J$. As
$\xi_i(u_j)\le 2^{j/p_i}$, the sum of reciprocal powers gives
$V(u_j)\le 2^{2j}$, so $Q_j^{(p)}\ge1$.

For an axis $i$ attaining $T(u_j)$, $n=N_{ij}$ satisfies
$2^{j/p_i}/2\le n\le\xi_i(u_j)=2^{j/p_i}$. By the box profile,
(1) and monotonicity in the level,
$$
 g_{i,s}(n)\ge c u_j/V(u_j),\qquad
 H_{i,s}(n)\ge c\,\xi_i(u_j)^2/u_j .
$$
The second inequality uses the integer cutoff in the definition of
$H$, so $H_{i,u_j}(n)=H_{i,u_j}(\xi_i(u_j))$. Thus with
$$
 A_{ij}=N_{ij}^{p_i}g_{i,s}(N_{ij}),\qquad
 B_{ij}=N_{ij}^{p_i-2}H_{i,s}(N_{ij}),
$$
at least one axis at each $j\ge j_0$ satisfies
$A_{ij}B_{ij}\ge c Q_j^{(p)}$. Indeed
$n^{2p_i-2}\xi_i(u_j)^2\ge c\,2^{2j}$. The axis may change with $j$.

For $l\ge1$ write $I_{il}=\{k:N_{i,l-1}<k\le N_{il}\}$ and let
$$
 d_{il}^2=\sum_{k\in I_{il}} k^{2p_i-1}g_{i,s}(k)^2,\qquad
 d_{i0}=1+g_{i,s}(1).
$$
At all $j\ge j_0$, $A_{ij}\le C d_{ij}$ since the shell has at
least $c N_{ij}$ sites, each at least $N_{ij}/2$, and $g$ decreases
weakly. The count follows from
$N_{ij}-N_{i,j-1}\ge(1-2^{-1/p_i})2^{j/p_i}-1$.
By Cauchy–Schwarz,
$$
 \sum_{k\in I_{il}}(k+1)g_{i,s}(k)
 \le C d_{il}\left(\sum_{k\in I_{il}} k^{3-2p_i}\right)^{1/2}
 \le C d_{il}\,2^{l(2-p_i)/p_i}.
$$
For $p_i=2$ the sum of $1/k$ over the shell is bounded. The term
$d_{i0}$ covers $k=0,1$. Consequently
$$
 B_{ij}\le C\sum_{l=0}^j 2^{-(j-l)(2-p_i)/p_i}\,d_{il}.          \tag{15}
$$
For $p_i<2$ the kernel is summable, so
$\sum_{j=j_0}^m B_{ij}^2\le C\sum_{l=0}^m d_{il}^2$ by Young's
inequality. For $p_i=2$, the elementary Hardy estimate proved after
(9) gives $\sum_{j=j_0}^m(B_{ij}/j)^2\le C\sum_{l=0}^m d_{il}^2$.
Thus in both cases Cauchy–Schwarz gives
$$
 \sum_{j=j_0}^m w_j Q_j^{(p)}
 \le C\sum_i\sum_{j=j_0}^m A_{ij}w_j B_{ij}
 \le C'\sum_i\sum_{l=0}^m d_{il}^2 .
$$
Since $g_{i,s}(1)$ is uniformly positive at the levels used here,
the initial terms are absorbed by the $k=1$ terms of (14). This
proves (14) including the last full dyadic scale.

A related first-moment bound is
$$
 \sum_i\sum_{k=1}^{N_{im}} k^{p_i-1} g_{i,s}(k)
 \ \ge\ c\begin{cases}
 m,&p_*<2,\\
 \sqrt m,&p_*=2 .
 \end{cases}                                                    \tag{16}
$$
Indeed replace $d_{il}$ for $l\ge1$ by the sum of
$k^{p_i-1}g_{i,s}(k)$ over $I_{il}$. The same bound on $A_{ij}$ and
(15) hold by the shell sizes and $k^{2-p_i}\le2^{l(2-p_i)/p_i}$.
Write $D_0=\sum_i\sum_{l=0}^m d_{il}$.
Over $j_0\le j\le m$ the sum of $A_{ij}$ over both indices is
$O(D_0)$, and that of $B_{ij}$ is $O(D_0)$ for $p_*<2$ or $O(mD_0)$
otherwise. Apply Cauchy–Schwarz to
$c m\le\sum_{i,j}\sqrt{A_{ij}B_{ij}}$ on these indices to obtain
(16). Both estimates are for weighted axial sums, with no comparison
to correlations away from the axes required in the summation.

### Improved bounds when a trial power equals two

Assume $p_*=2$. Let $E_m$ and $F_m$ be the left sides of (14) and
(16), respectively. Set
$$
 I=\{i:p_i<2\},\qquad \alpha=\sum_{i\in I}1/p_i,\qquad
 \tau=(2-\alpha)/\alpha .
$$
Since $\sum_i1/p_i=2$, we have $\alpha=3/2$ for one endpoint axis
and $\alpha=1$ for two. In particular $I$ is nonempty and $\tau>0$.
We claim
$$
 \boxed{\qquad E_m\ge c m^{\alpha/2},\qquad
 F_m\ge c m^{1/2+\alpha/4} .\qquad}                             \tag{17}
$$
Thus in the case of one endpoint axis the powers are $3/4$ and $7/8$.

Abbreviate $Q_j^{(p)}$ to $Q_j$. The proof of (14) and the last
Cauchy–Schwarz estimate for (16), retaining
$\sqrt{Q_j}\le C\sum_i\sqrt{A_{ij}B_{ij}}$, give
$$
 \sum_{j=j_0}^m Q_j/m\le C E_m,\qquad
 \sum_{j=j_0}^m \sqrt{Q_j/m}\le C F_m .                        \tag{18}
$$
We now obtain estimates in the other direction of variation of $Q_j$.
At level $u_j$ put
$$
 h_j=\max_{i\in I}\frac{\xi_i(u_j)^{p_i}}{2^j}\in(0,1].
$$
The product representation
$Q_j=\prod_i(2^j/\xi_i(u_j)^{p_i})^{1/p_i}$ gives
$Q_j\ge h_j^{-\alpha}$, since the omitted factors are at least one.
Choose a maximizing $i=i(j)\in I$ and write
$$
 r=\xi_i(u_j),\qquad l=l(j)=\lfloor\log_2(r^{p_i})\rfloor,\qquad
 l'=\min(l+1,m).
$$
Increase the fixed $j_0$ if necessary so all these $l$ are large enough
for the shell estimates above. This is possible since all lengths
diverge as $u_j\to\infty$. We have $l\le j\le m$ and
$$
 N_{il}\le\lfloor r\rfloor\le N_{il'},\qquad
 N_{il}\asymp N_{il'}\asymp r .
$$
Indeed if $l=m$, then $r^{p_i}=2^m$ and both cutoffs equal
$\lfloor r\rfloor$. Thus the profile at $N_{il}$ and (1) at $r$
give, using monotonicity from $u_j$ to the final level,
$$
 A_{il}B_{il'}\ge
 c\,r^{p_i}\frac{u_j}{V(u_j)}\,r^{p_i-2}\frac{r^2}{u_j}
 =c Q_j h_j^2 .
$$
Consequently
$$
 Q_j^{-\tau}\le h_j^{2-\alpha}\le Q_jh_j^2
                  \le C A_{il}B_{il'}.                         \tag{19}
$$

Several $j$ can select the same pair $(i,l)$. For that pair
$2^{l-j}\le h_j<2^{l+1-j}$. If $j_1$ is its smallest selected index,
then for either $q=1$ or $q=1/2$ the sum over these indices satisfies
$$
 \sum_{j:\,(i(j),l(j))=(i,l)} Q_j^{-q\tau}
 \le \sum_{j\ge j_1}2^{q(2-\alpha)(l+1-j)}
 \le C h_{j_1}^{q(2-\alpha)}
 \le C'(A_{il}B_{il'})^q .
$$
The geometric decay uses $\alpha<2$. Each $l'$ occurs for at most two
distinct $l$ at fixed $i$. On the selected axes $p_i<2$, so (15)
has a summable kernel. For $q=1$, Cauchy–Schwarz over $(i,l)$ and
the square-sum estimates on $A,B$ therefore give
$\sum_j Q_j^{-\tau}\le C E_m$. For $q=1/2$, use the first-moment
version of (15) from (16). Both $\sum_{i,l}A_{il}$ and
$\sum_{i,l}B_{il'}$ over the selected pairs are bounded by $C F_m$.
Cauchy–Schwarz now gives $\sum_j Q_j^{-\tau/2}\le C F_m$.

Combine these estimates with (18). For $q=1,1/2$, each
$(Q_j/m)^q+Q_j^{-q\tau}$ is at least $m^{-q\tau/(1+\tau)}$,
by splitting at $Q_j=m^{1/(1+\tau)}$. Summing from $j_0$ through
$m$ yields (17) since $1/(1+\tau)=\alpha/2$.
