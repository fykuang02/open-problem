# Five-site concentration at any logarithmic power implies a fixed three-site core

## Result

In [Xiaotian Li's proposal #17962](https://github.com/OpenRSI-Foundation/physics-commons/issues/17962) use the line walk with local times $L_n(i)=1+\#\{0\le j\le n:X_j=i\}$, choosing neighbours proportionally to $w(L_n(i))$. Take any positive nondecreasing $w(k)\sim k/\ell(k)$, where
$$
 \ell(x)=\exp(\log x/\log\log x)
$$
for large $x$. Write $R_n(S)$ for the number of visits outside $S$ through time $n$. Set $W(k)=\sum_{j=1}^{k-1}1/w(j)$, with linear interpolation, and $f(x)=W^{-1}(W(x)/2)$.

**Partial result.** Almost surely the following two statements hold.

1. If some integer $x$ and some $a>0$ satisfy
$$
 R_n([x-2,x+2])=O(n/(\log n)^a), \tag{1}
$$
then one of the three consecutive triples in that interval has outside count $o(n)$. No lower density assumption on any of the five sites is required. More precisely, the share of $x+1$ among visits to $x\pm1$ converges to $0,1/2$ or $1$. In the middle case the occupation fractions on $x-1,x,x+1$ converge to $1/4,1/2,1/4$, with $O(n/(\log n)^b)$ outside visits for some $b>0$.
2. Unconditionally, even allowing a different set at each time,
$$
 \min_{|S|=3} R_n(S) \ge (2-o(1)) f(n/2),
 \qquad f(u)=u(\log u)^{-\log 2+o(1)}. \tag{2}
$$

[Basdevant, Schapira and Singh, p. 79](https://math.univ-lyon1.fr/~schapira/articlespdf/sublinVRRW.pdf#page=5) conjecture the three-site occupation phenomenon. [Qin, Theorem 1.1 and (4)](https://arxiv.org/pdf/2612.44698#page=3) proves recurrence. The present estimates distinguish the size of leakage from infinite recurrence. The missing step is proving (1) or otherwise establishing almost sure concentration. A positive lower bound on the probability of (1) is also not claimed.

## 1. Clocks and estimates

Use natural logarithms and put $H(u)=\log\log u$ for large $u$. Direct comparison with an integral and differentiation of $\ell H$ give
$$
 W(u)\sim \ell(u) H(u),\qquad
 \frac{W(u/(\log u)^d)}{W(u)}\to e^{-d},\qquad
 \frac{W(\lambda u)-W(u)}{\ell(u)}\to\log\lambda . \tag{3}
$$
Indeed $(\ell H)'=(\ell/u)(1-1/H+1/\log u)$ and the change in $\log\ell$ when $\log u$ decreases by $dH(u)$ tends to $-d$. The last limit follows by summation on a constant-ratio interval, uniformly for $\lambda$ in compact subsets of $(0,\infty)$. These arguments need no bound on the relative error in $w$ beyond $o(1)$. Squeezing with $d$ on both sides of $\log 2$ gives the scale of $f$ in (2), and $\ell(f(u))/\ell(u)\to1/2$.

For a directed edge $i\to j$ write
$$
 Y_{ij}(n)=\sum_{k<n}\frac{\mathbf1_{\{X_k=i,X_{k+1}=j\}}}{w(L_k(j))}.
$$
All arrivals to $j$ give $W(L_n(j))=\sum_{i\sim j}Y_{ij}(n)+O(1)$ (the initial visit). For each fixed $i$ the two outgoing clocks both equal
$$
 Z_i(n)=\sum_{k<n:X_k=i}\frac1{w(L_k(i-1))+w(L_k(i+1))}
$$
up to bounded errors almost surely. Each difference is a martingale with expected total squared increments bounded by $\sum_j w(j)^{-2}<\infty$, by comparison to the uncentred increments whose nonzero terms use distinct arrival counts. In particular, clocks on the two outgoing edges can be exchanged at bounded cost, also on any interval of times. Ordinary unweighted directed counts differ from their predictable sums by $o(n)$ simultaneously at all fixed edges, by bounded increments and the martingale strong law.

For (2) we also use a simultaneous estimate across space. For the difference of the two outgoing clocks the actual increments $\xi$ have conditional mean zero, $|\xi|\le1/w(1)$ and $\sum\xi^2\le2\sum_j w(j)^{-2}$ deterministically. For either sign and $\lambda=w(1)/2$, the product of $1\pm\lambda\xi$ has mean one and log at least $\pm\lambda\sum\xi-\lambda^2\sum\xi^2$. Markov's inequality, a union bound over $|i|\le n+4$, and Borel–Cantelli give a uniform $O(\log n)$ error there. More distant clocks vanish.

We repeatedly use this elementary estimate for a nondecreasing count $F(u)=O(u/(\log u)^a)$:
$$
 \sum_{k\le n}\frac{F(k)-F(k-1)}{w(\max(1,\lfloor\gamma k\rfloor))}
 =o(\ell(n))\quad(\gamma>0). \tag{4}
$$
On a dyadic block $[u,2u]$ the cost is $O(\ell(u)/(\log u)^a)$. Up to $\sqrt n$ the sum is $O(W(2\sqrt n))=o(\ell(n))$ by (3) and the explicit $\ell$. Above $\sqrt n$ it is $O(W(2n)/(\log n)^a)=o(\ell(n))$, since $\ell(u)$ is comparable to $W(2u)-W(u)$ for large $u$. The same sum for $F=o(u)$ is $o(W(n))$ by the same block argument. Finite initial terms have no effect.

## 2. A lower bound for arbitrary triples

Suppose a sequence of times and triples has $R=R_n(S)=O(f(n/2))$, since larger ratios need no bound. Two parity classes have visit counts $n/2+O(1)$ each. If the triple is consecutive with centre $x$, then $L_n(x)=n/2+O(R+1)$. Exchanging clocks at $x\pm1$ gives
$$
 W(L_n(x-2))+W(L_n(x+2))\ge W(L_n(x))-O(\log n).
$$
Both exterior sites contribute to $R$.

If the triple has one internal edge $x,x+1$ and an isolated site, each visit to the latter except possibly the first requires a preceding outside visit. Thus both edge endpoints have local times $n/2+O(R+1)$ by parity. Both $x-1$ and $x+2$ lie outside the triple. The contribution of $x-1\to x$ is at most $W(L_n(x-1))$ because there are at most $L_n(x-1)-1$ such arrivals and the weights are nondecreasing. Exchanging the other incoming clock $x+1\to x$ at $x+1$ gives
$$
 W(L_n(x-1))+W(L_n(x+2))\ge W(L_n(x))-O(\log n).
$$
No internal edge at all would require $R\ge n/2$.

By concavity of $W$ the two left sides are bounded above by $2W((R+2)/2)$. The right sides equal $W(n/2)+o(\ell(n))$ up to a lower bound of this order, by (3) and $\log n=o(\ell(n))$. If $R\le 2(1-\varepsilon)f(n/2)$ for fixed $\varepsilon>0$ along a subsequence, the last limit in (3) at $f(n/2)$ yields a deficit of order $\ell(n)$, impossible. This proves (2).

## 3. The centre cannot have arbitrarily small density under (1)

Translate $x$ to zero for notation only. At time $n$ denote the five local times from left to right by
$$
 (D,B,m,A,C)=(L_n(-2),L_n(-1),L_n(0),L_n(1),L_n(2)).
$$
The initial site after translation need not be zero. Put $F(n)=R_n([-2,2])$. Work on the event (1). By parity,
$$
 A+B=n/2+o(n),\qquad m+C+D=n/2+o(n).
$$
The clock $Z_0$ is at least $W(\max(A,B))-W(F(n)+1)-O(1)$: at site 1, for example, the contribution from $2\to1$ is bounded by $W(L_n(3))+O(1)$ by exchange at 2. Thus $\liminf Z_0/W(n)\ge1-e^{-a}>0$ by (3). If $m=o(n)$ along the whole trajectory, the denominator of $Z_0$ is at least $w(\lfloor k/5\rfloor)$ at all large times $k$ by the first parity relation, so the $o(u)$ version of (4) gives a contradiction. Hence $\limsup m/n>0$.

The exact useful comparison is
$$
 W(C)-W(m)=Y_{3,2}-Y_{-1,0}+O(1). \tag{5}
$$
It follows by exchange at 1. Its mirror holds on the left. Fix $K>1$ large enough that arbitrarily late times have $\max(C,D)/m\le K$. We show that, starting at any sufficiently late such time, this maximum cannot reach $2K$. Until the first crossing, $m\ge c_K n$ by parity, including the crossing up to bounded rounding errors. If the right side crosses, take $s$ the last time with $C/m\le K$ before the first crossing time $t$. Throughout that interval $C\ge c'_K n$, with at most a unit adjustment at $s$. Hence $Y_{3,2}$ gains at most $o(\ell(t))$ by (4), since departures from 3 are charged to $F$. The other clock in (5) has nonnegative increments. The left side at $s$ is at most $(\log K+o(1))\ell(s)$ by (3), and at $t$ it is at least $(\log(2K)+o(1))\ell(t)$. This is impossible since $\ell$ is eventually increasing. The left crossing is identical. Thus
$$
 \liminf m/n>0. \tag{6}
$$

## 4. Macroscopic limits whenever both odd sites have positive shares

We claim that for each fixed $\eta>0$, as $n\to\infty$ through times with $A,B\ge\eta n$,
$$
 C+D=o(n),\qquad m=n/2+o(n). \tag{7}
$$
Take any such subsequence and further extract a uniformly converging subsequence of the five linearly interpolated local times at times $ns$, divided by $n$, on $0\le s\le1$. This uses the common Lipschitz bound. For this paragraph $m,A,B,C,D$ denote the limiting functions. On $s>0$ we have $A+B=m+C+D=s/2$ and $m\ge c s$. The directed counts across each edge in opposite directions differ by at most one. The unweighted martingale estimates of Section 1, applied to departures from 0 and 1 and using negligible arrivals from 3, give almost everywhere
$$
 \frac{A}{A+B}m'=\frac m{m+C}A',\qquad C'=\frac C{m+C}A',
$$
and likewise with $A,C$ replaced by $B,D$. Indeed on every $[\epsilon,1]$ transition probabilities at these origins converge uniformly to the displayed fractions because denominators have a positive macroscopic lower bound. The convergence $w(\lfloor nz\rfloor)/w(n)\to z$ is uniform for bounded nonnegative $z$ by monotonicity, regular variation and truncating arguments below 1 to 1. The compensator sums therefore converge to integrals against the limiting local-time measures. The martingale $o(n)$ errors are uniform up to time $n$ by taking the maximum of their partial sums divided by $n$.

In particular $m'$ is bounded below by a positive constant since $m'=m A'/(m+C)+m B'/(m+D)$ and $A'+B'=1/2$. On compact subintervals of $(0,1]$ each of $A,B,C,D$ solves a scalar equation $y'=g(s)y$ with bounded coefficient by the displayed relations. Thus $A,B$ are strictly positive there by the choice of subsequence, and $C,D$ are each positive everywhere or identically zero. For positive variables we can differentiate in $\log m$ to get
$$
 \frac{d\log C}{d\log m}=\frac A{A+B},\quad
 \frac{d\log D}{d\log m}=\frac B{A+B},\quad
 \frac{d\log(A/B)}{d\log m}=\frac{C-D}{A+B}.
$$
If both $C,D$ are positive then $CD/m$ is constant, yet tends to zero as $s\downarrow0$. If $C>0$ and $D=0$, then $C/m$ is nonincreasing forward and hence bounded below by a positive constant. Also $m/(A+B)\ge 2c$ by (6), so the last equation forces $A/B\to0$ as $s\downarrow0$. But $d\log(C/m)/d\log m=-B/(A+B)\le-1/2$ near zero, contradicting $C/m=O(1)$. The mirror case is identical. This proves (7) by subsequence compactness.

## 5. Controlling accumulation over many scales

The estimate (7) alone could allow slow drift. Fix small $\eta>0$ and work on intervals of integers $[s,t]$ throughout which $A_k,B_k\ge\eta k$. For all sufficiently large $s$, we first show that on every full doubling $[u,2u]$ inside such an interval,
$$
 \frac{C_{2u}}{2u}\le\kappa\frac{C_u}{u}+O((\log u)^{-b}),\qquad
 \frac{D_{2u}}{2u}\le\kappa\frac{D_u}{u}+O((\log u)^{-b}) \tag{8}
$$
for some $\kappa\in(1/2,1)$ and $b>0$. Subscripts here denote time.

In the doubling, the gain of $Y_{-1,0}$ is at least $c_\eta\ell(u)$ for some positive $c_\eta$. Indeed by (7) the number of departures from 0 is $u/2+o(u)$, their probabilities to go left are uniformly bounded below by a positive constant, and the ordinary martingale error is $o(u)$. Reverse crossings have the same count up to a bounded error, and each has weight at least $1/w(2u+2)$. By (3) and (7) the gain of $W(m)$ is $(\log 2+o(1))\ell(u)$. Thus the gain of $Y_{1,0}$ is at most $(\log 2-c_\eta+o(1))\ell(u)$, after reducing $c_\eta$ if needed.

Choose $b>0$ small and $\kappa<1$ close enough to one that
$$
 e^{-b}\log(2\kappa)>\log 2-c_\eta.
$$
Suppose $C_{2u}\ge u/(\log u)^b$ and $C_{2u}>2\kappa C_u$. Look only at the final segment starting when $C$ reaches $\lceil C_{2u}/(2\kappa)\rceil$. On this segment $Y_{3,2}$ gains at most
$$
 \frac{F(2u)+1}{w(\lfloor u/(2(\log u)^b)\rfloor)}=O(\ell(u)(\log u)^{b-a}).
$$
Choose also $b<a$. By exchange at 1, the gain of $W(C)$ on the segment is then at most $(\log 2-c_\eta+o(1))\ell(u)$. By (3) it is at least $(e^{-b}\log(2\kappa)+o(1))\ell(u)$, using $\ell(C_{2u})\ge(e^{-b}+o(1))\ell(u)$. This contradiction gives (8) on the right. The same proof works on the left with common constants.

On a doubling, including a final partial one, the gain of $Y_{2,1}$ is at most
$$
 O\big(\ell(u)(C_u/u+(\log u)^{-b})\big). \tag{9}
$$
For a full doubling use (8) and $A_k\ge\eta k$. For a partial block ending at $v\le2u$, the gain of $Y_{1,0}$ is bounded by the gain of $W(m)$, at most $(\log 2+o(1))\ell(u)$. In the final-segment argument replace $C_{2u}$ by $C_v$ and $2\kappa$ by a fixed $J>2$ satisfying $e^{-b}\log J>\log 2$. If $C_v\ge u/(\log u)^b$ and $C_v>J C_u$, the starting level is at least $u/(J(\log u)^b)$, so the contribution of $Y_{3,2}$ remains $O(\ell(u)(\log u)^{b-a})$. This gives $C_v\le J C_u+O(u/(\log u)^b)$ as required in (9). The mirror bound holds for $Y_{-2,-1}$.

Iterating (8) at $u_j=2^j s$ gives
$$
 C_{u_j}/u_j,\ D_{u_j}/u_j
 \le \kappa^j (C_s+D_s)/s+O((\log u_j)^{-b}).
$$
Indeed the geometric convolution has this order by splitting at $j/2$ and using $\log u_j=\log s+j\log 2$. In summing (9), the first term costs $o(\ell(t))$ by (7) at $s$, monotonicity of $\ell$ and the geometric series. The other term costs $o(\ell(t))$ by the dyadic estimate in (4) with exponent $b$. Since the contributions from 0 to $A,B$ differ by a bounded amount, this proves
$$
 (W(A_t)-W(B_t))-(W(A_s)-W(B_s))=o(\ell(t)) \tag{10}
$$
uniformly on the stated intervals as $s\to\infty$.

## 6. Selecting one triple

The ratio $r_n=A_n/(A_n+B_n)$ has steps tending to zero. If it had distinct lower and upper limits, choose two interior levels strictly between them on the same side of $1/2$. There would be arbitrarily late traversals staying between the levels up to vanishing overshoots and moving from the level nearer $1/2$ to the farther one. Such intervals have both odd counts at least $\eta n$ for a fixed $\eta>0$. By (3),
$$
 W(A_n)-W(B_n)=\ell(n)\big(\log(r_n/(1-r_n))+o(1)\big)
$$
there. The absolute difference at the end exceeds that at the start by at least a fixed multiple of $\ell(t)$, contradicting (10).

If the limit is interior then (10), by fixing an arbitrarily late start and taking the end to infinity, forces $W(A_t)-W(B_t)=o(\ell(t))$. Formally, its normalized limsup in absolute value is bounded by the supremum of the normalized errors in (10) over intervals starting no earlier than the fixed start, which tends to zero as the start increases. Hence the limit is $1/2$. Estimates (7)–(9) and the partial-block bound on $C_v,D_v$ give the claimed central profile and rate. If $r_n\to1$ then $B=o(n)$ and $D\le B+F(n)+O(1)=o(n)$ by counting arrivals from its two neighbours. The triple $0,1,2$ works. For $r_n\to0$ the reflected triple works. Translating back proves the result. The probability-one clock estimates apply simultaneously to all integer centres and one may take rational positive exponents below any witness in (1).

Run **python check.py** for checks of the finite clock inequalities, the limiting differential identities and contraction margins. The checks are not evidence for hypothesis (1).

## Research record

[PC-91704](https://openrsi.foundation/openrsi-physics/commons/p/PC-091704/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact clock comparisons for 51,200 path-centre pairs, 625 rational limiting profiles and sample margins for both full and partial doublings.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
