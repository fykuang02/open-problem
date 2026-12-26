# PC-15439 · A moving fluctuation threshold for exclusion on a segment

## Result

Write $k/N\to\rho\in(0,1/2]$, $k\le N/2$, $b=p-q>0$, $p+q=1$, and $Nb/\log N\to c\in(0,\infty)$. Define
$$
 d=\left(1-2\rho-\frac{1}{2c}\right)_+,\qquad
 t_*=\frac{c+1/2+\sqrt{(c+1/2)^2-c^2d^2}}{c^2},\qquad
 T=N^2/\log N .
$$
I obtain $d_N(tT)\to\mathbf1_{t<t_*}$ for every fixed $t>0$ other than $t_*$. In particular there is worst-start total-variation cutoff and $t_N(\epsilon)/T\to t_*$ for every fixed $0<\epsilon<1$.

Here $d$ is the distance in units of the segment between the initial height maximum and the nearest part of the equilibrium region with appreciable fluctuations. The two branches meet at $2c(1-2\rho)=1$. Formally sending $\rho$ down to zero recovers the two branches in [Labbé and Lacoin, Conjecture 2](https://arxiv.org/pdf/1805.12213), but the proof uses positive density. The heights, exponential transform and ordered coupling are adapted from that paper, especially Sections 3 and 7 and Appendix A. The new estimates below localize the exponential height noise to the flippable bonds, and control the coupling bracket even in regions of polynomially small particle or hole density.

## 1. Exponential heights

Use indices $0\le x\le N$ and write
$$
 a=\tfrac12\log(p/q),\quad D=\sqrt{pq},\quad \nu=1-2D,\quad
 Z_x=\exp\{a(2\textstyle\sum_{i\le x}\eta_i-x)\}.
$$
A right jump at a peak multiplies $Z_x$ by $e^{-2a}$, a left jump at a valley by $e^{2a}$. Checking 10, 01 and the two flat occupation pairs gives drift
$$
 \mathcal L Z_x=D(Z_{x-1}+Z_{x+1})-Z_x\qquad (0<x<N).
$$
The endpoints are fixed. Let $P_s$ be the transition kernel on the line of the continuous-time walk with rate $D$ in each direction. Let $K_s$ be the same walk killed on hitting 0 or $N$, also discounted by $e^{-\nu s}$. The centered dynamics uses $K_s$. Define
$$
 m=N-k,\quad W=e^{-am},\quad
 B_x=\max(e^{-ax},e^{-a(2m-x)}),\quad b_x=B_x/W=e^{a|x-m|}.
$$
The bottom configuration (particles packed right) has height $B$, and the top, packed left, has $Z^+_x(0)=e^{ak-a|x-k|}$. The equilibrium mean $H$ solves the drift equation with zero right side. Both exponentials in $B$ solve that equation, so comparison at the endpoints gives
$$
 B_x\le H_x\le B_x+W^2/B_x.
$$

For $s\ge0$ define the positive envelope on the line
$$
 U_s(x)=\min_{|\theta|\le a}\exp\{ak+\theta(x-k)+s\psi(\theta)\},
 \qquad\psi(\theta)=2D\cosh\theta-1 .
$$
Each exponential solves the line equation, and $U_0=Z^+(0)$ on the segment. Hence $0\le \mathbb E Z^+_x(s)-H_x\le U_s(x)$ and the top-minus-bottom mean is also bounded by $U_s(x)$. These follow directly by applying $K_s$ to the initial differences and dominating by each exponential. The envelope decreases with time and $\log U_s$ is Lipschitz in space and time with constants $a$ and $\nu$ respectively.

Uniformly for $x/N=r\in[0,1]$ and fixed $t$ with $ct>1$,
$$
 U_{tT}(x)/W=N^{F_t(r)+o(1)},\qquad
 F_t(r)=c-\tfrac12 c^2t-\frac{(r-\rho)^2}{2t}. \tag{1}
$$
Indeed the minimizing tilt solves $2D\sinh\theta=(k-x)/(tT)$ and is interior. Expand $\psi=-\nu+D\theta^2+O(\theta^4)$ and use $\nu\sim b^2/2$.

For a fixed interior $r$, the actual top mean excess has the same exponent. To see the lower bound tilt the walk from $x$ by this $\theta$, changing its two rates to $D e^{\pm\theta}$. Its mean endpoint is $k$. With probability tending to one it stays within $N/(\log N)^{1/4}$ of the straight mean trajectory, by the second-moment maximal inequality for the compensated walk. That tube avoids the endpoints. At a final site $y$ in this tube about $k$ the initial excess $Z^+_y(0)-H_y$ is at least $\tfrac12 e^{ak-a|y-k|}$, by positive density and $k\le m$. Undoing the tilt and discounting multiplies it by $e^{s\psi(\theta)-\theta(y-x)}$. The additional cost relative to $U_s(x)$ is at most a factor $2e^{2a|y-k|}=N^{o(1)}$. This proves the asserted exponent.

## 2. Noise estimate at polynomial accuracy

For any fixed $A>0$ and any sufficiently small fixed $\xi>0$, with probability tending to one simultaneously at all sites and times $0\le s\le AT$, the process started at the top satisfies
$$
 |Z^+_x(s)-\mathbb E Z^+_x(s)|
 \le N^\xi R_s(x),\qquad
 R_s(x)=\frac{U_s(x)+W}{\sqrt N}
           +\sqrt{\frac{B_x U_s(x)}{N}}+\frac{B_x}{N}. \tag{2}
$$
The process started at the bottom has the same bound with $U$ set to zero in $R$. This last convention is valid because its mean stays below $H$.

Here are details including the rare-occupation regions. Write $M_y$ for the compensated jump martingale of $Z_y$. Distinct components have zero cross variation. Their bracket rates are bounded by
$$
 C a^2 Z_y^2\,\mathbf1_{\eta_y\ne\eta_{y+1}}.
$$
Stop at the first violation of (2). At times $u$ up to this stop, using pre-jump values, put
$$
 G_u(y)=W^2+U_u(y)^2+B_y U_u(y)+B_y^2/N .
$$
Then $0\le Z_y^2-B_y^2\le C N^\xi G_u(y)$. Indeed the deterministic excess over $B$ is at most $W^2/B+U$, $G/N\le R^2\le4G/N$ and $BR\le C G$ by elementary products. Use $\xi<1/2$. The same estimates apply with $U=0$ for the bottom.

For fixed observation $(s,x)$ and $0\le u\le s$ write $r=s-u$ and $w_y=e^{-2\nu r}P_r(x,y)^2$. The two estimates needed are
$$
 \begin{aligned}
 \sum_y w_y G_u(y)&\le C G_s(x)/\sqrt{1+r},\\
 \sum_y |w_{y+1}-w_y|G_u(y)&\le
 C G_s(x)\big[(1+r)^{-1}+a(1+r)^{-1/2}\big].
 \end{aligned} \tag{3}
$$
One may sum on the line using the exponential definitions. For every term in $G_u$ use a product of two exponential solutions. For $U$ use the optimizer at $(s,x)$ as an upper bound earlier, for $B$ use the sum of its two exponentials, and for $W$ use the geometric mean of those two (so $W^2$ is their product). Thus the product coefficients at $(s,x)$ sum to at most $C G_s(x)$. For each factor $E$, $e^{-\nu r}P_r(x,y) E_u(y)/E_s(x)$ is the transition mass under its tilt. Uniformly for these tilts the mass is $O((1+r)^{-1/2})$ and its first spatial difference $O((1+r)^{-1})$. Fourier inversion proves this by integrating $e^{-2Dr\cosh\theta(1-\cos k')}$ with factors 1 and $|e^{ik'}-1|$ respectively. Summing the product uses the other mass's unit sum. Differencing the product gives the second bound, including $O(a)$ times the first bound when the exponentials are moved across the difference. The same proof with two sup bounds gives $\sup_y w_yG_u(y)\le C G_s(x)/(1+r)$. Either neighbor shift of $G$ costs at most $e^{2a}$.

To use the activity factor, on $y\le m$ set $L_i=Z_i^2-e^{-2ai}$. For $i=y,y+1$,
$$
 L_i-e^{-2a}L_{i-1}
 = Z_i^2-e^{-2a} Z_{i-1}^2
 \ge c_1 a Z_y^2\eta_i
$$
with an absolute $c_1>0$ for large $N$. Over this half and its one-site extension, $0\le L_i\le C N^\xi G_u(i)$, since the mismatch of the two baselines at the extension is $O(W^2)$. Reflect for $y>m$, using holes and the other exponential. Now sum against $w_y$ and use summation by parts on each half. The factor $1-e^{-2a}$ costs $O(a)$, weight differences use (3), and the finitely many boundary terms cost $C N^\xi G_s(x)/(1+r)$ by the product sup bound in (3). This gives
$$
 \sum_{0<y<N} w_y Z_y^2\mathbf1_{\eta_y\ne\eta_{y+1}}
 \le \frac{C N^\xi}{a}G_s(x)
 \left(\frac1{1+r}+\frac{a}{\sqrt{1+r}}\right). \tag{4}
$$

For fixed $(s,x)$ use the stochastic convolution $\sum_y\int_0^s K_{s-u}(x,y)dM_y(u)$, stopping the integrators. Without stopping this equals the deviation from the deterministic mean by variation of constants. Since $K^2\le w$, integrating (4) bounds its predictable bracket by
$$
 C N^\xi (a\log(2+s)+a^2\sqrt{1+s})G_s(x)
 \le C N^\xi (\log N)^2 R_s(x)^2 .
$$
Each jump has magnitude at most $C a(B_x+U_s(x)+W)\le C\log N\,R_s(x)$. Indeed the stopped pre-jump height is at most $C(B+U+W)$, and multiplying by the discounted kernel transports each of the two exponentials in $B$, and the optimizing exponential for $U$, with tilted masses at most one. A constant $W$ is dominated by $B$.

For a martingale with jumps bounded by $j$ and bracket bounded by $v$, the two-sided tail at $z>0$ is at most $2\exp[-c_2\min(z^2/v,z/j)]$ for a numerical $c_2>0$. For these compensated clocks this follows by exponentiating with either sign and compensating the jump exponential using $e^x-1-x\le x^2$ for $|x|\le1$, then taking tilt $\min(z/(2v),1/j)$. Apply at $z=N^\xi R_s(x)/2$ on a deterministic mesh of step $N^{-10}$ and at all sites. The failure probability is smaller than any inverse polynomial. With probability tending to one no mesh interval contains two jumps of a given chain, by domination by a rate-$N$ Poisson process and a union bound. Before a first violation the jump in an interval costs at most $C\log N\,R$ and the mean varies by at most $C N^{-10}(B+U+W)$ by the drift equation. The envelope changes by at most a relative $O(N^{-10})$. Thus a first violation between mesh times is impossible on this event, proving (2).

## 3. The time and the lower bound

On the closed band $c|r-(1-\rho)|\le1/2$ in $[0,1]$, the maximum of $F_t$ is attained at $r_*=\rho+d$. The equation $F_t(r_*)=-1/2$ on $ct>1$ gives $t_*$ above. In particular $ct_*>1$. For any $t$ just below $t_*$ choose a fixed interior point $r$ strictly in the band with $F_t(r)>-1/2$. Then for $x=\lfloor Nr\rfloor$ the excess $D_x=\mathbb E Z^+_x(tT)-H_x$ satisfies
$$
 D_x\gg W/\sqrt N,\qquad D_x\gg B_x/N
$$
by polynomial factors. Since $D_x=U_{tT}(x) N^{o(1)}$, (2) with sufficiently small $\xi$ gives $Z^+_x>H_x+D_x/2$ with high probability. At equilibrium this event has vanishing probability. In fact start an equilibrium chain between the two extremal chains using the ordered coupling below. For the upper tail at equilibrium one cannot simply use the top chain at this time. Instead run the same sandwich from time zero to a larger fixed multiple of $T$ for which $U/W\le N^{-2}$ everywhere, and use stationarity and (2). This gives the desired comparison and the lower bound by monotonicity of total variation in time.

## 4. Restricting the coupling to the active region

At each bond and each possible height there use mutually independent Poisson clocks indexed by cut, height and direction, at rates $p$ and $q$, shared by configurations at that height. This couples all starts and preserves height order. At equal height an upward flip of the lower path forces the same valley above, and a downward flip of the upper forces the same peak below. Unequal heights differ by at least one jump. Include a stationary chain between the two extremes. Once the extremes agree every start is coupled.

Fix $t_*<t_0<t_1$. There are $\delta>0$ and arbitrarily small $\zeta>0$ such that for $t_0T\le s\le t_1T$ and every site in
$$
 I=\{x:b_x\le N^{1/2+\zeta}\},
 \qquad U_s(x)/W\le N^{-1/2-3\delta}.
$$
This follows from (1) and strict inequality on the limiting band, by compactness and time monotonicity. We can choose $\zeta,\xi>0$ with $\zeta+\xi<\delta/4$ and $\delta<1/10$. On $I$ the height estimate gives with high probability throughout the time interval
$$
 Z_x^\pm\le C B_x,\qquad
 g_x:=\frac{Z_x^+-Z_x^-}{a W}\le N^{1/2+\delta/2} . \tag{5}
$$
Indeed the deterministic gap is at most $U$, and $R_s/W\le C N^{-1/2+\zeta}$ there.

With high probability there is no gap outside $I$ throughout the same times. Here are details for the left side. If there are excluded cuts, let $x_0$ be the largest excluded left cut. Choose the more interior cut $x_1$ with $b_{x_1}\simeq N^{1/2+\zeta/2}$ by rounding. It is separated from $x_0$ by at least a positive constant times $N$ since $aN\sim c\log N$. At every deterministic observation time in the interval the probability the top chain has a particle at or left of $x_1$ is at most
$$
 \frac{W^2/B_{x_1}+U_s(x_1)}{B_{x_1}(e^{2a}-1)}
 \le N^{-\zeta+o(1)}
$$
by the mean bound. Use a grid of spacing $N^2/(\log N)^3$, including the endpoints. If the leftmost particle first reaches the excluded cuts between grid points, the conditional probability that it is still at or left of $x_1$ at the next grid point tends to one. Its right rate is at most $p$ and its left rate is $q$ except for reflection at the left endpoint. It is dominated by a left-reflected walk with rates $p,q$ from that hitting position. The latter has maximal right displacement bounded by the drift over the interval plus twice the maximum absolute compensated displacement of the free walk, by the running-minimum reflection formula. Both are $o(N)$ in probability by the second-moment maximal inequality. The grid has only $O((\log N)^2)$ points, so the hitting probability vanishes. This argument includes already being in the excluded set at the start. The rightmost hole gives the reflected bound on the right, since holes drift to the left. These two exclusions in the top path force equality to the minimal configuration's height on both tails for all paths.

## 5. Equilibrium corners and extinction

Write $\mathcal A=\sum_{x=1}^{N-1}g_x$. It is a nonnegative supermartingale by the linear drift, with the endpoint differences zero. At $s=t_0T$ its sum restricted to $I$ has expectation at most $N^{3/2-3\delta}/(aN)$ by the deterministic gap bound. Thus with high probability $\mathcal A(t_0T)\le N^{3/2-2\delta}$, using the tail exclusion. We next bound its bracket from below.

With high probability at all times under consideration the middle stationary path satisfies, for every interval $J$ of interior cuts,
$$
 |J|\le C\log^2 N\left(\max_{x\in J}b_x^2+
 \sum_{x\in J}b_x^2\,\mathbf1_{\eta_x\ne\eta_{x+1}}\right). \tag{6}
$$
The equilibrium law has weights proportional to $\exp(2a\sum i\eta_i)$ by detailed balance. It is a product of Bernoulli variables with odds proportional to $e^{2a(i-m-1/2)}$ conditioned to have exactly $k$ particles. We detail the centering since conditioning at a slightly wrong fugacity can be expensive.

Let $Q=e^{-2a}$. For odds $z e^{2ai}$ the ratio of probabilities for $j$ and $j-1$ particles is
$$
 z e^{2a(N-j+1)}\frac{1-Q^{N-j+1}}{1-Q^j}.
$$
Indeed the sum of the $j$-fold weight products without $z$ is $e^{aj(2N-j+1)}\prod_{i=1}^j(1-Q^{N-i+1})/(1-Q^i)$, by induction separating the last site. The ratio decreases in $j$. Choose $z$ so it equals one at $k$. Then $z=e^{-2a(m+1)}(1+o(1))$ by positive limiting density. Conditioning costs at most $N+1$ since $k$ is a mode.

Under the product law each corner probability is at least a constant times $b_x^{-2}$. Take alternate cuts in $J$ so that the pairs of sites are disjoint. The independent weighted indicators divided by $b_{\max}^2=\max_J b_x^2$ lie in $[0,1]$ and their sum has mean at least $c_3|J|/b_{\max}^2$. If $|J|\ge b_{\max}^2\log^2 N$, the sum exceeds half its mean except with probability $\exp(-c_4\log^2 N)$ by the exponential Markov bound. For shorter intervals the first term in (6) suffices. A union bound over intervals survives conditioning. It holds throughout the observation times since one may uniformize the stationary chain with a configuration-independent Poisson clock of rate $N$, leaving the equilibrium law invariant at each step. Polynomially many updates suffice with high probability.

Apply the following argument separately to the top and middle and to the middle and bottom. Denote the ordered pair by $Z^h,Z^l$, and let $A'$ be the corresponding sum of normalized differences, bounded by $\mathcal A$. This distinction matters because the stationary path supplies active corners. At any cut where they differ, a jump of either path occurs separately and changes $A'$ in magnitude by at least a constant times $b_x$. Its rate when allowed is bounded below. Thus on a maximal consecutive interval $J$ of strict difference the bracket rate controls the weighted stationary corner sum in (6).

It also controls $b_{\max}^2$ on that interval. At the first cut of $J$ the higher path has a particle and the lower has a hole. At the site just past the last cut the reverse holds. There is a peak of the higher path in $J$. If the maximum is at the left endpoint $i\le m$, take the first such peak. It is within $C'/a$ of $i$, since by (5) the higher path has at most $\log(C)/(2a)$ particles up to any cut at or to the left of $m$, and if $J$ crosses $m$ with $m-i\le C'/a$, all its $b_x$ are bounded by a constant. The peak therefore has $b_x$ comparable to the maximum. When the maximum is at the right endpoint, the higher path has a hole at the site immediately beyond that cut. Apply the argument to $\tilde\eta_i=1-\eta_{N+1-i}$, with $\tilde Z_{N-x}=e^{a(N-2k)} Z_x$. The new center is $k$, the normalized baseline $b_x$ simply reflects, and the order is preserved. This proves the additional bracket bound. Combining the two estimates costs at most a factor two. By (5) and (6), until the first failure of these good conditions or coalescence, the bracket rate satisfies
$$
 \frac{d\langle A'\rangle}{ds}
 \ge c_5\,\frac{A'}{N^{1/2+\delta/2}\log^2 N}. \tag{7}
$$
Here brackets mean those of the compensated martingale part. The sum over intervals uses disjoint sets of cuts.

Finally every jump of $A'$ has magnitude at most $C'' A'$ before absorption. At a differing cut this follows from exponential height spacing. At an equal cut a jump changing the difference requires a neighboring differing cut, and neighboring heights differ by factors $e^{\pm a}$. Also $A'\ge 1$ whenever positive for large $N$ by the minimum height and scale of a single gap. At positive $A'$, since $A'$ has nonpositive drift, Taylor's inequality for $\sqrt{x}$ on jumps from $x$ to $[0,(1+C'')x]$ gives generator at most
$$
 -\frac{c_6}{N^{1/2+\delta/2}\log^2 N\sqrt{A'}} .
$$
Indeed the second-order decrement is at least a constant times the squared jump divided by $x^{3/2}$, including jumps to zero by continuity.

From $t_0T$ stop at coalescence, failure of the good conditions, reaching $M=N^{3/2-\delta}$ for this pair, or $t_1T$, whichever comes first. On the initial event $\mathcal A(t_0T)\le N^{3/2-2\delta}$ the probability of reaching $M$ is at most $N^{-\delta}$ by the supermartingale inequality. The expected stopped duration conditional on any such starting configuration is at most
$$
 C N^{1/2+\delta/2} \log^2 N\,M=o(T)
$$
by integrating the square-root drift and bounding the initial square root by $\sqrt M$. Failure of (5), tail confinement or (6) has unconditional probability tending to zero. Both pairs therefore coalesce by $t_1T$ with high probability. This bounds worst-start total variation by coupling to the stationary middle chain, proving the upper bound for every $t_1>t_*$.

## Verification and limits

[Code](check.py) independently enumerates finite configuration generators, tests the stationary mean, killed evolution, local activity and coupling identities, and checks the optimized exponents on both branches. Run `python -B -I -X utf8 check.py` with NumPy and SciPy. See [output](check_output.txt). These are algebra and normalization checks, not finite-size evidence for cutoff. No claim about the optimal window or cutoff profile is made.

[Levin and Peres](https://arxiv.org/pdf/1608.03633) study small bias, and [Labbé and Lacoin](https://arxiv.org/pdf/1805.12213) treat the two adjacent regimes and explain the remaining logarithmic case. The task here fixes positive limiting density throughout.
