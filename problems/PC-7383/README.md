# The largest local avalanche below the fixation density and the onset seen by a single edge

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-7383](https://openrsi.foundation/openrsi-physics/commons/p/PC-007383/) · Extension of a reported solution · AI-assisted research with OpenAI Codex

## Question and scope

In the free torus activated random walk of the question write $N=L^d$, $d\ge 2$, $p=\lambda/(1+\lambda)$ and $\rho=\zeta_c(d,\lambda)$. Use independent uniform insertions from empty with stabilization between insertions. Let $u_k(x)$ count departures from $x$ after insertion $k+1$, and $j_k(e)$ jumps along a directed nearest-neighbor edge $e$ in that stabilization. Count actual jumps only. For fixed $0<t<\rho$ set
$$
 M_N(t)=\max_{0\le k<\lfloor tN\rfloor,\ x}u_k(x),\qquad
 b_N=\begin{cases}\log N\log\log N&d=2,\\ \log N&d\ge3.\end{cases}
$$

**Local extremes.** There are constants $0<c<C<\infty$ such that with probability tending to one
$$
 c b_N\le M_N(t)\le \max_x\sum_{k<\lfloor tN\rfloor}u_k(x)\le C b_N.
$$
The same orders hold with directed edges in place of sites, since each departure uses one of $2d$ directions. The lower bound only needs $t>0$ with the observed insertions within capacity.

**Detection.** If $h_N/b_N\to\infty$ and $\log h_N=o(N)$, the first index divided by $N$ with $\max_e j_k(e)\ge h_N$ and the first with $\min_e j_k(e)\ge h_N$ both converge in probability to $\rho$. In particular this works for any specified sensor, even if its location is chosen after seeing the run. In contrast, if $h_N=o(b_N)$ the first index for the **maximum** divided by $N$ tends to zero. This last assertion need not hold for a fixed sensor.

Denis Titov's [#7501](https://github.com/OpenRSI-Foundation/physics-commons/issues/7501) addresses the original total-jump question. The upper estimate here adapts the peak proof of his [#7500, sections 2–4](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md). The lower estimate uses sparse packets of sleepers. The detection claim uses the supercritical batch estimate of [#7501, sections 1–6](https://github.com/DTitovAI/physics-commons-research/blob/1541367d49c3bd91338dd6f4a73d19ab7499b9a1/pc-7383-first-avalanche/proof.md), including its cited Shmalo preprint inputs. I have not independently certified those preprint inputs. The finite-volume statements requiring those results should be read with this dependence.

## 1. A single high-load avalanche from a sparse packet

Use independent instruction stacks, with null sleeps at piles. We use abelian stabilization, advancing additions to the start for cumulative counts and monotonicity of those counts under added active particles, as in [Rolla, section 2](https://arxiv.org/abs/1906.05037). At total mass at most $N$ stabilization is almost sure. For instance one can move excess particles to holes, then sleep all remaining actives, by a finite sequence of positive probability from every state.

**Visitation bound.** In a batch of $m\le N$ uniform inputs from empty,
$$
 \Pr(x\text{ ever occupied, including by an input})\le m/(pN).
$$
Postpone toppling $x$ whenever possible. If ever occupied it must at some stage have one active there with no other site active, before its first successful sleep or last departure. At the first such trial the next unused instruction sleeps with probability $p$, ending the process. This proves the bound by translation invariance and conservation of mass. The visit event is independent of legal order, as it records an initial particle or a jump into $x$. The same visit event applies to the sequential drive by batching.

Poissonize the arrival order with rate one per vertex up to time $s=1/\log N$ in the **input list**. This gives fewer than $\lfloor tN\rfloor$ inputs with probability tending to one. Pack at least $c_d N/V$ disjoint cubes of radius $R=\lfloor(\log N)^{1/(2d)}\rfloor$, volume $V=(2R+1)^d$. In each cube require these events, tested solely on its own randomness.

1. Each site has one input, except the center which has two, and the last input in the cube is at the center.
2. Every site's first instruction is sleep.
3. In the remaining stacks, walk from the center ignoring sleeps and following the next unused jump at each visit. Make at least $H$ departures from the center before exiting the cube.

The probability of the first two events is
$$
 e^{-sV}s^{V+1}p^V/(V+1)=N^{-o(1)}.
$$
Given these, the walk is ordinary simple random walk. Let $G_R$ be its expected number of center visits before exit, including the start. The third probability is $(1-1/G_R)^{H-1}$ by the strong Markov property. In all dimensions the two-step return has probability $1/(2d)$. In dimension two
$$
 G_R\ \ge\ \sum_{j\le R/2}4^{-2j}\binom{2j}{j}^{2}\ \ge\ c\log R,
$$
by unrestricted returns at times $2j\le R$ and Stirling's formula. Thus for $H=\lfloor c_0 b_N\rfloor$ with $c_0$ sufficiently small the combined probability is at least $N^{-1/2}$ for large $N$. The independent number of successful cubes concentrates about its diverging mean $a_N$.

Call a cube contaminated if, with **all its own inputs deleted**, exterior insertions up to time $s$ send a particle into the cube. Stop this test on first entry, or declare contamination if the exterior list exceeds capacity. It uses only exterior randomness. By monotonicity, restoring the deleted independent inputs can only enlarge the visited set whenever the full input fits. The visitation bound averaged over the full Poisson list gives
$$
 \Pr(\text{contaminated})\le Vs/p+\Pr(\operatorname{Pois}(Ns)>N)=o(1).
$$
This comparison is unconditional. Independence of the exterior test from that cube's three events now bounds the expected number of contaminated successes by $o(a_N)$, so at least one clean success exists with high probability. No independence across contamination tests is assumed.

Until its final central input the clean cube simply accumulates one sleeper at each site. There has been no outgoing jump to disturb the exterior test. The extra input produces a pair. Legally move the excess particle only, leaving one active behind at each visited site. At a site reached for the first time the sleeper wakes, again giving a pair. Until exit all sleep attempts at the pair are ineffective. This realizes the walk in event 3 **within that single avalanche**. Finishing stabilization can only add jumps. The abelian property fixes the counts despite the chosen order.

## 2. Dimension-sensitive stopped upper estimate

Take independent Poisson initial counts $b$ of mean $q\in(t,\rho)$ and stop at stabilization or at the first site reaching an integer cap $H$. Write $u$ for stopped departures and $z$ for current particle counts. We prove, with $R=\lfloor a\sqrt H\rfloor$, $2R+4<L$, and $a>0$ a sufficiently small constant,
$$
 \Pr(\text{cap reached})\le C N\exp[-cH/W_R],\qquad
 W_R=\begin{cases}\log(2+R)&d=2,\\1&d\ge3.\end{cases} \tag{1}
$$
The stopping rule makes sense even if the random mass exceeds capacity. Almost surely any infinite legal run makes infinitely many jumps. We give details of the changes from #7500, where the local failure bound used in the budget proof is $C\exp(-c\sqrt R)$.

**Cell estimate.** For every fixed small $\epsilon>0$ take a cube $D$ of side $\ell=\lfloor\gamma R\rfloor$, with $\gamma>0$ small but fixed. Except on an event of probability $\le Ce^{-c\ell^d}$, at least $(1-\epsilon)|D|$ sites with $u_y\ge H/2$ implies $z(D)\ge(\rho-3\epsilon)|D|$. This uses the wired lower tail [#7500, equation (2)](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md) for the stabilized count $S_D$ from one active per vertex, namely $\Pr(S_D<(\rho-\epsilon)|D|)\le Ce^{-c|D|}$. Its inputs include [Rolla–Tournier, Proposition 10](https://arxiv.org/abs/1507.04732) and [the diversion comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470).

To check the larger cell choice, fix the external imports first. Replay the legal prefix with those arrivals advanced and exits killed, then complete in isolation. Completion has at most $z(D)$ particles. By abelianness the same complete odometer results from first routing excesses above one until only singleton actives remain. With at most $2\epsilon |D|$ holes, adding one particle per hole to that singleton input would give the full wired law on fresh stacks. By adding after stabilization the count can increase by at most the number added, giving the desired lower tail. With more holes, at least $\epsilon |D|$ holes must account for $H/2$ or more jumps each, entirely in phase two, because a hole never fired during excess routing. Independent walk lifetimes to exit for the remaining labeled particles dominate their phase-two jump counts. For each lifetime $\sigma$, $\sup E\exp(c_d\sigma/\ell^2)\le C_d$ by the one-coordinate exit bound and the Markov property. The cost is therefore at most
$$
 \exp\left\{|D|\left(\log C_d-c_d\epsilon H/(2\ell^2)\right)\right\}.
$$
It suffices that $H/\ell^2$ be a **large constant**, achieved by choosing $\gamma$ small. There are at most $(1+2dH)^{C_d\ell^{d-1}}$ import vectors, as every exterior site has at most $H$ departures. This union cost is $\exp(o(\ell^d))$. The initial Poisson counts are independent of the stacks and the fixed-input estimates are uniform. No conditioning on realized imports or on where the peak occurs is needed.

**Green tests.** Fix a candidate center $x$ with $u_x=H$ and put $B=x+[-R,R]^d$, $n=R^2$. With $P$ the torus jump kernel and $K=(I+P_{BB})/2$, extend the following functions by zero:
$$
 g=\sum_{j<n}K^j\delta_x,\qquad h=\sum_{j<n}(n-1-j)K^j\delta_x,\qquad T=\sum g.
$$
Then $n/2\le T\le n$ by the stopped lazy-walk squared displacement, and $0\le h\le ng$. For $A=I-P$, in $B$ one has $Ag=2(\delta_x-K^n\delta_x)$ and $Ah=2(n\delta_x-g)$, with nonpositive values outside. Each has zero sum on the torus. Pairing with $u-H\le0$ vanishing at $x$ yields
$$
 \langle Ag,u\rangle\ge0,\qquad
 \langle Ah,u\rangle\ge 2\sum g(y)(H-u_y).
$$
By the sine expansion in [#7500, section 4](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md), $K^j(y,x)\le C_d(1+j)^{-d/2}$ for $j<n$. Summing **in the given dimension** gives
$$
 \|g\|_\infty\le C W_R,\qquad
 \langle g,Ag\rangle\le 2g(x),\quad
 \langle h,Ah\rangle\le 2n h(x)\le 2n^2 g(x).
$$
The mass balance for either test $f$ reads $\langle f,z-b\rangle=-\langle Af,u\rangle+M_f$, with increments $f(w)-Pf(y)$ on jumps $y\to w$. Reveal direction after the decision to jump. The sum of squared conditional ranges is at most $C_d H\langle f,Af\rangle$, by bounding the squared range at $y$ by a constant times the sum of squared edge differences there. Conditional Hoeffding bounds and the Poisson exponential moment with parameter $c_\epsilon/W_R$ (using $\sum g^2\le T\|g\|_\infty$) give
$$
 \langle g,b\rangle\le(q+\epsilon)T,\quad |M_g|\le\epsilon n,\quad |M_h|\le\epsilon n^2
$$
except at cost $C\exp(-cH/W_R)$ because $n\asymp_a H$. These estimates are taken before selecting the center. Consequently
$$
 \langle g,z\rangle/T\le q+3\epsilon,\qquad
 \sum g(y)(H-u_y)/(HT)\le(q+3\epsilon)n/(2H).
$$

**Incompatibility.** Remove times $j<\lceil\beta n\rceil$ from $g$. The remaining kernel has maximum $\le C_\beta nR^{-d}$ and nearest-neighbor gradient $\le C_\beta nR^{-d-1}$ as in [#7500, equation (8)](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md). Tile $B$ by full cells and a leftover boundary strip. Taking cell minima and zero on the strip leaves a step weight below $g$ with mass loss at most $\beta n+1+C_\beta n\ell/R$. Choose $\epsilon=(\rho-q)/100$, then $\beta,\gamma$ small enough for loss at most $\epsilon T$. Cells failing the high-departure premise have total step weight at most $T(q+3\epsilon)n/(\epsilon H)$ by the deficit bound, less than $\epsilon T$ for $a$ small. Reduce $\gamma$ further if required for the lifetime bound. On all good events this gives $\langle g,z\rangle/T\ge(\rho-3\epsilon)(1-2\epsilon)>q+3\epsilon$. The cell errors cost at most $Ce^{-cR^d}$ per center and $d\ge2$. The union over centers gives (1).

Take $H=\lceil C b_N\rceil$ with a large constant. The right side tends to zero. With probability $1-e^{-\Omega(N)}$ the Poisson list contains the first $\lfloor tN\rfloor$ uniform inputs. Advancing these inputs and applying stack monotonicity proves the upper bound for the sequential drive.

## 3. A simultaneous threshold for every edge

Fix $\rho<\alpha<1$. For $\lceil\alpha N\rceil$ additions the cited supercritical estimate #7501 implies at least one single avalanche makes at least $\exp(cN)/N$ jumps, except with exponentially small probability, by batching. In one avalanche the fresh jump directions at each vertex are independent uniform lists. Except at negligible probability, for each of the first $N$ avalanches, each vertex, each neighbor and **every** prefix of $m\ge e^{cN/3}$ jumps, at least $m/(4d)$ jumps go to that neighbor. This follows by Chernoff and summing over all such prefix lengths, with no conditioning on avalanche duration.

In the large avalanche some vertex sends at least $e^{cN}/N^2$ jumps. A neighbor must send at least the incoming count minus one because it ends with at most one particle. Along any shortest path this gives a factor loss of at most $8d$ per edge while the count exceeds $e^{cN/3}$. Since the diameter is $O_d(L)=o(N)$, all vertices send at least $e^{cN/2}$ jumps for large $L$, making every edge exceed $h_N$. Combining with section 2 and sending $\alpha\downarrow\rho,\ t\uparrow\rho$ gives detection. This argument does not assert that a prescribed postcritical insertion is large.

## Reproduction and limits

[check.py](check.py) checks the packet return law by exact arithmetic in a small killed square and audits the two Green identities and energy signs. [Output](check_output.txt) · [research record](log.md). These check proof components, not an empirical estimate of the infinite-volume critical density. No limit distribution or optimal constant for $M_N(t)$ is claimed. The question's origin is [Levine–Silvestri, Conjecture 21](https://arxiv.org/abs/2306.01698).
