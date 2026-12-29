# Online packing with delayed distance conflicts in a sparse random graph

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-15767](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15767). The model is a hard-core packing of exclusion radius $k$ on $G(n,p)$, $p=d/(n-1)$. A valid set has all pairwise distances greater than $k$ **in the final graph**. Consider strict online algorithms. The algorithm can adaptively choose the next unseen vertex from its history and independent randomness. It sees its edges to all earlier arrivals, then irrevocably accepts or rejects it. No lookahead, deletions or final repair are permitted. Every output must be the set of acceptances. We count an invalid set as failure, even if its conflicts were invisible at acceptance. The upper bounds allow unlimited computation.

Let $S_n(m)$ be the supremum of the probability of a valid output of size at least $m$. For fixed integer $k\ge2$ write
$$
 b=(n^2/d^k)^{1/3}.
$$
Suppose $d^{2k}=o(n)$. For every fixed $c>0$ and $m\sim cb$,
$$
 \boxed{\displaystyle S_n(m)\longrightarrow \exp[-(k-1)c^3/6]}
 \tag{1}
$$
if $d\to\infty$. For every fixed $d>0$ one has
$$
 \exp\left[-\frac{c^3}{6}\sum_{j=2}^k(j-1)d^{j-k}\right]
 \le\liminf S_n(m)
 \le\limsup S_n(m)
 \le\exp[-c^3 d^{2-k}/6].\tag{2}
$$
Thus (1) also holds for fixed $d$ at $k=2$. In all these cases high-probability success is possible exactly for targets $m=o(b)$, by monotonicity in the target, and targets $m\gg b$ succeed with probability tending to zero. The offline optimum is $\gg b$ with high probability, as shown below.

For background see [Dhawan et al., the distance-packing question](https://drops.dagstuhl.de/storage/00lipics/lipics-vol392-approx-random2026/html/LIPIcs.APPROX-RANDOM.2026.68/LIPIcs.APPROX-RANDOM.2026.68.html). [Qian #11926](https://github.com/OpenRSI-Foundation/physics-commons/issues/11926) and its [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/542767b3de7cf8968653c7298f257f85b1be5aea/problems/statistical/PC-015767-local-packing/proof.md) concern local algorithms and a low-degree obstruction. This result handles irrevocable online decisions, including a growing-degree regime. No offline threshold claim from the disputed source in [challenge #13607](https://github.com/OpenRSI-Foundation/physics-commons/issues/13607) is used.

## 1. Late acceptance gives the lower bound

Use a fixed arrival order. During only the last $M=m+o(m)$ arrivals, accept a vertex if its current distance to all previous acceptances exceeds $k$, stopping acceptances once $m$ have been made. This is polynomial time. The expected number of pairs in this window at final distance at most $k$ is at most
$$
 \binom M2\sum_{j=1}^k n^{j-1}p^j=O_{k,c}(M^2(1+d^k)/n)=o(m)
$$
for fixed positive $d$ or $d\to\infty$, since $b d^k/n=(d^{2k}/n)^{1/3}$. Put $R=\binom{2m}2\sum_{j=1}^k n^{j-1}p^j$ and take $M=m+\lceil\sqrt{m(1+R)}\rceil$. Then $M\le2m$ eventually. Each rejection before reaching $m$ witnesses a distinct such pair, so the probability of too many rejections is at most $R/(M-m)=o(1)$.

A path threatening two acceptances must include an internal vertex arriving after both endpoints. Call a simple path with endpoints in the window and this timing a late path. For length $j\ge2$ there are at most
$$
 (j-1)\binom M3 n^{j-2}
$$
candidates: orient by arrival of endpoints, choose the two endpoints and a later internal vertex, its internal position, then the other vertices. Multiple choices of witness only increase the bound. In an independent graph the events that particular paths are absent are decreasing and positively correlated. This elementary inequality follows by conditioning on one bit at a time: conditional means of two decreasing functions are ordered the same way in that bit, so their covariance is nonnegative by induction. Iterate for finitely many events. Hence
$$
 \Pr(\text{no late path})\ge
 \prod_{j=2}^k(1-p^j)^{(j-1)\binom M3 n^{j-2}}.
$$
Its logarithmic lower bound is $-(c^3/6)\sum_{j=2}^k(j-1)d^{j-k}+o(1)$. Intersect with having enough acceptances at cost $o(1)$ by the preceding estimate. This proves the lower bounds, including the full coefficient in (1).

## 2. A universal two-edge upper bound

In arrival coordinates the revealed graph has independent Bernoulli edges, even for adaptive choices. Every fresh row has that conditional law regardless of history. Before arrival $n-m+j+1$, $0\le j<m$, at least $j$ acceptances are necessary to finish with $m$. Two neighbors among any $j$ such acceptances would irreversibly defeat success. Consequently
$$
 S_n(m)\le\prod_{j=0}^{m-1}\Pr(\operatorname{Bin}(j,p)\le 1). \tag{3}
$$
At each step discard histories already invalid or with insufficient remaining capacity. The displayed bounds multiply using conditional probabilities on the histories still possible. This does not condition fresh edges on eventual success. Since $mp=o(1)$, the log of (3) is $-(1+o(1))p^2\binom m3$. Indeed the per-step failure probability is between $\binom j2p^2(1-p)^{j-2}$ and $\binom j2p^2$ for $j\ge2$. This gives (2) and settles the upper bound at $k=2$.

## 3. Growing degree and longer paths

Take $d\to\infty$, $k\ge3$ and fix small $0<\epsilon<1/16$. We must account for all positions of a fresh vertex in a length-$k$ path. Two elementary observations allow uniformity over histories without requiring $d\gg\log n$.

**Only late decisions matter.** Let $W$ be the last $N=\lceil m d^{k-1}\rceil$ positions. Here $N=o(n)$ as $m d^{k-1}/n=O((d^{2k-3}/n)^{1/3})$. The probability of success together with at least $\epsilon m$ acceptances before $W$ is at most
$$
 \Pr(\operatorname{Bin}(\lceil\epsilon m\rceil,p)\le1)^N
 \le \exp[-\Omega_{\epsilon,c}(d)]=o(1).
$$
Use the same early accepted vertices for every fresh row, since $Nm^2p^2\sim c^3 d$.

**Uniform shells for late sets.** Fix $0<\xi<1/4$. With probability $1-o(1)$ in every prefix of length $t\in[n-m,n]$ and for every set $B$ of $s\in[\epsilon m,m]$ of its positions in $W$, the shell $A_i(B)$ at graph distance exactly $i$ from $B$ in that prefix has size
$$
 (1-\xi)s d^i\le |A_i(B)|\le(1+\xi)s d^i,\quad 0\le i\le k-2. \tag{4}
$$
For fixed $B,t$ use breadth-first exploration, revealing edges from the current shell only to vertices still undiscovered. Given a shell of size $a$ and $u$ undiscovered vertices, the next size is binomial with parameters $u,1-(1-p)^a$. While preceding shell sizes stay within their bounds, $u=(1-o(1))n$ and $ap=o(1)$ uniformly because $m d^{k-1}/n=o(1)$. The conditional mean is $(1+o(1))ad$. Requiring a relative one-step error at most $\xi/(4k)$ around $ad$ at each step suffices for (4), and the binomial estimate bounds failure by $2k\exp(-C_{\xi,k}s d)$. The number of choices has log at most $\log(n(m+1))+m\log(eN/m)=O(\log n+m\log d)=o(md)$ since $m\gg\sqrt n$. Union bounding proves (4). Only arrival positions are used, so no claim of independence of the algorithm's chosen set is needed.

**Counting fatal pairs.** Work before arrival $n-m+j+1$ with $\sqrt\epsilon\,m\le j<m$. On a feasible history with fewer than $\epsilon m$ early acceptances choose $s=\lfloor j-\epsilon m\rfloor$ accepted positions in $W$. Let $A_i$ be their current shells and assign each vertex of $A_i$ to one nearest selected root, resolving ties by arrival order. Put $h=k-2$. If the arriving vertex connects to two distinct vertices in $A_i,A_{h-i}$ assigned to different roots, it creates a walk of length $k$ between these roots and hence a forbidden distance.

Assume the **current prefix** satisfies (4). For each root the number assigned to it in shell $i$ is at most $3\epsilon m d^i$ for large $n$. To see this, take an arbitrary subset of $\lceil\epsilon m\rceil$ selected roots containing it. Its radius-$i$ ball contains the indicated assignments and has the asserted upper bound by summing (4) and using $d\to\infty$. Thus the number $J$ of distinct unordered fatal vertex pairs just described satisfies
$$
 J\ge\frac12\sum_{i=0}^h |A_i|\big(|A_{h-i}|-3\epsilon m d^{h-i}\big)
 \ge \frac{k-1}{2}(1-O(\xi+\sqrt\epsilon))s^2d^{k-2}.
$$
Every ordered pair determines its shell indices, and the factor half also covers equal indices. Distinct-root assignments exclude loops. The graph on these candidate endpoints has maximum degree at most $O_k(m d^{k-2})$ and $J=O_k(m^2 d^{k-2})$. The conditional probability of seeing at least one fatal pair is at least
$$
 Jp^2-O_k(Jm d^{k-2}p^3+J^2 p^4)=(1-o(1))Jp^2.
$$
Indeed two different pairs either share an endpoint or require four fresh edges. The relative errors vanish by $m d^{k-1}/n=o(1)$ and $m^2 d^k/n^2=O(1/m)$.

As in (3), multiply the conditional survival upper bounds while discarding histories as soon as a required prefix fails (4). The discarded successful histories have total probability $o(1)$ by the simultaneous shell estimate and early-decision bound. Using
$\sum_{j\ge\sqrt\epsilon\,m}^{m-1}\lfloor j-\epsilon m\rfloor^2
\ge(1-O(\sqrt\epsilon))m^3/3$
and $m^3d^{k-2}p^2\to c^3$, the limit superior of success is at most
$$
 \exp[-(1-O(\xi+\sqrt\epsilon))(k-1)c^3/6].
$$
First let $n\to\infty$ and then send $\xi,\epsilon$ to zero. This proves (1).

## 4. Offline separation and scope

Counting paths as in `1 shows that the expected number of edges of $G^k$ is $O_k(n(1+d^k))$. Markov's inequality allows an extra arbitrarily slowly diverging factor $u_n$ with high probability. In any graph of average degree $\bar d$ an independent set of size at least $n/(1+\bar d)$ exists: take vertices earlier than all neighbors in a random permutation and use convexity. Applied to $G^k$, this beats $b$ by a diverging factor for sufficiently slow $u_n$, since $b(1+d^k)/n=o(1)$. This proves an information restriction for the strict online class. It is compatible with much better polynomial algorithms given the full graph.

The exact fixed-$d$ curve for $k>2$, denser regimes, and computational hardness with unrestricted offline access remain unresolved here. In particular seeing distances in the **final** graph at arrival would change the model.

Run `python -I -B check.py`. The [auxiliary program](check.py) optimizes independent arrival decisions by backward induction at $n=5$, checking (3) and a finite lower bound from requiring the whole last window to be feasible. It also checks the triple count. See [exact output](check_output.txt).
