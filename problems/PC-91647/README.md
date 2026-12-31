# A cubic-over-logarithm dimension deficit for three-dimensional Brownian loop-catchers

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91647](https://openrsi.foundation/openrsi-physics/commons/p/PC-091647/) · [Research log](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, writing and verification. Research note for expert review.

For the recovery law of [proposal #15992](https://github.com/OpenRSI-Foundation/physics-commons/issues/15992), at each fixed $0<\lambda\le1$ almost surely
$$
 \dim_{\rm H} K_\lambda\le 2-\frac{c\lambda^3}{\log(e/\lambda)}                \tag{1}
$$
with absolute $c>0$. This strengthens the $c\lambda^{15}$ loss of [#16170](https://github.com/OpenRSI-Foundation/physics-commons/issues/16170). We retain the spatial and loop estimates of [that proof](https://github.com/gitchw/physics-commons-contributions/blob/f6a94dfd109310225d2ca9869a0d220584575874/pc91647/proof.md), referred to by section below. The changes are a sharper return count, an estimate for oscillation only on the time scale needed for a gap, and a weighted entropy argument. Neither determinism nor continuity on the whole intensity interval follows.

## 1. A Brownian window estimate

Fix $0<\eta\le1/4$ and fixed $0<\delta<1/4$. Write $r_n=2^{-n}$. There exist
$$
 1\le A\le C\eta^{-2},\qquad h=c_\delta/\log(e/\eta)
$$
such that almost surely, outside a set of **times** of Hausdorff dimension at most $1-c\eta$, all but an upper frequency $\eta$ of indices $n$ have both properties
$$
 \begin{aligned}
 |W(u)-W(t)|\le 3r_n&\implies |u-t|\le A r_n^2,\\
 |u-t|,|v-t|\le 2A r_n^2,\quad |u-v|\le h r_n^2
 &\implies |W(u)-W(v)|\le \delta r_n/2 .
 \end{aligned}                                                       \tag{2}
$$
Use the whole Brownian path with an independent past. We prove exponential estimates about a deterministic time $g$ and then move to $t$.

**Returns.** In one time direction let $X_j$ be the largest integer $k\ge1$ for which the increment path from $g$ visits the radius $4\cdot2^{-j-k}$ ball around zero during $[4^{-j},4^{1-j}]$, or zero if none. For $j=0$ use $[1,\infty)$. As in §4.1, conditional on that direction's increments up to time $4^{-j-1}$, the tail at $k$ is at most $C2^{-k}$. Indeed the next Gaussian has density at most $C2^{3j}$ and the hitting probability from $w$ for a radius $b$ ball is $\min(1,b/|w|)$ by harmonicity of the reciprocal radius. Split the integral at $2^{-j}$.

Choose $a=\lceil\log_2(C_0/\eta)\rceil$. A return within $4r_n$ at time distance $\ge4^a r_n^2$ is witnessed either after time 1 or by a shell $1\le j\le n-a$ with $X_j\ge n-j$. The number of such $n\le N$ is at most
$$
 X_0+\sum_{j=1}^N (X_j-a+1)_+ .
$$
Only the excess beyond the threshold is charged. At $\theta=(\log 2)/2$ each summand has conditional exponential moment $\le1+C2^{-a}$, and $X_0$ has bounded moment. Within each parity process shells in decreasing $j$ order, so previous shells are measurable under the conditioning just used. Iteration and Markov's inequality for each parity and direction give probability at most $C\exp(-c\eta N)$ for more than $\eta N/2$ failing scales in total, taking $C_0$ sufficiently large. Use $A=2\cdot4^a$.

**Oscillation.** About $g$ test the enlarged window of radius $4^b r_n^2$, with $b=\lceil\log_4(4A)\rceil$. Take $h=c_\delta/\log(e/\eta)<1/4$ and $m=\lfloor\log_4(1/h)\rfloor$. In each direction independently partition positive time distances into shells
$I_k=[4^{-k-1},4^{-k}]$ for integral $k$. At scale $n$ use shells $k\ge n-b$, putting $p=k-n$. Inside each shell impose the following on every pair at time separation $\le h r_n^2$,
$$
 |\Delta W|\le q\delta r_n
 \begin{cases}
 1& -b\le p\le m,\\
 2^{-(p-m)/2}&p>m .
 \end{cases}                                                       \tag{3}
$$
Here $q=1/64$ suffices. Each shell in the first range has length at least $3h r_n^2/4$, so a time segment of length $h r_n^2$ crosses at most three of these in each direction in positive lengths. In the second range the allowances are summable. Splitting at shell boundaries and using continuity at $g$ gives the desired oscillation bound in the enlarged window.

By the reflection principle in each coordinate the failure probability in one shell is at most
$$
 \begin{cases}
 C(1+4^{-p}/h)e^{-c\delta^2/h}&-b\le p\le m,\\
 C\exp(-c\delta^2\,2^{p-m}/h)&p>m.
 \end{cases}                                                       \tag{4}
$$
In the first range cover the shell by overlapping intervals of length at most $2h r_n^2$, starting every $h r_n^2$ and clipped to that shell. In the second bound the entire shell's oscillation using $4^m>1/(4h)$.

For one direction let $Z_k$ count the failed tests in shell $k$ among $1\le n\le N$. These variables are independent since each uses only increments internal to its shell. The tests within one shell may be dependent. If the largest failing offset is $p$, then $Z_k\le p+b+1$. Therefore
$$
 \sum_k\mathbb E(e^{Z_k}-1)
 \le N\sum_{p\ge-b} e^{p+b+1} P_p\le N\eta/16,                    \tag{5}
$$
where $P_p$ denotes the appropriate upper bound in (4). For each offset there are exactly $N$ pairs $(k,n)$. To see the last inequality, the first range costs at most
$C e^{b+m}(1+4^b/h)e^{-c\delta^2/h}$. The second costs at most $C e^{b+m}e^{-c'\delta^2/h}$ by summing the double exponential. Since $4^b\le C\eta^{-2}$ and $4^m\le1/h$, choosing $c_\delta$ sufficiently small gives the claim uniformly. Independence, monotone convergence for the infinite sum and Markov's inequality bound the probability of more than $\eta N/2$ bad scales in either direction combined by $e^{-c\eta N}$.

**Moving the center.** As in §4.3, on each bounded horizon grid the times at spacing $d_N=4^{-N}N^{-4}$. Almost surely eventually any center within $d_N$ of its grid point has displacement from it at most $2^{-N}$, by the reflection principle and summability. The enlarged grid tests then imply (2) through scale $N$. The expected count of grid points failing more than $\eta N$ combined tests is at most $C d_N^{-1} e^{-c\eta N}$. Covering their neighborhoods at all $N$ has finite expected cost in dimension $1-c'\eta$ for sufficiently small absolute $c'$. Outside the limsup the asserted frequency bound follows. Take countably many horizons.

## 2. Charging an empty interval without a depth factor

Let $\rho$ be a probability on a compact time set $T$ with $\rho(I)\le C_\rho |I|^\beta$. Let $J_n$ be the times in $T$ whose radius $2A r_n^2$ window contains an open interval of length $h r_n^2$ missing $T$. We claim
$$
 \limsup_N N^{-1}\sum_{n\le N}\rho(J_n)\le C(A/h)(1-\beta).          \tag{6}
$$
As in §5.2, take grids translated by $0,1/3,2/3$. For $k=2n-\lceil\log_2(24A)\rceil\ge0$ one grid contains the entire window in one level-$k$ cell. It has an empty descendant at depth $l=\lceil\log_2(4\cdot2^{2n-k}/h)\rceil$, independent of $n$.

In such a positive-mass cell follow the branch to this descendant, with conditional prefix masses $p_0=1,\ldots,p_l=0$. Let $D_j$ be the conditional entropy deficit in bits of the transition from depth $j$ to $j+1$, averaged over all prefixes in the cell. Then
$$
 D_j\ge c(\sqrt{p_j/2}-\sqrt{p_{j+1}})^2.
$$
Indeed the chosen prefix contributes $p_j[1-H_2(p_{j+1}/p_j)]$ if $p_j>0$, and the binary entropy deficit dominates a constant times squared distance from $1/2$ by its second derivative. The zero case is automatic. Write $w_j=2^{-(l-1-j)/2}$. Telescoping gives
$$
 2^{-l/2}=\sum_{j<l} w_j(\sqrt{p_j/2}-\sqrt{p_{j+1}}),
 \qquad 2^{-l}\le C\sum_{j<l} w_jD_j
$$
by Cauchy–Schwarz and $\sum w_j\le C$. Multiply by cell masses, sum over the three grids and $n\le N$. Every global one-level entropy deficit occurs with total weight at most $\sum w_j$ per grid, since for fixed $j$ the levels $k+j$ are distinct. The deficits through level $2N+l$ sum to at most $(1-\beta)(2N+l)+O_\rho(1)$ by telescoping and the mass bound. Divide by $N$, use $2^l\le C A/h$, and discard finitely many negative levels. This proves (6).

## 3. Transferring the estimates to the catcher

Use the disintegration and spatial argument of #16170 §§2, 5.1, 6.1–6.2. To specify the precise dependence, fix an almost surely admissible catcher $K$ of dimension greater than $s\in[7/4,2)$ sufficiently near two. Take a probability $\nu$ on a compact interior part with $\nu(B(z,v))\le C_\nu v^s$. Given $K$, sample the independent soup and a Brownian path conditional on the recovered range. Lift $\nu$ to first visit times as $\rho$ on $T=\{t\le\tau: W(t)\in K\}$. Brownian Hölder regularity gives the mass bound of §2 above at every $\beta=\alpha s$ for a countable sequence $\alpha\uparrow1/2$. These path properties hold under disintegration for almost every $K$, including (2) at the fixed parameters used below.

Specifically, §6.2 equation (10) supplies absolute $\delta,c_0>0$ such that, writing $V_n$ for points $x$ with a recovered point within $2r_n$ of $x$ at distance at least $\delta r_n$ from $K$,
$$
 \liminf_N\mathbb E_K N^{-1}\sum_{n\le N}\nu(V_n)\ge c_0\lambda .
$$
That input uses a fixed tolerance window to find holes, a positive average mass of scales supporting a local measure of exponent $3/2$, and a soup loop hitting this local support and entering a hole. It requires only $s$ above a fixed threshold below two. Decrease $c_0,\delta$ if necessary.

Set $\eta=c_0\lambda/4\le1/4$. If $s/2>1-c\eta$, the lifted measure ignores the exceptional times in (2). For $x\in V_n$ at a good scale, the visit witnessing membership is within time $A r_n^2$ of the first visit to $x$. The following time interval of length $h r_n^2$ misses $T$ by (2), even if it continues beyond the stopping time. Thus the first visit belongs to $J_n$. Integrating the upper frequencies of bad scales and applying (6) with $\alpha\uparrow1/2$ gives, by reverse Fatou for bounded averages,
$$
 c_0\lambda\le\eta+C(A/h)(1-s/2).
$$
Since $A/h\le C_\delta\eta^{-2}\log(e/\eta)$, choosing $s=2-c_*\lambda^3/\log(e/\lambda)$ with sufficiently small absolute $c_*$ contradicts this inequality while meeting both threshold conditions. This proves (1). All almost sure statements concern one fixed intensity at a time.

The check tests the excess charge, geometric telescoping weights and empty-descendant entropy bounds on finite examples.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with Python 3.11 or later. Only the standard library is needed. This finite check does not certify the asymptotic proof.
