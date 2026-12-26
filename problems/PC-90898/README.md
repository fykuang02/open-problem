# PC-90898 · A linear lower scale for directional facilitation on even tori

For the [directional nearest-neighbour FEP](https://openrsi.foundation/openrsi-physics/commons/p/PC-090898/) let $d\ge2$ and $1/2<\rho<1-2^{-d}$ be fixed. **Partial result.** There are $C,c>0$ depending only on these parameters such that, for every sufficiently large even $N$ and every deterministic $t\ge0$,

$$
 {\mathbb P}_{\nu_\rho}(\tau_{\rm tr}\le t)
 \le C\exp\left\{-c\left(\frac{N}{1+t}\right)^d\right\}.                 \tag{1}
$$

Thus for *every* $t_N=o(N)$ the probability tends to zero and the lower quantiles, including the median, are at least of order $N$. In particular $\mathbb E\tau_{\rm tr}\ge c' N$. This does not prove that survival at one particular positive multiple of $N$ tends to one, much less survival at exponential times.

[Kim, Lee and Seo, Theorem 2.5 and Lemmas 5.2–5.7](https://arxiv.org/pdf/2609.18885) obtained $N/\log N$ up to density $3/4$. [Earlier contribution #8557](https://github.com/OpenRSI-Foundation/physics-commons/issues/8557) states this scale over the full intermediate range using balanced small blocks of rows. The gain here comes from permitting a **positive fraction of arbitrary rows**, with no local spacing requirement on the bad rows. This permits concentration by averaging over separated samples with no prefactor growing in the number of samples.

## 1. Gates between rows

A row means a whole periodic line along coordinate 1. Call it mobile when its count is at least $m=N/2+1$. By Kim–Lee–Seo Lemma 5.3 we can put a particle at any prescribed column in a mobile row, or a hole there if the row is nonfull. This includes the trivial option of keeping a full row fixed.

Consider three consecutive parallel rows $Z,A,B$ along any transverse coordinate. If $Z,A$ are mobile we can transfer one particle from $A$ into **any hole** of $B$, since we can place particles at the same column on $Z,A$. The jump is legal and no other transverse jump is required. Whenever $A$ has positive surplus above $m$, this leaves both supporting rows mobile. The target may be completely empty. For $N\ge4$ the three rows are distinct.

Inside a rectangular stack of mobile rows periodic in its varying transverse coordinates, arbitrary redistribution with row counts between $m$ and $N$ is possible. Indeed each directed nearest-neighbour transfer respects the row gate as long as the source has surplus and the target has room. To transfer along a simple path, advance one unit into the first intermediate row if it has room, then continue recursively. If that row is full, send a unit from it to the end first, then refill it. For one row there is nothing to redistribute.

## 2. Bootstrap for an extensive set of exceptions

Fix $\delta=(\rho-1/2)/2$ and choose $u>0$ with $u<\delta/(16d)$. The following deterministic criterion suffices:

* the number of holes is at least $N^d/2^d$;
* all but at most $u^{d-1}N^{d-1}$ rows contain at least $(1/2+\delta)N$ particles.

First we show the configuration can reach a state with **all** rows mobile. Use nested blocks varying the first $j+1$ coordinates and fixed in all others ($0\le j\le d-1$). A level-zero row is good if it meets the displayed count criterion. A block is good if at most a fraction $u$ of its $N$ children are bad. The stated exception bound forces the whole torus to be good by induction on bad-block counts. Each level-$j$ good block has at most $ju$ of its rows bad, by the union bound down the tree. Its summed surplus over the row floor $m$ is at least $(\delta/2)N^{j+1}$, for large $N$, since the mean density is at least $(1-ju)(1/2+\delta)$.

Inductively suppose every good child can mobilize all its rows internally. First do so. For a good level-$j$ block, $j\ge1$, arrange the children cyclically in the last coordinate. Write $s_i$ for the total particle count of child $i$ minus $m N^{j-1}$ on a good child, and set $s_i=-m N^{j-1}$ on a bad child. The latter reserves enough particles even for a completely empty face. We have $s_i\le N^j$ and $\sum_i s_i\ge(\delta/2-u)N^{j+1}$. There are at least $(\delta/2-u)N$ starting indices where every nonempty forward partial sum is positive. To see this, extend periodically and set $P_{i+1}-P_i=s_i$, $F_i=\min_{k\ge i}P_k$. A positive increment of $F_i$ implies $P_i=F_i<F_{i+1}$, hence provides such a start. Increments are between zero and $N^j$ and sum to $\sum s_i$ over a cycle.

Since $2u<\delta/2-u$, choose such a start for which **both** that child and its predecessor are good. Keep the predecessor as a facilitator and visit the other $N-1$ children from the start in order. The first is mobile. Suppose all visited children are mobile and the next child is not. It is a bad child. Its sum of positive row deficits is at most $mN^{j-1}$ and hence less than the cumulative spare capacity in the visited sequence by the partial sums. Any unit of this spare capacity can be brought forward to the last visited child, using the reserved predecessor to facilitate transfers from the first. For clarity, to move the unit first line up the transfer at a nonfull target row, pooling surplus by redistribution inside a child as necessary. If an intermediate child is entirely full it can forward a unit before receiving one, as in Section 1. Thus net available surplus can be transported forward to any needed row on the last visited face. All those faces remain mobile.

Transfer only into deficient rows until each reaches $m$. The incoming budget suffices without any internal move on the new child. Previously visited children retain their mobility, and their remaining spare capacity together with the new child is at least the new partial sum. If the next child is already mobile, the same accounting holds without transfers. This completes the induction.

## 3. Reaching a closed set

On an even torus $H=\{x:\text{all coordinates even}\}$ cannot acquire a first particle once empty. Its would-be facilitator also belongs to $H$. A fully mobile configuration has an occupied site in $H$. There are $N^{d-1}$ rows in all and $r=(N/2)^{d-1}$ rows with even transverse indices. Put $C=N-m$. The total hole count $h$ obeys
$$
 r(C+1)\le h\le C N^{d-1}.
$$
By redistribution, put exactly $C$ holes in every even-index row. Reserve at least one hole in its distinct receiver at transverse displacement $+\mathbf e_2$, with all remaining holes in other rows or receivers subject to the same cap $C$. Capacity is sufficient by the two inequalities and $2r\le N^{d-1}$. Use the one-dimensional lemma to arrange each even-index row with particles on all odd columns and precisely one even column, say zero. Transfer that extra particle into its receiver. Every needed facilitator has odd second coordinate and stays mobile, even if it has served as a receiver. This empties $H$.

A recurrent state cannot reach a transient one. The fully mobile state is transient by the preceding construction, so every state satisfying Section 2 is transient, including those for which the bootstrap changes many rows.

## 4. Concentration without a logarithmic loss

By conservation and Bernoulli concentration the probability of insufficient holes is $\le e^{-c_0 N^d}$. Since the union of recurrent classes is closed, on its complement a hit by time $t$ requires at least $u^{d-1}N^{d-1}$ deficient rows at time $t$. All probabilities below are at that single time.

Use the independent rate-one arrow clocks of the question. For each site $x$ construct a zero-one lower estimate $Y_x\le\eta_t(x)$ by tracing dependencies backwards only within max-distance $R$ of $x$, returning zero if the exploration tries to leave the box. Use just arrows touching the two possible endpoint roles of a requested site. Each request has at most $4d$ clocks, each creates at most three predecessor choices and the displacement per step is at most two. Thus the probability of a failed exploration is at most
$$
 \frac{(12dt)^k}{k!},\qquad k=\lfloor R/2\rfloor.
$$
Indeed failure requires a chronological path of at least $k$ arrows. Even for a repeated clock the ordered factorial moment is $t^k/k!$. A box of radius $R+2$ contains all the random inputs to this lower estimate. Take $R=\lceil A(1+t)\rceil$ for a sufficiently large constant $A(d,\delta)$. Since translation invariance and conservation give $\mathbb E\eta_t(x)=\rho$, we have $\mathbb EY_x\ge\rho-\delta/2$. The cost of failed localization is already included in this mean. No union over failures is needed.

Put $L=2R+6$, $k_0=\lfloor N/L\rfloor$. We may assume $k_0$ sufficiently large depending only on $d,\delta$, since otherwise (1) follows by increasing $C$. In a given row select columns $0,L,\ldots,(k_0-1)L$ followed by a uniform cyclic shift. They are pairwise separated even across the seam. On a deficient row the expected sample mean of $Y$ over the shift is at most $1/2+\delta$. By Markov's inequality its chance over shifts to be at most $1/2+5\delta/4$ is bounded below by a positive constant. For each fixed shift the $Y$ values are independent, so Hoeffding gives
$$
 \mathbb P\{\text{row deficient in }Y\}\le C_1 e^{-c_1 k_0}.
$$
Here deficiency in $Y$ means a full row average below $1/2+\delta$. This event contains actual deficiency.

Apply the shifted-grid construction in the $d-1$ transverse dimensions. With $M=k_0^{d-1}$ sample rows, a deficient fraction at least $\epsilon=u^{d-1}$ in the entire array gives conditional probability at least $\epsilon/2$ of a sample with at least $\epsilon M/2$ deficient rows, by bounding the sample fraction by one. For a fixed shift, the row events for $Y$ are independent because their tubes are disjoint. The probability is at most
$$
 2^M(C_1 e^{-c_1 k_0})^{\epsilon M/2}\le e^{-c_2 k_0^d}
$$
for large $k_0$. Combining the two samplings proves (1).

**Boundary of the argument.** The closed parity set in Section 3 requires even $N$. The bootstrap and concentration themselves have no comparable parity obstruction (take $m=\lfloor N/2\rfloor+1$). At times larger than order $N$ the separated samples no longer give concentration. The proof uses no equilibrium assumption on transient configurations.

## Check

Run `python -B -I -X utf8 check.py` in this directory. The [script](check.py) tests the surplus lemma on all small signed cycles, the row gate on actual one-dimensional reachability sets and the closed-set construction at all possible eligible total hole counts of several small tori. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
