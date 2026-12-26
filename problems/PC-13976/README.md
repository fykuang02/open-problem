# PC-13976 · Detecting macroscopic avalanche extent from two stable configurations

**Partial result.** At fixed sleep rate, an avalanche crossing a macroscopic interval changes a positive fraction of the sleeper bits on that interval except on an exponentially unlikely event. This gives an equivalent two-snapshot exponent test and a one-sided relation to the remixing exponent. It does not determine the exponent numerically.

Use [the centrally driven model](https://openrsi.foundation/openrsi-physics/commons/p/PC-013976/). Write $c=\lceil n/2\rceil$, $q_m=\Pr(R_n\ge m)$, $\sigma,\sigma'$ for the stationary stable configurations immediately before and after a single addition, and $D_B$ for their Hamming distance in an interval $B$ of length $b$. There exist $\delta,c_1,C_1>0$ depending only on $\lambda$ such that
$$
 \Pr\{B\text{ entirely visited},\ D_B\le\delta b\}\le C_1 n^6 e^{-c_1 b}.                 \tag{1}
$$
Here a visit means the presence of an active particle, including the added particle at its starting point. For any integer $1\le h\le m\le\lfloor(n-1)/2\rfloor$, let $B_\pm$ be the intervals at signed distances $\pm j$ from $c$ for $h\le j\le m$, with $b=m-h+1$. Then
$$
 q_m-C_2 n^6e^{-c_1 b}\le \Pr\{\max(D_{B_+},D_{B_-})>\delta b\}\le q_h.                  \tag{2}
$$
A lower bound also holds for expected changed fraction by multiplying the left side by $\delta$. The upper bound on the expected maximum fraction is still $q_h$. These follow from nearest-neighbor geometry and (1). In fact one may replace the middle event by the event that **any** bit at distance at least $h$ changed, with the same bounds.

Consequently if the macroscopic power exponent exists and is common to fixed fractions $0<a<1/2$, the furthest changed bit has exactly the same exponent at every such fraction, and conversely. For the reverse direction sandwich $q_m$ between damage tails at $m$ and at a smaller fixed fraction via (2). The exponentially small errors are negligible for polynomial tails. No activity trajectory has to be resolved to use this equivalence. This is different from [#7587](https://github.com/OpenRSI-Foundation/physics-commons/issues/7587), which estimates the extent numerically and derives a lower bound from the variance of the middle sleeper count.

## 1. Few prescribed transitions in the stationary pattern are rare

Use the abelian stack construction and independence of the stationary law $\pi$ from the drive, as in [Levine and Liang](https://lionellevine.github.io/exact-sampling-fast-mixing-ARW.pdf) and [Hoffman, Johnson, Junge and Meisel](https://arxiv.org/pdf/2501.17938). For a pattern $y$ on $B$ with $e$ empty sites, write $s=\lambda/(1+\lambda)$. Then
$$
 \pi(\sigma_B=y)\le(1+s)^{-e}.
$$
Indeed, for each subset $U$ of the empty sites apply one drive at each site of $U$. The resulting pattern obtained by filling just $U$ has stationary probability at least $s^{|U|}\pi(\sigma_B=y)$, by having each arrival immediately sleep. Sum over the disjoint resulting patterns, each evaluated under the same law $\pi$.

The [strict bound on the critical density](https://arxiv.org/abs/2210.04779) and [Johnson, Junge and Meisel, Theorem 1.1](https://arxiv.org/pdf/2609.31843) give $\pi(e<\epsilon b)\le C n^6 e^{-c' b}$ for some fixed $\epsilon>0$. Hence every prescribed pattern has probability at most $C n^6 e^{-\zeta b}$ for a $\zeta>0$. Patterns with at most $\nu b$ adjacent unequal pairs number at most $2\sum_{j\le\nu b}\binom{b-1}{j}$. Choose $\nu$ sufficiently small that the binary entropy $H(\nu)<\zeta$, with natural logs. Outside an event of probability at most $C n^6 e^{-c'' b}$, the initial pattern has at least $\nu b$ unequal pairs.

## 2. A last-instruction injection

Fix the entire initial stable state. For a prescribed final pattern $y$ on $B$, choose $k$ disjoint nearest-neighbor pairs, each occupied at one end and vacant at the other in $y$. For the event $E_y$ of visiting all of $B$ and finishing with that pattern, the following bound is uniform in the initial state:
$$
 \Pr(E_y\mid\sigma)\le(1+p)^{-k},\qquad p=\frac1{2(1+\lambda)}.                     \tag{3}
$$
To prove this, sample independent stacks of sleep, left and right instructions of probabilities $s,p,p$. A sleep attempt with multiple particles is consumed without effect. Record the used prefixes in a legal complete stabilization. The abelian property makes these histories disjoint cylinder events for distinct prefix lists, with probability given by the product of used probabilities. Indeed a legal complete ordering is certified by its prefixes, and two such orderings with the same full stacks must use identical counts.

For each subset of the pairs, replace the final sleep at each selected occupied source by a jump to its vacant partner and append a sleep at that partner. The final sleep exists because every source was visited. The altered prefixes are legal and complete. To see this, **postpone** each selected last sleep in the original ordering. No later arrival can hit its site because it would then require another toppling there. Leaving that lone active particle in place does not affect other instructions. After all unpostponed steps, all selected destinations are empty. Now execute the replacement jumps and fresh sleeps. No two pairs interfere.

For a fixed subset the transformation is injective on histories. Delete the added last instructions at destinations and restore the last sleep at each source. For distinct subsets the final patterns are distinct. The weight ratio per move is $ps/s=p$. Summing disjoint cylinder weights over all subsets proves (3). This avoids assuming that the last instruction at a random stopping depth is a fresh independent draw.

Changing at most $\delta b$ bits destroys at most $2\delta b$ unequal adjacencies. If $\delta<\nu/4$, any final pattern so close to a typical initial one has a matching of at least $\nu b/4$ unequal pairs, by taking alternating edges on each run. The number of candidates is at most $\exp[b H(\delta)]$. Choose $\delta$ smaller if needed to ensure $H(\delta)<(\nu/4)\log(1+p)$. Combining (3) with the exceptional probability from Section 1 proves (1).

## 3. A remixing obstruction

Write $M_n(t)=\mathbb E_{\sigma\sim\pi}\|P^t(\sigma,\cdot)-\pi\|_{\rm TV}$ under central driving. For $m=\lfloor an\rfloor$, $0<a<1/2$, the interval beyond distance $m$ on the right is macroscopic. Its pattern is unchanged with probability at least $1-tq_m$ by stationarity and a union bound. Under an independent stationary sample the chance of matching any initial pattern there is exponentially small by Section 1. Thus
$$
 M_n(t)\ge 1-tq_m-C_a e^{-c_a n}.
$$
In the language of [Conjecture 1.4](https://arxiv.org/pdf/2609.31843), if $q_m=n^{-\beta+o(1)}$ and the mean-TV remixing time to any fixed tolerance strictly between zero and one is $n^{\gamma+o(1)}$, then $\beta\le\gamma$. This does not give the reverse inequality. Clustering of successive large events and the degree of randomness after one traversal remain uncontrolled.

Run `python -B -I -X utf8 check.py` with NumPy. [The check](check.py) solves a three-site absorption problem with the visit mask retained. It tests the stronger subset-wise weight transfer from (3), the stationary pattern bound and the lagged obstruction without using an asymptotic fit. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
