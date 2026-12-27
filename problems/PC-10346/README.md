# PC-10346 · A volume-independent transfer from stationary blocks to the point-source limit

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010346/) · [Hoffman, Richey and Son, point-source density](https://arxiv.org/pdf/2601.07816) · [Johnson, Junge and Meisel, stationary regularity](https://arxiv.org/pdf/2609.31843) · [Levine and Silvestri, Conjecture 26](https://arxiv.org/abs/2306.01698)

**Partial result.** Let $\pi_L$ be the stationary driven law on an isolated interval of length $L$, with two sinks. For every event $A$ on $L$ sites and every point-source local limit $\mu$,
$$
 \mu(A)\le C_\lambda L^{16/17}\pi_L(A)^{1/17}.
 \tag{1}
$$
Here $A$ on the left is tested on $[1,L]$. In particular for every fixed $\epsilon>0$ there are positive constants with
$$
 \mu\{|N(L)-\rho_c L|\ge\epsilon L\}\le C_\epsilon e^{-c_\epsilon L}.
 \tag{2}
$$
Thus the count variance is $o(L^2)$ and the law of large numbers holds almost surely. More quantitatively, the requested hyperuniformity follows if for some $\delta>0$ and $K>33$ the *isolated* stationary laws satisfy
$$
 \pi_L\{|N(L)-\rho_c L|>L^{1/2-\delta}\}=O(L^{-K}).
 \tag{3}
$$
These results do not establish (3) or sublinear variance. The power in (1) is a comparison loss, not a proposed critical exponent.

The difficulty with the direct finite-volume estimate is its polynomial prefactor in the size of the ambient system. Sending the source size to infinity at fixed $L$ makes that prefactor unusable. I first control the probability of **many** occurrences of $A$ on disjoint blocks. A tree with unnecessary levels removed charges each selected branch at its own scale. Shift coupling then makes the frequency estimate applicable to a fixed window.

## 1. Comparing one or two subintervals

Write $p=\pi_L(A)$. We may suppose $A\ne\varnothing$. Standard site stacks have independent sleep instructions of probability $\lambda/(1+\lambda)$ and jumps in each direction of probability $1/(2(1+\lambda))$. We use two facts from the setup and block arguments of the cited papers.

* Stabilize one active particle at every site in an interval, with any fixed extra active particles at the endpoints. The result has its stationary law. This is the exact sampling property and invariance under additions, as used in the proof of Lemma 4.2 of Hoffman, Richey and Son.
* On restriction to a subinterval, the final state can be obtained by stabilization with the initial configuration there and the actual incoming counts added at its two ends, using only its own stacks. This follows by projecting a legal toppling sequence, or processing boundary arrivals by commutativity as in their Lemma 4.1. The counts are random and need not be independent of the stacks.

In particular $p\ge e^{-c_\lambda L^2}$ for some finite $c_\lambda$. Prescribe one pattern in $A$. Starting with all sites active, route one excess particle from each desired empty site to the left sink by successive left instructions. Passing through another occupied site leaves its previous active particle there. Once all excess particles have been removed, prescribe sleep at the remaining occupied sites. This legal construction uses at most $L^2+L$ prescribed instructions of probabilities uniformly bounded below for fixed $\lambda$.

For an interval of length $m$ under the all-active construction, the total jump count is at most $C_\lambda m^4$ except with probability at most $e^{-c_\lambda m^2}$, with the same chosen exponent constant as in the preceding paragraph. To see this, use independent jump sequences for the $m$ labelled particles. Each executes at most as many jumps as its fresh simple random walk would need to exit, since sleeping merely suspends its sequence. The maximum mean exit time is at most $m^2$ by gambler's ruin. By Markov and restart, each exit time in units $m^2$ has a uniform exponential moment at a small positive parameter. Apply the exponential bound to the independent sum and take $C_\lambda$ sufficiently large.

Let $J_1,J_2$ be disjoint subintervals, or take just one. For events $A_i$ on the corresponding intervals this gives
$$
 \pi_m\left(\bigcap_i A_i\right)
 \le C m^{16}\prod_i\pi_{|J_i|}(A_i)+e^{-c_\lambda m^2}.
 \tag{4}
$$
There are at most $(1+\lfloor C_\lambda m^4\rfloor)^4$ choices of incoming counts on the good event. For each deterministic tuple use the projected stabilizations and independence of stacks on disjoint intervals, ignoring the event that the tuple actually occurred. This is a union bound, with no conditional independence assertion.

## 2. Sparse block selection

Take $B$ a power of two, $M=BL$, and tile $[1,M]$ by $B$ consecutive $L$-blocks. Fix $k\ge1$ distinct blocks. Form the dyadic subdivision tree, retain just the paths to the selected leaves and suppress every internal node with only one retained child except possibly the root. Every remaining child interval is a subinterval of its parent, even if several scales were skipped. At most $k$ internal nodes remain.

Apply (4) at each internal node, with each child event the intersection of the selected block events below it. If a node of length $m$ has $j$ selected descendants then
$$
 e^{-c_\lambda m^2}\le p^j
$$
since $m\ge jL$. Thus induction from the leaves bounds the probability of all $k$ events by
$$
 p^k\prod_{\text{internal }v} C' m_v^{16}.
 \tag{5}
$$
Indeed the candidate product upper bound from both children already contains $p^j$ and only factors at least one. Increase $C'$ by one to absorb each additive error.

The product of lengths in (5) is at most $(C M/k)^k$. At scale $m_v=2^a L$ there are at most $B/2^a$ possible nodes. Writing $a_0=\lceil\log_2(B/k)\rceil$,
$$
 \sum_v \log_2(m_v/L)
 \le k a_0+\sum_{b\ge1} b B 2^{-a_0-b}
 \le k\log_2(B/k)+3k.
$$
If $Z$ counts blocks satisfying $A$, a union bound over the selected indices now yields
$$
 \pi_M\{Z\ge k\}\le
 \left[C'' L^{16} (B/k)^{17}p\right]^k .
 \tag{6}
$$
Keeping all single-child levels would charge the long spacings between rare blocks repeatedly and lose this power bound.

## 3. From a frequency to the fixed window

Fix $L$ while the source size $n$ tends to infinity. Take $m=\lfloor n^{1/4}\rfloor+1$ and choose $B$ the largest power of two with $M=BL\le m$. First use the full interval $[1,m]$, exactly of the form in Lemma 4.2 of Hoffman, Richey and Son with right endpoint $i=m$ and $\gamma=1/4$. Run their IDLA flattening stage. With probability tending to one it leaves exactly one active particle throughout this interval, with fresh unused stacks. During the subsequent stabilization both incoming counts at the ends of $[1,m]$ are at most $n^5$ with probability tending to one, by the flux estimate in their proof.

For the event concerning the $B$ tiles of $[1,M]$, use a union bound over deterministic incoming counts at $[1,m]$. Each fixed pair gives the stationary law $\pi_m$ on that interval. Next apply (4) once to its subinterval $[1,M]$ and use (6). For the source law $P_n$ we obtain
$$
 P_n\{Z\ge k\}\le o(1)+(n^5+1)^2
 \left\{ C m^{16}\left[C'' L^{16}(B/k)^{17}p\right]^k + e^{-c_\lambda m^2}\right\}.
 \tag{7}
$$

Take $q=(2C''L^{16}p)^{1/17}$. If $q\ge1$ there is nothing to prove. Otherwise set $k=\lceil qB\rceil$. The base raised to $k$ is at most $1/2$, and the polynomial in $n$ is absorbed since $L,p$ are fixed. Thus $\limsup_n\mathbb E_{P_n}[Z/B]\le q$. By the whole-configuration coupling following Lemma 3.5 of Hoffman, Richey and Son, $P_n$ and its translate by one have total variation distance at most $C n^{-1/2}$. The difference between the expected frequency and the probability of $A$ at $[1,L]$ is therefore at most $C M n^{-1/2}=o(1)$. Passing to a local limit proves (1).

## 4. Implications for fluctuations

Apply (1) to the fixed relative deviation estimate for $\pi_L$ in equation (1) of Johnson, Junge and Meisel. This gives (2) after absorbing the polynomial into the exponential. Summability and boundedness give the asserted almost sure convergence and $o(L^2)$ variance. Under (3), splitting the centered second moment at the indicated threshold gives
$$
 \operatorname{Var}_\mu N(L)\le L^{1-2\delta}+O\left(L^{2+(16-K)/17}\right),
$$
which proves the sufficient criterion.

Run `python -I -B -X utf8 check.py` for finite tests of the suppressed-tree cost and worst-case pattern construction. The infinite-volume estimates are analytical.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
