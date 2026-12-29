# Competing reverse paths after deleting a milestone

Partial result for [PC-11488](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11488)

Feng-Yuan Kuang, Huazhong University of Science and Technology

For a class of hierarchical observations I give a finite necessary and sufficient test for preservation of the **full sequence** dissipation. It accounts for lifts of one observed word that never meet. In a single-label deletion example on one fixed graph, tuning a symmetric traffic changes the second record from completely uninformative to lossless. At the threshold the per-jump block deficit is of order $n^{-1/2}$ despite losslessness. Above it the fixed-order estimates converge exponentially.

[Qian, #6614](https://github.com/OpenRSI-Foundation/physics-commons/issues/6614) tests affinity cycles on a graph of pairs and explicitly leaves open the converse for discrepant cycles confined to components away from the diagonal. This note handles that case for the graphs specified below. [#10875](https://github.com/OpenRSI-Foundation/physics-commons/issues/10875) gives sharp fixed-order ranges and sign tests. Those universal ranges do not determine which reverse lift controls the large-order limit on one graph. The event sequence convention follows [Blom et al.](https://arxiv.org/abs/2310.06833). For context see [Dieball and Godec](https://arxiv.org/abs/2412.02675) and the single-state analysis of [Schwarz, Hartich and Godec](https://arxiv.org/abs/2606.17033).

## 1. Trace and hypotheses

Use a finite irreducible continuous-time jump process with bidirectional edges and even states in stationarity. Milestones can be disjoint sets of microscopic states grouped under the same label. A change records the newest distinct milestone, with all intervening times discarded. Taking a subset again gives the same sequence as keeping that subset directly. At the chosen level censor time outside retained states, and remove returns to the starting state in that trace.

For clarity let $F_{ij}$ denote the number per unit **physical** time of traced transitions from $i$ to $j\ne i$. It is the sum of stationary excursion fluxes between those endpoints. A specific excursion has flux equal to the stationary weight of its start times its first jump rate times the successive jump probabilities. Its ratio to the reverse equals the product of stationary edge flux ratios. Excursions partition the jumps, so averaging these log ratios gives the physical entropy rate $\sigma$. Grouping by endpoints and using log-sum gives

$$
\sigma_{\rm tr}=\sum_{i\ne j}F_{ij}\log(F_{ij}/F_{ji})\le\sigma .
$$

Return excursions contribute zero after grouping. Equality holds iff all excursions between each ordered pair have the same ratio, including one on returns. This handles dissipation hidden before the trace.

Assume the trace graph satisfies two conditions.

1. Every edge changes label.
2. From any state, at most one neighbor has a given label.

Thus forward and backward paths are both determined by the label word and one endpoint. An initial lumping is allowed. Neither condition requires a label to identify one state.

Let $r=\sum F_{ij}$, $\mu_i=\sum_j F_{ij}/r$, $P_{ij}=F_{ij}/(r\mu_i)$, $P^*_{ij}=F_{ji}/(r\mu_i)$. These are the jump law and its time reverse with common invariant law $\mu$. Denote by $D_{n+1}$ the relative entropy of a stationary word of $n+1$ labels against its reverse. The fixed-order estimate is $E_n=r(D_{n+1}-D_n)$ with $D_1=0$.

## 2. The finite test

Make vertices $(i,i')$ of equal label. Connect two such pairs when both coordinates follow edges to the same new label. Keep only entire connected components $C$ on which every possible next label at the first coordinate is available at the second, at **every** vertex. The diagonal is one retained component.

On $C$ move the first coordinate according to $P$ and the second by matching the label. Let $\nu_C$ be the stationary law of this irreducible finite chain. Its first marginal is $\mu$. Define

$$
h_C=\sum_{(i,i')\in C}\nu_C(i,i')\sum_{j:P_{ij}>0}P_{ij}
\log\frac{P_{ij}}{P^*_{i'j'}} ,
$$

where $j'$ is the unique matching neighbor. These are nonnegative conditional divergences on labels. Then

$$
\boxed{\lim_{n\to\infty}rD_{n+1}/n=r\min_C h_C.} \tag{1}
$$

In particular $rh_{\rm diag}=\sigma_{\rm tr}$. Full preservation holds iff tracing preserves the rate and all other retained components have $h_C\ge h_{\rm diag}$. If every other retained component has strictly higher score then $|E_n-\sigma_{\rm tr}|\le K e^{-bn}$ for some $K,b>0$.

### Proof

For any retained component each allowable first-coordinate edge $i\to j$ gives a bijection between the fibers over $i$ and $j$, since the inverse move is available and unique. Hence all fibers have size $m_C$ and $\nu_C(i,i')=\mu_i/m_C$ by direct substitution. In an omitted component some state has a missing move. Every vertex can reach such a state in bounded length with positive probability, then make a missing move. Finiteness yields an exponential bound on survival to step $n$, uniformly over the starting pair. A union bound covers all competing initial states.

Sample the true microscopic path $X_0,\ldots,X_n$ in the trace jump chain. Its probability is $p=\mu_{X_0}\prod P_{X_i X_{i+1}}$. The word probability is the sum of this path weight and those of the other lifts. The reverse-word probability is the sum over the **same** lifts using $P^*$ in place of $P$. For any retained competitor, the log of its reversed weight divided by $p$ is a bounded initial correction plus a sum of bounded transition rewards on the corresponding pair chain. The reward mean is $-h_C$. In the forward sum the analogous mean is nonpositive by row-wise relative entropy and the true path has ratio one.

Here are details on the estimates used for either sum. For a centered reward $f(x,y)$ on any finite irreducible chain $K$, solve $(I-K)g(x)=\sum_y K_{xy} f(x,y)$. The right side has zero stationary mean and the kernel of $I-K$ consists of constants, so a solution exists. Then $f(x,y)+g(y)-g(x)$ is a bounded martingale increment. Its sums have second moments $O(n)$ and exponentially small tails at fixed linear thresholds. Indeed, for increments bounded by $B$ the conditional exponential moment is at most $\cosh(tB)\le e^{t^2 B^2/2}$ by convex interpolation. Iteration and exponential Markov give the tail bound. The telescoping correction is bounded. This works from any initial vertex even for periodic chains.

Each log sum differs from its largest log term by at most the log number of states. There are finitely many candidates. On the omitted-component survival event all log ratios are still $O(n+1)$ in absolute value for surviving paths, so its expectation contribution is exponentially small. Every retained component supplies candidates from every true starting state. Thus the expected forward log sum relative to $p$ is $O(\sqrt n)$, and the reverse one is $-n\min h_C+O(\sqrt n)$. Subtraction proves (1).

For the strict case, a zero forward divergence on some component would imply identical outgoing label distributions at every pair, so the same chain could be generated from the second coordinate. Both projections are onto and each has constant fiber size (by the same bijection argument), hence the sizes coincide. The stationary joint mass is therefore both $\mu_i/m_C$ and $\mu_{i'}/m_C$. Equal weights and equal transition probabilities also give equal reverse label probabilities, forcing $h_C=h_{\rm diag}$. Under strictness every forward competitor is exponentially suppressed except on an exponentially rare event. The same holds relative to the true reversed weight in the reverse sum, using the positive mean gap. The log-sum corrections to these true-path weights are then exponentially small in expectation. The true log ratio has expectation $nh_{\rm diag}$. Taking consecutive differences gives the assertion about $E_n$.

## 3. One deleting operation, three regimes

First describe the **second** trace in its own clock. Take vertices $(i,s)$ with $i$ modulo six the label and $s=+,-$ hidden. Within the plus sheet the rates to $i+1,i-1$ are $5/2,3/2$. Exchange these rates on the minus sheet. Rates to $i\pm2$ are each $t$ on plus and one on minus. Jump to $(i+3,-s)$ at rate four. Assume $t\ge1$. Each vertex has the same incoming and outgoing totals, so continuous-time stationarity is uniform. Exit rates are $R_+=8+2t$, $R_-=10$, and $r_0=9+t$. The entropy per trace time is $s_0=\log(5/3)$.

The only competing lift exchanges sheets. The off-diagonal component has a nonzero discrepancy cycle for every $t$, for instance the six successive positive unit steps. The two reverse scores per trace time are

$$
r_0h_{\rm diag}=s_0,\qquad
r_0h_{\rm off}=(t-1)\log\frac{5t}{4+t}=:b(t).
$$

Indeed the rates of unit steps match exactly after sheet exchange and reversal. The two-step edges contribute $(t-1)\log t$, and the difference in row normalizers contributes $-(t-1)\log(R_+/R_-)$. Thus $b(1)=0$, $b(2)=s_0$ and $b$ increases strictly for $t>1$.

Realize this graph by deleting **one** label $G$. Replace the plus edge $0\leftrightarrow1$ by a single new site $G$, with rates into it from $0,1$ equal to $5,3$, respectively, and both outgoing rates one. In the enlarged graph stationary weights are one on old sites and four on $G$, divided by 16. The trace restores the stated edge since the two return choices have probability $1/2$. Excursions of fixed endpoints have the same ratio, so physical $\sigma=(12/16)s_0$. Every trace-time rate above is multiplied by $12/16$ in physical units. The first-level graph is still uniquely liftable from a starting site and the only retained component is diagonal. Indeed visits to $G$ force both paths to coincide and uniqueness backwards rules out a distinct partner. Its estimates converge exponentially to $\sigma$.

- At $t=1$ the second word law equals its reverse for every length by exchanging sheets, so $E_k=0$ there. At $1<t<2$ the full rate is strictly between zero and $\sigma$.
- At $t>2$ both levels recover $\sigma$ with exponentially small fixed-order errors at large order.
- At $t=2$ both levels recover $\sigma$ in the full-rate sense, but $\sigma-rD_{n+1}/n=\Theta(n^{-1/2})$ at the second level.

For the last statement let $Z_n$ be the log ratio of the exchanged reversed path weight to the true reversed weight. Its transition reward has stationary mean zero. Its sum on a three-edge cycle of plus steps of size two is $3\log((1/R_-)/(2/R_+))\ne0$. The bounded martingale correction above thus has strictly positive stationary increment variance, since an identically zero corrected increment would give zero sum around every cycle. The martingale sum has second moment proportional to $n$ and fourth moment $O(n^2)$ by the same exponential tail estimate integrated over thresholds. Hölder gives an absolute first moment of order $\sqrt n$. Its mean is zero, so its positive part has that order too, unchanged by bounded endpoint terms. Now $\log(1+e^{Z_n})$ differs from the positive part by at most $\log2$. The forward competitor has positive divergence because the unit-step probabilities differ, hence contributes exponentially little. The expected reverse correction gives exactly the stated order after division by $n$. This is a block-average assertion and does not estimate each individual increment at the threshold.

[check.py](check.py) verifies the rate calculations and enumerates stationary words through six jumps for $t=1,2,3$. See [output](check_output.txt) and [log](log.md). General graphs with ambiguous next states or internal same-label trace edges are outside the theorem.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
