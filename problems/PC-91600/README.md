# A line limit and new speed bounds for cyclic ballistic deposition

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91600](https://openrsi.foundation/openrsi-physics/commons/p/PC-091600/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, literature comparison, writing and checks. This research note is for expert review.

Write $C_K=K v_K$. I get
$$
 \lim_{K\to\infty}C_K=\sup_{K\ge3} C_K=\sup_{T>0}\frac{\mathbb E X(T)}{T},
 \qquad 3.61<C_K<4.863\quad(K\ge13).
$$
Here $X(T)$ is the longest path from one seed on the integer line in Poisson time. Also $C_K\le C_{bK}$ for integers $b\ge1$. These results leave the value four open. They give a finite route to a disproof from above. One certified ring speed exceeding four would suffice.

See Li [#15744](https://github.com/OpenRSI-Foundation/physics-commons/issues/15744) and [Matijasevick §7.2](https://arxiv.org/pdf/2610.21094v2#page=13) for the previous bounds, path representation, literature and proposed line limit. See also [Braun](https://arxiv.org/abs/2001.09836) on the finite graph problem.

## Splitting a clock into independent copies

Use rate-one Poisson clocks at the sites. A path from site zero takes events at strictly increasing times, with displacements in $\{-1,0,1\}$ starting at the seed. Let $X_G(T)$ count the most events that can be taken by time $T$, including zero as a possible count, on the line or a cycle. For every such graph
$$
 \Pr(X_G(T)\ge l)\le(3T)^l/l!.
$$
Indeed sum over the displacement words and integrate the Poisson factorial moments over the ordered simplex. This gives finiteness and a uniform linear bound on the mean for $T\ge1$. Concatenating from a maximizing endpoint at deterministic time $T$ gives superadditivity of the mean by translation invariance and independence of future clocks. Thus its limiting ratio to time equals the supremum, by repeating any fixed time block and ignoring the remainder.

On a ring this ratio is $C_K$. The flat maximum, which may start from any seed, has that limit in mean by Poissonization of the fixed-width result and domination by total arrivals (uniform integrability after division by large time). It bounds the seeded maximum above. Conversely before deterministic time $s$ a clockwise tour from zero visiting every site in order succeeds with probability tending to one as $s\to\infty$. On success all seed positions are reachable and one can wait there. The seeded expectation at $T+s$ dominates the success probability times the flat expectation for time $T$. Send $T$ and then $s$ to infinity.

Now compare a ring with its line cover or its $b$-fold cyclic cover. A path in the ring lifts from zero with the same steps if all copies of a site use the same clock. For the event of reaching length $l$ only sites within distance $l$ are needed. Divide $[0,T]$ into equal small time bins and allow at most one event per path per bin. For a given bin and base site, condition on all variables except that group of copies' occupancy indicators in that bin. Success is constant or the disjunction of a specified subset of those indicators, since each witness path uses at most one. Replacing a common Bernoulli variable by independent Bernoulli variables of the same marginal can only increase the probability. Split all groups, then refine the bins. In the finite set of relevant sites, distinct event times are eventually separated and simultaneous copies never count twice. Hence $X_{C_K}(T)$ is stochastically dominated by its counterpart on either cover (here the graph subscript denotes the cycle). This gives the asserted speed inequalities.

Conversely for $K>2l+1$ the event of reaching length $l$ from zero has exactly its line probability. The factorial bound gives convergence of the expectations for fixed $T$. Taking the lower limit of the ring speeds and then the supremum over $T$ proves the limit with the required order of operations.

## Lexicographic upper bound

In the finite ring choose a longest seeded path, breaking ties by earliest lexicographic list of event times. If the $i$th step $a$ is followed by $b$, the open time gap preceding arrival $i$ contains no event that could be inserted between $i-1$ and $i$, or used in place of $i$ while still reaching $i+1$. Translating site $i-1$ to zero, these forbidden sites are
$$
 N(0)\cap[N(a)\cup N(a+b)],\qquad N(x)=\{x-1,x,x+1\}.
$$
Their count is three if $a=0$ or $a=-b$, two otherwise for $K\ge5$. For the final gap require just the insertion exclusion. For a fixed length and step list integrate the possible event times. The Poisson factorial moment formula leaves independent Poisson clocks in the gaps after the specified arrivals have been set aside, giving the void factor $e^{-r_i u_i}$ for gap length $u_i$ and forbidden count $r_i$. This also follows directly from independent Poisson counts by conditioning on infinitesimal endpoint intervals.

Bound the constraint $\sum u_i\le T$ by $\exp(s(T-\sum u_i))$ and integrate over all nonnegative gaps. Each nonfinal step now gives a factor $1/(s+r_i)$. Summing over following steps grouped into zero and nonzero gives the matrix
$$
 H=\begin{pmatrix}u&2u\\v&u+v\end{pmatrix},
 \qquad u=1/(s+3),\quad v=1/(s+2).
$$
At $s=2.4$ the positive vector $(1,1.1481)$ satisfies $Hw<.61045w$, and $.61045<e^{-s/4.863}$ by the rational check. Including the first step choices and bounded final factor, the probability of a canonical longest path of length $l$ is at most a constant times $e^{sT}(.61045)^{l-1}$. Summing over lengths at least $cT$ gives exponential decay even for some $c<4.863$, and summing the excess tail gives the same upper bound on the limiting mean ratio.

## Pruning for a lower bound

Keep a center and thirteen sites of offsets $-6,\ldots,6$. Let $M$ be the largest length achieved so far. An entry $h\in\{0,\ldots,4\}$ promises that an event at that site can follow a path of length $M-4+h$. An unavailable entry is $-1$. Start with $M=0$ and just the three neighbors including zero at level 4. Ignore all outside events and unavailable hits.

On a hit at offset $j$ of level $h\ge0$, raise each of the three nearby entries within the old window to at least $h+1$. If $h=4$, increment $M$, recenter on the hit, subtract one from all available levels and discard sites outside the new window. Newly exposed offsets are unavailable. Even at circumference thirteen, a shifted offset outside the old coordinate range is deliberately discarded. Each promise follows by extending a witnessed path and waiting. The process is a lower bound, including when information is thrown away.

Identify reflections and let $T_j$ denote these updates from a chosen representative. The program enumerates the reachable classes and sets $V_0=0$,
$$
 V_{k+1}(v)=\left\lfloor\frac{10^{10}g(v)+\sum_j V_k(T_jv)}{13}\right\rfloor,
 \qquad g(v)=\#\{j:v_j=4\}.
$$
With $V=V_{65}$ it checks the minimum over all classes of
$$
 g(v)+10^{-10}\sum_j(V(T_jv)-V(v))
$$
exceeds $3.61$. This is the drift per unit time of $M+10^{-10}V$ since each offset has rate one. The potential is bounded and reflection preserves the sum. Integrating the drift proves the lower bound without a stationarity assumption. The integer test only needs this final inequality, with no convergence claim about iteration.

## Reproducibility

Run `python -I -B check.py` with Python 3.11 or later and assertions enabled. The finite checks test selected steps. The general conclusions rely on the proof above.
