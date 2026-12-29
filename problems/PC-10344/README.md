# Exactly when sink diversion changes the sleeper-count law

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-10344](https://openrsi.foundation/openrsi-physics/commons/p/PC-010344/) · Extension of a reported solution · AI-assisted research with OpenAI Codex

[Denis Titov, #7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) proves weak tail monotonicity for any finite all-active input and characterizes strictness at the full start by a directed cycle. I use that marked-instruction method. The extensions here are strictness at **every** threshold for a reachable cycle with a simple start, and a reachability-and-matching criterion for arbitrary all-active inputs, including piles. The directed-edge question is from [Forien, section 2.5](https://arxiv.org/abs/2502.02579).

## Result

On a finite directed jump network $P$ let every vertex have a positive-probability path to a sink $\partial$. Divert mass $a>0$ from $P(u,v)$ to $P(u,\partial)$, calling the result $Q$. The rates are as in the question, with $p=\lambda/(1+\lambda)\in(0,1)$. Let $B$ consist of $v$ and all nonsink vertices reachable from $v$ in $P$. A vertex reaches itself. All initial particles are active. Let $S_P,S_Q$ be the respective numbers of final sleepers. For every threshold the $P$ tail dominates the $Q$ tail by #7470.

**Simple input.** Put one active particle on each site in $A$, no others, $m=|A|$. The laws differ exactly if
$$
 A\text{ can reach }u\qquad\text{and}\qquad
 \big(u\in B\ \text{or}\ B\setminus A\ne\varnothing\big).
$$
When they differ, $\Pr(S_P=m)>\Pr(S_Q=m)$. Moreover if $A$ reaches $u$ and $u\in B$ then **all** thresholds $1,\ldots,m$ are strict.

**Arbitrary input.** Write one token per initial particle, even at repeated sites.

1. If the support cannot reach $u$, there is equality.
2. If the support reaches $u$ and $u\in B$, threshold 1 is strict.
3. If $u\notin B$, there is strictness at some threshold exactly when this test succeeds. Choose a vertex $z\in B$ and a distinguished token. In the positive-edge graph of $Q$ **with $z$ deleted**, the distinguished token must be able to reach $u$ and then use the marked diversion $u\to\partial$. Assign each remaining token to a reachable nonsink vertex or the sink. Endpoints must be distinct except at the sink. Length-zero paths are allowed at undeleted sites. Paths may share vertices, and a token starting at $z$ cannot be assigned.

This is polynomial in the number of tokens and vertices by reachability and bipartite matching, with enough sink copies for all tokens. It tests existence, without estimating small probabilities. For example consider $u\to v\to\partial$ with deterministic jumps, diverting the first edge completely. One active at $u$ changes the law. With **two** actives at $u$ diversion still changes it. Instead add a second source $w\to v$ and put two actives at $w$ and one at $u$. The vacancy at $v$ is now unavoidable to fill in the preliminary routing. The laws coincide despite the initial vacancy and the reachable diversion.

## 1. Cyclic edge

Use the notation and marked-instruction inequalities from [#7470, sections 2–4](https://github.com/DTitovAI/physics-commons-research/blob/e6b451a40507bad70b1f1c0f80cefc2831b76c2b/pc-10344-sink-diversion/proof.md). At $u$, take instructions before mark $j$ under $P$, force the mark to jump to $y$, and take subsequent instructions under $Q$. Write $H(y)$ for the probability of retaining at least $k$ particles, including histories missing the mark. Then $H\ge QH$ on nonsinks and $H\ge H(\partial)$ everywhere. In fact, to test at $x$ defer $x$ while another site is active before the mark. After sending the mark tentatively to the sink, $x$ is empty or active in every reached prehistory. For an added active at $x$, forcing its first jump through possible sleeps is acceptable. It restores the background before delivery, with fresh stacks afterwards. Least action bounds the legal exit count by that of the forced procedure. This gives the first inequality by averaging, then absorption gives the second. This argument compares each prehistory under the chosen order. It suffices to have $H(u)>QH(u)$ at one $j$ when $v$ reaches $u$. Indeed stop the supermartingale at $u$ or the sink; then $H(v)>H(\partial)$. The corresponding telescoping summand $(1-p)a[H(v)-H(\partial)]$ is positive.

Take a simple start and fix $1\le k\le m$. There is a positive-probability prehistory, with $u$ postponed whenever any other site is active, leaving exactly $k-1$ sleepers off $u$ and a single active at $u$ just before a marked instruction.

- Reserve a particle at $u$ if present, otherwise choose a token with a path to $u$. Reserve $k-1$ other initial particles off $u$ as future sleepers. Route the first token to $u$. Move each remaining unreserved token along a simple path to the sink, stopping it if it first hits $u$. Prescribe jumps along these paths, keeping all particles awake. Passing through another active site leaves its previous active count intact.
- Put the $k-1$ reserved particles to sleep. At $u$ send any excess one at a time along a fixed simple exit path. At a sleeping site on that path the arrival wakes the resident. Send the excess onward and put the resident back to sleep before the next departure from $u$. Each prescribed finite sequence has positive probability. At $u$ take only direct jumps for excesses, fixing the index $j$ of the next instruction.

The desired schedule can be specified nonanticipatingly by following the prescription until the first failure, then continuing with the stated priority. With the mark directed to $u$, immediate sleep retains $k$. If the jump forced through this sleep goes directly to the sink under $Q$, the alternative retains only $k-1$. The conditional probability of this strict event is at least $pQ(u,\partial)>0$. This proves every stated strict tail. For arbitrary piles and $k=1$ use the identical construction with no reserved sleepers, routing every token except the distinguished one to the sink or $u$, then draining the excess. The proof uses no lower bound on the size of the cycle's transition probabilities besides positivity.

## 2. A routing fact for the noncyclic case

For a collection of active particles on a finite absorbing graph, first route only particles in excess of one per site until a simple all-active set $Z$ remains. Each excess follows a walk ignoring ineffective sleeps, stopping at the first vacancy or the sink. Equivalently process the tokens in sequence, parking each at the first unoccupied site it encounters. This is a legal preliminary phase by advancing deferred additions. Every visited nonsink remains occupied. Conditional on its exposed instructions the remaining stacks are fresh.

**Avoiding a prescribed vertex $z$ is possible with positive probability exactly when the tokens admit a path assignment avoiding $z$ with distinct nonsink endpoints and unlimited sink capacity.** One implication records the actual paths. Conversely, use a feasible assignment. Send the first unprocessed token along its assigned path until it parks or exits. If it parks early at a vertex that was another token's endpoint, reassign that other token the unused suffix to the newly freed endpoint. Loops can be erased. All outstanding endpoints are again unoccupied except for the sink, which has no capacity constraint. Induct. The resulting finite prescription has positive probability and never visits $z$.

**Extra-token test.** For a simple active set $Z$ and an extra particle starting at $v$, the count law weakly increases and it strictly increases at threshold $|Z|+1$ if $v$ can reach a vacancy. For weak monotonicity force the extra all the way to exit by acceptable topplings through sleeps, then stabilize $Z$. This restores the background on fresh stacks, and least action gives the comparison. For strictness follow a path to the first vacant site through occupied sites, which is legal with positive probability. Once parked there the $|Z|+1$ actives can all sleep immediately. If $v$ can reach no vacancy the preliminary routing simply sends the extra out with company and leaves $Z$ unchanged. The same alternatives apply to any positive number of extras at $v$, using monotonicity for additional extras.

## 3. Necessity and sufficiency of the matching test

Assume $u\notin B$. No jump leaves $B$ except to the sink. Freeze $B$ and stabilize the exterior first. In both networks the exterior history is identical when we couple the common jumps and label the mass $a$ of the changed edge. Let $D$ be the number of those marked jumps. Each is lost under $Q$ and added to $v$ under $P$. The common input to $B$ consists of the original particles there and the common arrivals. It is all active. Apply the preliminary routing to this common input, postponing the extra $D$ particles under $P$. The resulting simple set $Z\subset B$ and all exterior outcomes can be coupled exactly. By the extra-token test the conditional tails are ordered, and the laws differ exactly when
$$
 \Pr(D>0,\ Z\ne B)>0.
$$
Indeed on this event the strict threshold can be taken to be the exterior sleeper count plus $|Z|+1$, and there are only finitely many possible such thresholds.

On a successful realization choose $z\in B\setminus Z$. Record the exterior particle paths and continue the common arrivals along their preliminary paths inside $B$. These are $Q$ paths avoiding $z$ and ending at distinct nonsinks or the sink. At least one exits by a marked diversion. This proves necessity.

Conversely take a successful assignment. Follow the prescribed paths outside $B$ until their endpoints, killing, or first entry into $B$. Keep exterior particles awake while routing and finally sleep the distinct exterior endpoints. The chosen marked exit has positive probability. Any other $Q(u,\partial)$ exit may be labeled by any available sink component; an additional marked exit only increases $D$. Inside $B$ the unused path tails and the paths of initially interior tokens are a feasible assignment avoiding $z$ for the common input. By section 2 the event has positive probability. This proves sufficiency.

For simple starts in the noncyclic case it is necessary to have an initially vacant vertex of $B$. If one exists and $A$ reaches $u$, send a single token on a simple path to $u$ and through the marked exit, leaving all other tokens in place. The path cannot enter $B$. Under $P$ this one extra can park at a vacancy of $B$, with all particles retained. Under $Q$ the exterior has already lost the token. Since the conditional order holds on all remaining exterior histories, threshold $m$ is strict.

## Checks and scope

[Exact examples](check.py) use rational absorption probabilities to compare both tails and the graph criterion, including a pile that blocks the naive vacancy rule. [Output](check_output.txt) · [record](log.md). The stack background is [Rolla, section 2](https://arxiv.org/abs/1906.05037). These statements concern the count distribution and assume all particles initially active. No order on final spatial configurations is claimed.
