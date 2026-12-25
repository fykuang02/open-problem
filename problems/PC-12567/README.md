# Surface-scale smoothing of the sleeper count, or macroscopic density fluctuations

**PC-12567, partial result.** The negative variance answer for arbitrary rectangles in dimension $d\ge2$ is due to [Denis Titov, #3082](https://github.com/OpenRSI-Foundation/physics-commons/issues/3082). We address a stronger question. Could the obstruction be entirely due to rare outliers, so that an arbitrary vanishing rate of suppression still holds **in probability**? The answer is no. In fact a weak density hypothesis implies smoothing in total variation at every scale smaller than the square root of the face area.

Let $d\ge2$, $0<\zeta<1$, $0<\lambda<\infty$. Use the stationary wake law in the question, or the free law after $\lfloor\zeta L^d\rfloor$ independent uniform insertions. Write $\rho=\lfloor\zeta L^d\rfloor/L^d$. We use growing rectangles with shortest side tending to infinity and longest side $o(L)$. Let $S$ be the size of the largest face in lattice sites, the product of all side lengths except the shortest.

**Dichotomy.** Either some sequence of growing cubes has $N_Q/|Q|-\rho$ not converging to zero in probability, or for *every* sequence of growing rectangles and arbitrary deterministic $w=o(\sqrt S)$, $w\ge0$,
$$
 \sup_{a\in\mathbb R}\Pr\{N_B\in[a,a+w]\}
 +\sup_{h\in\mathbb Z,\ |h|\le w}d_{\rm TV}(\mathcal L(N_B),\mathcal L(N_B+h))\longrightarrow0.
 \tag{1}
$$
In the second case the count modulo any integer $2\le b=o(\sqrt S)$ is asymptotically uniform in total variation, by mixing the translates from $0$ to $b-1$ and projecting. In particular even a fixed nontrivial residue obstruction disappears.

For every $g(v)\ge0$ tending to zero, the assertion
$$
 \Pr\{\big|N_B-\rho\,|B|\big|\le \sqrt{|B|}\,g(|B|)\}\longrightarrow1
 \tag{2}
$$
cannot hold along every growing rectangle sequence. Indeed it forces the cube hypothesis for (1). Choose sides $m,r,\ldots,r$ with $m\to\infty$, $r\ge m^2$ large enough that $\sqrt m\,g(mr^{d-1})<1/m$, and $L=r^2$. Then the probability in (2) tends to **zero** along this sequence. If the cube hypothesis itself fails, a subsequence has a positive probability of a deviation of order the entire cube volume. The argument does not exclude a power saving in the variance on cubes alone or give a verdict in dimension one.

## 1. Retaining randomness in an arbitrary finite connected block

We use the queued stabilization and traffic conditioning of [#3082, Sections 2–3](https://github.com/DTitovAI/physics-commons-research/blob/dcd92dfcc1acf62dcebe196af77c3b91721109c9/pc-12567-wake-rectangles/proof.md). Here are details of the extension from edges. Partition the torus into connected blocks, turning leftovers into singleton blocks. Start all blocks empty with a queue of the active particles, including the woken particles for the wake law. Feed in one message, stabilize its block only, and append each external jump to the queue with its destination. Inside a block choose uniformly among active sites and use fresh stack entries. In an immediate-delivery system the extra pending arrivals preserve legality, and processing them commutes with the previous legal topplings. The abelian argument of #3082 therefore gives the same final state and finite termination. Both initial laws are translation invariant.

Condition on the initial placements and the ordered list of input sites and external directed edges for each call, including calls producing no emissions. Given a feasible traffic record, the final configurations of the blocks are independent. In fact the fixed local inputs and required outputs define events in independent local randomness. Their conjunction forces the whole queue and the recorded stop. Block counts are determined by this traffic.

Consider a block of $M$ vertices retaining $k$ sleepers with $0<k<M$. Each particular $k$-subset is conditionally the final occupied set with probability at least
$$
 c_M=\left[\frac{1}{M}\min\left(\frac{\lambda}{1+\lambda},
                 \frac{1}{2d(1+\lambda)}\right)\right]^{(M+3)^2}.
$$
There was a last input. For any possible past before that call, let $j$ be the number of sleepers there. There must be $e=j+1-k$ prescribed emissions. The following prescription uses only fresh randomness.

* Walk the incoming active particle along a depth-first tour of a spanning tree, with at most $2(M-1)$ jumps. This wakes every previous sleeper. Particles at the same site are interchangeable.
* Route an active to the origin of each required emission in order and emit it, using at most $M$ jumps per emission. Keep every remaining particle active.
* Assign the $k$ actives to the desired distinct targets and move each there in at most $M-1$ jumps, allowing paths through occupied sites. Then sleep them all in $k$ steps. No previously arranged sleeper has to be crossed.

The total is at most $2(M-1)+M(e+k)\le(M+3)^2$. At each step the requested site and instruction have at least the indicated base probability. Before conditioning on the last response this lower bounds the joint probability of that response and the desired subset. Division by the response probability and averaging over feasible pasts proves the conditional claim. The construction uses no bound on the duration of the global process.

## 2. A finite small-ball and translation bound

Use $K$ disjoint congruent blocks of $M$ sites each meeting both $B$ and its complement. Suppose the probability a specified block is empty or full is at most $\delta$. Except with probability $2\delta$ there are at least $K/2$ mixed blocks, by Markov's inequality. This event is traffic-measurable.

For any mixed block choose two subsets of its prescribed size which differ by exchanging an occupied site inside $B$ with an empty site outside. They exist since $1\le k<M$. Their count contributions differ by one. Given the traffic, independently in each such block split off probability $2c_M$ to choose these two configurations by a fair coin, leaving the residual law otherwise. Conditional on the choices to use coins and on all remaining data except the coins, the total count is an integer shift of a fair binomial with $J$ trials. On good traffic the mean number of trials is at least $c_M K$. The probability $J<c_M K/2$ is at most $\exp(-c_M K/8)$ by the multiplicative Chernoff bound.

A fair binomial with $J$ trials has largest atom bounded by $2/\sqrt{J+1}$. By unimodality this atom also equals its total variation distance to a unit shift. Use the triangle inequality for $h$ shifts and the maximum atom for intervals. Averaging over the conditioning, each quantity on the left of (1) separately is at most
$$
 2\delta+e^{-c_M K/8}+\frac{3(1+w)}{\sqrt{c_M K}}.
 \tag{3}
$$

## 3. Two scales in the right order

Suppose the first alternative fails. For a fixed integer $s\ge2$ take cubes of side $s$ and put $\delta_{s,L}=\Pr(N_{Q_s}\in\{0,s^d\})$. Then $\lim_{s\to\infty}\limsup_{L\to\infty}\delta_{s,L}=0$. Otherwise one could choose $s_i\to\infty$ and $L_i\ge s_i^2$ violating convergence in probability since $\rho$ stays away from zero and one. Translation invariance makes the bound uniform in placement.

Along one largest face align disjoint cubes of side $s$, with one layer just outside the face and $s-1$ layers inside. For fixed $s$ and all large $L$, their number is at least $S/(2s)^{d-1}$. Apply (3) with $M=s^d$. First send $L$ to infinity, keeping $c_M$ fixed and $w/\sqrt S\to0$, then send $s$ to infinity. This proves (1). The order of limits avoids assuming a density concentration rate. A boundary of bounded size, as for a single interval on the line, cannot provide this step.

For the physical conjectures see [Levine and Silvestri, §8](https://arxiv.org/abs/2306.01698). Run `python -I -B check.py`. It checks the local routing on small paths and cycles, and the two binomial estimates. These finite checks do not assume a law of large numbers for the wake chain.
