# Uniform quasi-polynomial mixing on full cubes above one quarter log L plus a log-log correction

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-2565](https://openrsi.foundation/openrsi-physics/commons/p/PC-002565/). Related submissions include [#4146](https://github.com/OpenRSI-Foundation/physics-commons/issues/4146).

For each fixed $d\ge3$, I get a constant $C_d$ such that for all sufficiently large $L$ and all
$$
 \beta\ \ge\ \tfrac14\log L+\tfrac d4\log\log L \tag{1}
$$
the full plus-boundary cube from **every** start has $t_{\rm mix}(1/4)\le C_d\exp((\log L)^{C_d})$. This is for the question's unit-rate heat-bath chain with pair energy $-\sigma_i\sigma_j$. The leading coefficient of $\log L$ in (1) is independent of dimension. The case of fixed large $\beta$ remains open here.

[Submission #4146, Theorem 1](https://github.com/H-Freax/physics-commons-submissions/blob/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-2565/submission/solution.md) uses zero-temperature coupling in a range with leading coefficient $(d+2)/4$, obtaining a faster time bound there. I allow errors on two-dimensional planes, control their propagation by a deterministic argument on the other coordinates and exploit the reduced error probability after cleaning. The only quantitative mixing input used here is [Gheissari and Sly, Theorem 4, Assumption 1.2 in dimension two](https://arxiv.org/pdf/2605.08052). The uniformity as $\beta$ grows is essential.

## Deterministic update schedule and two probabilities

Write $D=d-2$, and label the two-dimensional planes by $y\in[1,L]^D\cap\mathbb Z^D$. Put $h(y)=\sum_i y_i$. Exterior planes are entirely plus. Start from all minus. In round $t=1,2,\ldots$ keep updates only in planes with $h(y)\equiv t$ modulo two, running those planes simultaneously for a common time $W$. These planes are nonadjacent. Conditionally on the past they use independent randomness. Regard the initial values as outputs of rounds $-1,0$ according to parity.

Call an output good if the whole plane is plus, bad otherwise. Call an updated plane a **fault** if at least $D$ of its $2D$ transverse neighbours were good at $t-1$, but the output is bad. Call this a **spontaneous fault** if in addition all transverse neighbours were good and this plane itself was good at $t-2$.

Uniformly conditional on the past,
$$
 \Pr(\text{fault})\le \epsilon=C L^2 e^{-8\beta}+L^{-2d},\qquad
 \Pr(\text{spontaneous fault})\le \delta=C_d L^2 e^{-4d\beta}. \tag{2}
$$
Indeed at least $D$ good neighbours make the transverse spin sum nonnegative pointwise. Thus the plane dominates zero-field two-dimensional dynamics with plus boundary from all minus. By the cited input we can take $W$ quasi-polynomial uniformly for large $\beta$ to bring that comparison chain within $L^{-2d}$ of equilibrium. This uses $O_d(\log L)$ mixing periods by submultiplicativity of the maximum pairwise distance. One may enlarge a square by at most one row and column to match the side-length convention of the input, using monotonicity.

In zero field the probability of any minus is $O(L^2 e^{-8\beta})$ by the planar Peierls argument. For a fixed minus site there is an outer dual contour of length $m\ge4$ surrounding it. A fixed contour costs at most $e^{-2\beta m}$ by flipping its interior. There are at most $C m^2 4^m$ possibilities since it comes within $m$ lattice steps of the site and can be encoded by a starting edge and successive steps. Equivalently use the exterior edge boundary after filling holes in the minus component. Its dual is connected and Eulerian, and a walk around it uses each edge once.

In the spontaneous case the plane starts all plus, so its distribution dominates equilibrium in field $2D$ with plus boundary at every time. A specified connected minus component of size $m$ costs at most $e^{-8\beta-4D\beta m}$ by flipping the component, since its planar perimeter is at least four. At a specified site there are at most $4^{2(m-1)}$ such sets by walking a spanning tree. Summing gives (2). This second comparison needs no mixing estimate in a field.

## A deterministic bound for sparse faults

A bad output which is not a fault has at least $D+1$ bad neighbours one round earlier. In particular there is a bad predecessor of height $h-1$ and one of height $h+1$. A backward step to the lower height preserves $t-h$, and one to the higher height preserves $t+h$.

Fix an integer $K\ge1$. Consider a realization in which **each** past cone down to depth $10K^2$ contains at most $K$ faults. A cone rooted at $(y,t)$ uses earlier times $t-j$ including $j=0$ and transverse $\ell^1$ distance at most $j$. Only actual update rounds count for faults.

**Claim.** At any bad output with $t-2h(y)\ge0$, one can reach a fault by at most $4K$ consecutive backward steps to bad predecessors of lower height.

Prove this by induction in time. Initial planes cannot satisfy the premise. If the assertion fails, follow lower predecessors for $4K$ steps without a fault on the path, including the last point. This is possible since each step increases $t-2h$ by one, so the path cannot enter the initial times, and exterior planes are good. At each of depths $i=3K,\ldots,4K$, start a separate path going backwards to higher predecessors for $K$ steps, stopping at a fault if encountered. Each such step decreases $t-2h$ by three, so the premise holds at every point reached. These $K+1$ paths have distinct constant values $t+h(y)-2i$ of time plus height and hence are disjoint. One must be fault-free, since all are within depth $5K$ of the original root.

That fault-free path has $K+1$ bad points at strictly earlier times with pairwise distinct values of time minus height. From each, the induction hypothesis finds a fault in at most $4K$ further lower steps preserving its value of time minus height. These faults are distinct and lie within depth $9K$, a contradiction. This proves the claim.

**Late bad outputs.** Take $T=2DL+10K^2+3$. Any bad output at $T$ or $T-1$ implies a spontaneous fault within its past cone of depth $10K^2$. Indeed the claim finds a fault within $4K$. If it is not spontaneous, there was either a bad neighbour at the preceding round or a bad output of the same plane two rounds earlier. Apply the claim again at that bad point. Repeating to obtain $K+1$ faults would use depth at most $4K+K(4K+2)\le10K^2$. All the points under consideration satisfy the time premise since $h\le DL$, and successive faults occur strictly earlier. Hence one of the faults found must be spontaneous.

## Union bounds and the uncensored chain

Choose $K=\lceil d\log L/\log\log L\rceil$. The first estimate of (2) gives $\epsilon=O_d((\log L)^{-2d})$. There are $O_d(L^{D+1})$ possible cone roots up to $T$, with at most $C_d K^{2(D+1)}$ points per cone. The probability of faults at any $K$ specified points is at most $\epsilon^K$ by time ordering and conditional independence within a round. Thus the probability that sparsity fails is at most
$$
 C_d L^{D+1}\big(C'_d K^{2D+1}\epsilon\big)^K=o(1)
$$
because $2D+1-2d=-3$. The last two cones in time, **unioned over all spatial roots**, involve only $O_d(L^D K^2)$ points. The probability of a spontaneous fault there is at most
$$
 C_d L^D K^2 L^2 e^{-4d\beta}
 \le C_d K^2(\log L)^{-d^2}=o(1).
$$
Thus with probability tending to one the censored chain is all plus at the end of round $T$.

For clarity, removing the censoring can only improve this all-plus probability. Starting from the least state the density relative to equilibrium is decreasing. Each heat-bath kernel preserves this property by reversibility and attractiveness. Applying it increases the law in stochastic order by the nonpositive conditional covariance of a decreasing density and any increasing test, conditional on the other spins. Insert the missing updates one by one, using monotonicity of subsequent kernels, first for fixed clock sequences and then averaged. This is the censoring principle used also in #4146.

At time $TW$ every initial law for the uncensored chain, including the stationary one, therefore has mass $1-o(1)$ on the same all-plus state. This proves the worst-start bound. The method uses the small probability of a defect somewhere on a two-dimensional plane in (2), which is why it does not treat the whole low-temperature window.

## Reproduction

Run **python -B -X utf8 check.py** from this directory with the Python 3 standard library. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
