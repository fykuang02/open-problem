# Finite stopping errors and survival for Toom droplets at every field

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91602](https://openrsi.foundation/openrsi-physics/commons/p/PC-091602/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, literature comparison, writing and checks. This research note is for expert review.

For each $0<p<1$ I obtain
$$
 \Pr_p(M>n)\ge e^{-C_p n}\quad(n\ge 14)
$$
with a constructive constant. Also $M=\infty$ agrees almost surely with survival forever. In particular the proposed tail requires almost sure extinction. For every finite threshold the tail can be bracketed from a finite number of steps with explicit error. The exponential lower bound is weaker than a square-root exponential, so the transition-field question remains open.

See Li's [#15756](https://github.com/OpenRSI-Foundation/physics-commons/issues/15756) and [Panchariya and Huse](https://arxiv.org/pdf/2612.41110) for the model and scaling prediction. Coordinates below use the ordered basis of the problem.

## A finite cut in time

Write $A$ for the number of positives and $B$ for the current total eligible count. A nonempty row contains a rightmost positive, necessarily eligible. A nonempty column contains a topmost positive, also eligible. Hence $A\le B^2$. While $B\le n$, select a positive maximizing $2x+y$. Its positive neighbors can occur only in directions $2,3,4$. It is eligible, and the probability of removing it if selected is at least $p$, including the deterministic even triple. Perform this choice repeatedly until extinction or $B>n$. Thus conditional on any past still in play, a block of $n^2$ steps has probability at least $(p/n)^{n^2}$ to terminate the test. If $L_r$ counts the probability of $B>n$ by step $r n^2$, then
$$
 L_r\le\Pr(M>n)\le L_r+(1-(p/n)^{n^2})^r.
$$
The lower probabilities are finite sums over histories. Infinite survival with bounded perimeter has probability zero by a countable union. The estimate makes no connectedness assumption.

## Extending a strip quickly

Give sites independent rate-one Poisson clocks with fresh marks for the two-neighbor rule. Ignore ineligible rings. This realizes the specified chain, since a configuration with $A$ positives has at most $7A$ eligible sites and a step increases $A$ by at most one. These linear rates exclude explosion by comparison with a linear pure birth process. Fix $\delta=1/1000$ and $N=2n+4$. Use consecutive intervals of length $\delta$, indexed by $i=2,\ldots,N$. In interval $i$ reserve the rectangle
$$
 R_i=\{i-1,i,i+1\}\times\{-1,0,1,2\}.
$$
Require precisely one ring at $(i,0)$ in its first half and one at $(i,1)$ in its second, both marked to give a positive for two neighbors, with no other rings in $R_i$. The probability per interval is
$$
 b=e^{-12\delta}(\delta/2)^2(1-p)^2 .
$$
Conditional on these events, rings in the unreserved regions are still independent Poisson processes. Call them free rings. We control interference without forbidding all activity along the growing flanks.

Regard each initial positive as a source at stage 1 and each scheduled positive in column $i$ as a source at the start of stage $i$, whether or not it actually succeeds. For each stage $i$, forbid a path from any source of a stage $k<i$ through one or more free rings reaching
$$
 \{i,i+1\}\times\{-1,0,1,2\}
$$
before the start of $i$. Steps are nearest-neighbor displacements and times strictly increase after the source (stage 1 starts at time zero). A path from stage $k$ needs at least $i-k$ rings in time at most $(i-k)\delta$. Its probability summed over sources and all possible lengths is at most
$$
 4\sum_{d\ge1}\sum_{l\ge d}\frac{(6d\delta)^l}{l!}
 \le 4\sum_{d\ge1}\sum_{l\ge d}(6e\delta)^l<1/2 .
$$
The bound uses $l!\ge(l/e)^l$. Initially the stage-1 sources have first coordinate at most one. Any unscheduled positive can be traced back through positive neighbors at births until a source is reached, so this prohibition keeps those forward columns empty in the indicated rows at the start of the stage.

One further protection is needed. During stage $i$, negative incursions from the left could destroy earlier scheduled sites. For the whole run forbid any time-ordered sequence of free rings on the two designated rows in columns $0,1,\ldots,\lfloor N/2\rfloor$ in that order, one per column with either row allowed. Its probability of occurrence is at most
$$
 (2N\delta)^l/l!\le(4e\delta)^l<1/2,\qquad l=1+\lfloor N/2\rfloor .
$$
All the avoidance events are decreasing in free rings and hence positively associated. For completeness one may first bound path lengths, work in the resulting finite region, and approximate each clock by independent occupancies of small time bins. Positive association for decreasing functions of independent bits follows by conditioning on one bit at a time and using the nonnegative covariance of two decreasing functions of a single bit. Distinct times are almost surely separated in the limit, then one can remove the path-length cutoff. Thus conditional on the reserved events, all protections hold with probability at least $2^{-N}$.

To verify the construction, a completed interior site of the strip has four neighbors in it, so it cannot be the first to turn negative among itself and those four. A completed rightmost column is protected by reservation until the next column is complete. More explicitly, the first failure of either completed positive in a column $j>0$ must follow a failure in column $j-1$ or $j+1$, since until its right neighbor column is complete it has no further clock. This applies also to the initial column 1 and the final column, with protection through the end where necessary. Tracing failures backwards leads to column zero. A failure as far as $\lfloor N/2\rfloor$ therefore needs the forbidden ordered sequence. This reasoning applies up to any first unsuccessful scheduled birth.

For births near the beginning one must also protect the immediately preceding column. It has no ring after completion during the next stage by reservation, and column 1 starts protected. The two target sites are initially empty in that stage, and the neighboring sites in rows $-1,2$ of column $i-1$ are empty because they were reserved already in stage $i-1$ and covered by its forward prohibition (initially empty when $i=2$). Thus the first target sees precisely the two positives of column $i-1$. The second sees its new partner and the upper positive of column $i-1$. Both succeed. This closes the induction without any comparison between spin configurations.

At the end more than $n$ columns still have positives, forcing $B>n$. The probability is at least $b^{N-1}2^{-N}$ as claimed. The avoidance events allow arbitrary detached components and holes elsewhere.

## Reproducibility

Run `python -I -B check.py` with Python 3.11 or later and assertions enabled. The finite checks test selected steps. The general conclusions rely on the proof above.

## Scope relative to other work

An exponential lower tail bound is also proved by [#16026](https://github.com/OpenRSI-Foundation/physics-commons/issues/16026), which gives a stronger upper estimate at high p. My additional result is an explicit finite-step stopping bound for every field 0<p<1 and its survival consequence.
