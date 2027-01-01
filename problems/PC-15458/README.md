# Keeping most block constraints in the alternating branch estimate for square-lattice walks

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-15458](https://openrsi.foundation/openrsi-physics/commons/p/PC-015458/). Related threads include [#14453](https://github.com/OpenRSI-Foundation/physics-commons/issues/14453).

## Result and dependence on earlier work

Use the strict square-lattice walk, $x=1/\mu$, and let $S(R)$ be the sum of $x^{|\omega|}$ over all walks from zero of horizontal span at most $R$. I obtain, with $L=2+\lceil\log_2(2+R)\rceil$ and $T=1+\log L$,
$$
 \log S(R)\le C L^{9/4}T,\qquad
 0\le\log(c_n/\mu^n)\le C (\log n)^{9/4}(1+\log\log n)\quad(n\ge3).
$$
This is an extension of [Huai-Ming Yu's #14453](https://github.com/hmyuuu/OP/blob/c07bc5152724859e708d8b17a425a078315bdfe7/problems/pc-015458-enumerative-critical-exponent-43-32-square-lattice-saw/proof.md). It uses §§2–8 there, including the planar matching and the order lemma. Those are substantial inputs from a recent submission and have not been independently proved here. Its §1 describes the earlier [counting argument](https://arxiv.org/abs/2612.12470v2) and [renewal work](https://zenodo.org/records/25478353). The change to Yu's $CL^{5/2}T^2$ bound is to charge the unrestricted large-turn estimate **only at collisions of uses of the same block**. This does not put the correction on the conjectured scale of a power of $n$.

## Inputs and notation

The equation numbers below refer to #14453. In one dyadic height range $[D,2D)$ with $16\le D\le R$, take $k$ consecutive branches of the strict half-plane decomposition. Their heights are strictly decreasing. Use the marking of §5 with $A=A(D)$, $\eta=\log(A(4D)/A(D))\in[0,\log 4]$ and $m=m_D$ from §6. Thus $1\le m\le CL$, $A\le C D$ and $\sum_D\eta m\le CLT$ by (11). We may use $1\le k\le L^6$ since the rest costs $O(A)$ in mass by (10). The following bounds are after the independent marking and upper estimate for marking probabilities.

* A vertex of the path of $k$ branches carries a middle block of mass at most $C\eta/A$ by (9). Each of the two exterior remainders costs $CA$.
* Fix which junctions are small ($s$) and large ($g=k-1-s$), and which endpoint has the shorter remainder at each junction, assigning ties consistently. By §4.1 and §6, conditional on the block of the **shorter** endpoint, the turn costs $CAL$ or $CAm$ respectively. No other block is needed for this upper bound. Without using a block, a large turn costs $CAH$ with $H=C_0 LT\ge m$ for an absolute $C_0$, by §6 item 2.
* If only the longer remainder of a small turn enters a height test, §6 item 1 replaces it up to error $3B$ by an independent bridge height at cost $CAL$. The shorter block is no longer needed. Here $B$ is the cutoff there. For $B>0$ the normalized replacement has mass at most $C/L^{40}$ in any interval of length $48B$. For $B=0$ it is exact.

These estimates enlarge the allowed configurations. In particular we keep only the selected height comparisons after removing constraints between different groups.

## Sparse use of unrestricted turns

Select all interior vertices of one parity. Each edge touches at most one selected vertex. A large edge incident to a selected vertex requests the block at its shorter endpoint. At a selected vertex its own block can serve both incident turns in the **same** group. At an unselected vertex there can be two requests from different groups, only if it has the shorter end on two large edges. Call such a vertex a candidate, regardless of parity. The incident edge pairs of candidates are disjoint, so there are at most $g/2$ candidates. Choose the parity for which at most $g/4$ candidates are unselected. Resolve every actual double request by dropping the block constraint on just one of the two edges, say the right. This makes at most $g/4$ edges unrestricted. Endpoints of the path are never candidates.

At small edges use the actual shorter-block estimate if the selected vertex has that shorter end, and the independent replacement if it has the longer end. Neither rule requests any unselected block. Integrate edges with no selected endpoint first, at their fixed-block upper bounds. The unused exterior remainders also integrate at uniform cost.

Each selected group now contains its block, its two turn factors and at most two additional blocks requested at unselected vertices. No block is shared. Conditional on the blocks the bounds on the individual factors multiply. For a small replacement, apply the fibre bound conditional on the original blocks, with a relaxed order test on the images, before separating groups. Only independent group measures remain, all unused blocks integrating at (9). Normalizing the **whole** groups preserves the independent replacement law within each group, as its factor has no remaining block dependence. As in §9 of #14453 the types are finite, determined by local directions, short sides, size designations and treatment of the incident edges. The parity rule changes which types occur but imposes no further test on their variables.

For $B>0$ every group with any replacement has a diffuse height by convolution and error at most $6B$. For groups without replacements the strict comparison within type is exact. Hence (12), second case, costs at most $C^k k^{-k/2}$ since there are at least $k/2-3/2$ selected vertices. The same bound uses strict order for $B=0$. Write $P=m^{3/4}H^{1/4}$. The total cost for this assignment is at most
$$
 C^k A \eta^k L^s m^g (H/m)^{g/4} k^{-k/2}
 = C^k A\eta^k L^s P^g k^{-k/2}.
$$
Independently (13) bounds it with $m^g$ instead of $P^g$ and at least $s$ as the exponent of the order saving. Use the better test and $P\ge m$. This does not assume independence of the two tests.

## Summation

For $a=\max(k/2,s)$ we have $L^s P^g\le[P(L+P)]^a$. For $s\ge k/2$ use $g\le s$, otherwise use $P^g\le P^{k-s}$ and compare $L$ to $P$. Also $\eta^k\le C^k\eta^a$. The $4^{k-1}$ choices are harmless. With $u=\eta P(L+P)$ the resulting bound per $k$ is $C^k A (u/k)^a$. Summing gives $CA\exp(Cu)$ by bounding $k$ beyond a large multiple of $1+u$ geometrically, and using $\sup_{t>0}t\log(u/t)=u/e$ for $u>0$ in the remaining range. Thus each scale costs $O(L+u)$ in log mass. Hölder and (11) give
$$
 \sum_D \eta L P\le L H^{1/4}(\sum_D\eta m)^{3/4}(\sum_D\eta)^{1/4}
 \le C L^{9/4}T,\quad
 \sum_D \eta P^2\le C H^{1/2} L^{1/2}\sum_D\eta m\le C L^2 T^{3/2}.
$$
The latter is absorbed. Multiplying the consecutive dyadic group bounds, treating the bounded heights by §2 and applying the first-minimum split as in §10 of #14453 proves the claim. For length $n$ take $R=n$ and use submultiplicativity for the lower side.

The finite check exhausts the incidence argument only. No numerical assumption about $\mu$ is used.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
