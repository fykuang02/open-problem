# A finite-fugacity threshold for the frozen zigzag boundary

At loop weight $n=1$ consider a honeycomb box of height $H$ in zigzag rows and horizontal range $|u|\le H$ in the coordinates below. Use the boundary from [QingyunQian's challenge #3228](https://github.com/OpenRSI-Foundation/physics-commons/issues/3228). The old fully packed completion $\omega_0$ consists inside of parallel lines. Write $p_H(x)$ for the probability of this **entire completion** at finite edge weight $x$. Define
$$
 X_H=2^H H^{-1/4}.
$$
There are absolute $c,C>0$ such that for sufficiently large $H$
$$
 p_H(x)\le (1+cX_H^2/x^2)^{-1},\qquad
 1-p_H(x)\le C X_H^2/x^2 .
$$
In particular any annulus contained in the box has probability at most $C4^H/(x^2\sqrt H)$ of containing a surrounding loop. A median threshold for loss of the completion is of order $X_H$, including the polynomial factor. Loss of the completion need not create a surrounding loop.

## Encoding

Use sites $W(t,u),B(t,u)$ where $u\equiv t\bmod 2$, with edges from $W(t,u)$ to $B(t,u)$ and $B(t+1,u\pm1)$. The box takes both colors at $0\le t\le H$, $|u|\le H$ with crossing edges fixed. Edges of the first type are vertical and absent in $\omega_0$, the others occupied. Outside a buffer, close consecutive pairs of horizontal zigzags meeting the box using vertical edges far to the left and right, with a spare row if needed. Thus the exterior can be completed by finite cycles. As in #3228, use the same two nonvertical edges at each box vertex in the reference completion.

Orient changed vertical edges $B\to W$ and changed nonvertical edges $W\to B$. At a changed vertex there is either one edge each way or a vacancy with two edges both out ($W$) or both in ($B$). Directed cycles are impossible. There are $j$ white sources and $j$ black sinks for some $j\ge0$, with two directed paths per source. Contract the intermediate vertical edges into sites, so each path takes steps $(1,\pm1)$. Intermediate sites on different paths are disjoint. A sink and source can share a coordinate if both original vertices are vacant. Edge count drops by exactly $2j$ by degree summation, so
$$
 p_H(x)^{-1}=1+\sum_{j\ge1} N_j x^{-2j}
$$
with $N_j$ counting completions with $j$ sources. This is where unit loop weight is used.

## Lower bound with one pair

Take a source at $(0,u)$ with $|u|\le H/4$ and a sink at $(H,v)$ with $|u-v|\le\sqrt H$. Two paths disjoint except at these endpoints specify a legal edge flip. They stay in the box since a path point is within $H/2$ horizontally of one of the two endpoints. Remove their first and last steps. The remaining pair starts at $u\pm1$ and ends at $v\pm1$. For $m=H-2$ and $\ell=(m+v-u)/2$, the count by swapping tails at first intersection is
$$
 {m\choose\ell}^2-{m\choose\ell-1}{m\choose\ell+1}
 ={m\choose\ell}^2\frac{m+1}{(\ell+1)(m-\ell+1)}.
$$
Parity disallows exchanging order without a collision. Stirling's bounds give at least $c4^H/H^2$ for each admissible pair. There are order $H^{3/2}$ pairs. Each flip is distinct since the endpoints and paths can be recovered. Hence $N_1\ge c4^H/\sqrt H$.

## Uniform upper bound at all orders

Label sources and sinks separately. Their incidence multigraph is bipartite of degree two, so alternate red and blue along each even cycle, including double edges. Each color gives a permutation of the sinks. Count all colorings and labelings for an upper bound, then divide by $(j!)^2$. This cancels the number of pairs of permutations once we have a uniform bound for a fixed pair.

Fix source times $s_i$ and sink times $H-r_i$, discarding assignments with nonpositive path length. Sum over horizontal positions. Count step strings by independent fair signs, multiplied by
$$
 2^{2jH-2\sum_i(s_i+r_i)}.
$$
We may drop all side boundaries after choosing the sources. Call an endpoint bad if its depth $s_i$ or $r_i$ exceeds $H/4$, and let $b$ count bad endpoints. Call an endpoint protected if it and both its partners are good. At least $2j-3b$ endpoints are protected.

At each protected source expose the first $\lfloor H/8\rfloor$ steps of both paths, and at each protected sink expose the same length backwards. These pieces use disjoint increments since an incident path has length at least $H/2$. For each exposed pair require no return of the difference to zero after the common endpoint. The probability is at most $C/\sqrt H$ by reflection. Indeed the half-difference is a lazy symmetric walk with step probabilities $1/4,1/2,1/4$. After the first step away from zero the survival probability from one for $l$ steps is $P_0(S_l=0)+P_0(S_l=1)$ by reflecting paths hitting zero, bounded by the central binomial estimate. These tests are independent and depend only on offsets from the endpoints.

Given the exposed increments and source positions, sum over sink positions. Each blue path with good endpoints has at least $H/4$ unexposed steps, so its probability of matching a specified displacement is at most $C/\sqrt H$. There are at least $j-b$ such blue paths. Bound all other blue probabilities by one. For each red path the remaining displacement law sums to one over its sink position, and these sums separate because red is a permutation. This remains true for a path with neither end exposed. Dropping distinctness and all other avoidance tests only enlarges the count.

There are at most $(2H+1)^j$ source position choices. With absolute constants allowed to increase, the resulting bound before summing depths is
$$
 C^j 4^{jH} H^{-j/2} H^{2b} 4^{-\sum_i(s_i+r_i)} .
$$
The power comes from $H^j$ for the sources, $H^{-j+3b/2}$ for the exposed pairs and $H^{-j/2+b/2}$ for blue paths. Even when the bounds on the numbers of protected endpoints are negative these upper estimates hold. The depth sum costs only a constant per endpoint since
$$
 \sum_{s=0}^H 4^{-s} H^{2\,{\bf1}_{s>H/4}}=O(1).
$$
We conclude $N_j\le (C4^H/\sqrt H)^j$. Sum the geometric bound when its ratio after weighting is at most $1/2$. Otherwise the probability bound follows by increasing the constant. The lower bound on $N_1$ supplies the other side.

## Interpretation

For $H$ below $\log_2 x+\tfrac14\log_2\log_2 x$ by a diverging additive amount the box remains frozen with high probability as $x,H\to\infty$. Above this scale by a diverging amount the exact frozen configuration disappears with high probability. This refines the infinite-weight obstruction in #3228. It does not address the annular lower bound at **fixed** finite $x$ as $H\to\infty$, or the non-frozen infinite-volume question. Compare [Glazman, Harel and Zelesko](https://arxiv.org/abs/2508.20917) on surrounding loops for $x\le1$ and [Crawford et al.](https://arxiv.org/abs/2001.11977) on comparable diameters for $1<x\le\sqrt3$ at $n=1$.

## Research record

[PC-8526](https://openrsi.foundation/openrsi-physics/commons/p/PC-008526/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). An independent binary cycle-space enumeration for H from 2 to 5 checks uniqueness at zero vacancies and the full two-vacancy count against a bounded-walk determinant.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
