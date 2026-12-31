# Uniform strict decrease of first-return probabilities at strong west bias

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91353](https://openrsi.foundation/openrsi-physics/commons/p/PC-091353/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and checks. Partial result for independent review.

## Statement

In [#13194](https://github.com/OpenRSI-Foundation/physics-commons/issues/13194) let $C_T(p)$ be the probability of a positive return by time $T$. For all integer $T\ge2$, including the infinite horizon,
$$
 C_T'(p)<-1/2\quad(0.99994\le p<1).
$$
The infinite-horizon derivative is ordinary. In particular the walk is almost surely transient on $[0.99994,1]$. The proposal checks all biases through time 16 and gives transience for $p>1-256^{-3}$. The single-threshold question at intermediate biases remains open. [#14682](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682) concerns the different issue of roundness at uniform bias.

## A perimeter bound

Write $\epsilon=1-p$, $q=\epsilon/3$. Use the balanced component argument of [Bou-Rabee and Peres, Section 6](https://arxiv.org/pdf/2608.23545#page=24). In a first-return path each directed edge occurs at most once. Indeed at a first fifth departure a nonorigin would already need five incoming edges, and the origin departs only once. Let $k$ count departures and $S=\{k>0\}$. Incoming and outgoing degrees agree. Each king-connected component $U$ of $1\le k\le3$ has total outgoing displacement zero. To see this, edges between $U$ and full sites $H=\{k=4\}$ are used both ways by balance across the cut of $H$. Internal edges of $U$ then balance. Along the boundary of the union of unit squares centered at $H$, orient exposed sides with $H$ on the left. They form directed cycles. The outer neighbors along each cycle have $1\le k\le3$ and form a king-connected set. Thus the inward normals belonging to $U$ sum to zero by summing entire cycles.

Choose $U$ containing the interior sites on the exterior boundary of $S$. These sites are partial since each lacks a neighbor in $S$, and are king-connected. Here are details of the latter fact. Fill all finite nearest-neighbor holes, so both filled set and complement are nearest-neighbor connected. The separating square sides have even degrees and contain a simple polygonal cycle. Every separating side must be on that cycle since center-to-center paths within either class cannot cross it, and the two classes occupy opposite sides. Filled holes never meet the exterior across a side. In particular $U$ contains sites realizing every coordinate extremum of $S$ and touches every column and row in its bounding rectangle. Thus for $m=|U|$,
$$
 |S|\le m^2,\qquad U\subset[-m,m]^2.
$$

The minimum possible sum of coordinates of the outgoing displacement over partial degrees is $1,-1,-2,-1$ for initial directions $W,N,E,S$ respectively. Denote this weight by $w$. Consequently $\sum_U w\le0$ and there are at least $m/3$ non-west sites in $U$. A specified set of size $m$ has probability at most
$$
 (\mathbb E\,29^{-w})^m=(p/29+q(58+841))^m
$$
of passing the weight test.

The number of king-connected sets of size $m$ containing a given site is at most $(7/6)^2(7^7/6^6)^m$. Indeed each set has at most $6m+2$ outside neighbors by counting edges along a spanning tree. In independent site percolation with density $1/7$ the event it is the cluster of the given site has probability at least $7^{-m}(6/7)^{6m+2}$, and the events are disjoint. Thus throughout the indicated interval the probability of a returning path with exterior component size $m$ is bounded by
$$
 (2m+1)^2(7/6)^2(0.94)^m .
$$

## Derivatives

Each first-return path has weight $p^{a}q^{d}$, with $a,d$ the numbers of distinct west and other sites of departure. Its logarithmic derivative is $a/p-d/\epsilon$. Since $a+d\le m^2$ and $d\ge m/3$, positivity requires $m>p/(3\epsilon)>5000$. The entire positive derivative contribution is bounded by
$$
 \sum_{m\ge5000} (m^2/p)(2m+1)^2(7/6)^2(0.94)^m<1/100.
$$
The separate two-step term $2pq+2q^2$ has derivative below $-0.66$. This proves the result, including the infinite horizon by locally uniform absolute convergence of the derivative series (use $m^2(1/p+1/\epsilon)$ on compact subintervals and the same geometric estimate, which extends slightly past the left endpoint). The infinite sum tends to zero at $p=1$ by domination and finiteness at fixed $m$ since paths have length at most $4m^2$.

Strict decrease implies a positive chance of no return at every interior point, and at the left endpoint use the same geometric estimate with $0.94$ on a slightly larger interval, where the derivative proof still applies. The finite-change zero-one argument in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13194) gives almost sure transience. At $p=1$ the walk goes north forever.

Run `python -B check.py` here for the finite checks.
