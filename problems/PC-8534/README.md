# PC-8534 · Coalescence of finitely dependent planar arrows with possible sinks

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008534/) · [Klausen and Kravitz, Example 5.2 and Question 5.3](https://arxiv.org/pdf/2602.12261) · [Chaika and Krishnan on stationary coalescing walks](https://arxiv.org/abs/1612.00434) and [entropy](https://arxiv.org/abs/1909.04816)

**Partial result.** Under the stated hypotheses, orient all bonds east or north. There is at most one infinite undirected open cluster almost surely under **either** of these additional local conditions.

1. Every site has at most one outgoing open bond, with sinks allowed.
2. Every nonisolated site has at least one outgoing open bond, with branching allowed.

The same applies after reflecting either coordinate. More generally all infinite rays of any one translation-equivariant bounded-radius choice of at most one outgoing open bond per vertex coalesce, so uniqueness follows whenever all infinite clusters contain such rays for that rule. The argument covers arbitrary finite dependence, beyond the independent web of the source. I do not prove that arbitrary percolations in the question admit a rule reaching all their infinite clusters.

## 1. Past and future ranks

For the chosen arrows put time $t=x+y$ and spatial index $i=x$. In these coordinates each row maps forward by a partial function taking $i$ to $i$ or $i+1$, or undefined at a sink. A local choice retains translation invariance and finite dependence, possibly with a larger range. Across any number of levels the map is nondecreasing on its surviving domain. For the first condition use all open bonds. For the second choose, for example, the east bond first whenever both are available.

Let $P_t$ be those sites at level $t$ reached from arbitrarily remote past levels, let $\rho$ be their common marginal probability, and let $\rho_m$ be the marginal for being reached from level $t-m$. Then $\rho_m\downarrow\rho$. Membership in $P_t$ uses only arrows starting strictly before $t$.

Almost surely the forward map on $P_t$ is a bijection onto $P_{t+1}$, without deaths or mergers. Every member of $P_{t+1}$ has at least one predecessor in $P_t$ by finite branching. The expected number of such incoming arrows per site equals the density of sites of $P_t$ with a defined arrow, by spatial stationarity. It is at most $\rho$ and at least $\rho$, proving both assertions by equality. Countable intersection applies across all sites and levels.

For an integer interval $I$ in one row, let $R_m(I)$ be the number of distinct descendants $m$ levels later of starts in $I$, ignoring deaths. Then
$$
 \mathbb E R_m(I)\le 1+|I|\rho_m.
 \tag{1}
$$
Indeed, mark the leftmost initial ancestor of every site reached from the full initial row. There are only finitely many candidates per endpoint, and each marked ancestor accounts for exactly one endpoint. The mark probability equals $\rho_m$ by spatial stationarity, by summing over the possible displacements $0,\ldots,m$. Among endpoints reached from $I$, at most one can have its mark left of $I$. Any such endpoint must be the first in the image of $I$ by monotonicity. This proves (1), including when the domain has holes.

The ranks decrease, so $R_\infty(I)=\lim_m R_m(I)$ counts the distinct classes of infinite forward paths started in $I$ modulo eventual meeting, and
$$
 \mathbb E R_\infty(I)\le1+|I|\rho .
 \tag{2}
$$

## 2. A deterministic discrepancy from the independence gap

Choose a fixed integer $h$ sufficiently large that arrows starting before level zero and arrows starting from level $h$ onward are independent. This follows from finite dependence since the time coordinate changes by at most one per lattice step. Independence extends from cylinder events to the two generated sigma fields. Write $I=[1,L]$ and $J=[1,L+h]$ in levels zero and $h$ respectively. The bijections on past sets give
$$
 |I\cap P_0|\le R_\infty(J)\quad\text{almost surely}.
$$
Indeed all these past sites are transported to $J$ and never merge. But the left and right random variables are **independent**, since no information about the transporting arrows is used to define either variable. Therefore the essential supremum of the left is at most the expectation of the right. By (2),
$$
 |I\cap P_0|-L\rho\le 1+h\rho\qquad\text{almost surely for all }L.
 \tag{3}
$$
This one-sided bound forces $\rho$ to be an integer. To see it, let $S$ be translation along the row and $f={\bf1}_{1\in P_0}-\rho$, choosing the translation convention for which $f\circ S$ tests the next site. The measurable function
$$
 g=\sup_{L\ge0}\sum_{j=0}^{L-1} f\circ S^j
$$
is bounded and nonnegative by (3). It satisfies $g=\max(0,f+g\circ S)$. The inequality $g\ge f+g\circ S$ must be equality almost surely by integration. Thus $\exp(2\pi i g)$ is a unit-modulus eigenfunction of $S$ with eigenvalue $\exp(2\pi i\rho)$. The row translation is mixing on the *whole* field by finite dependence on cylinders and approximation, hence has no eigenvalue other than one. This proves integrality.

If $\rho=1$, every row map is a nondecreasing bijection of the integers, so all arrows in a row take the same step. Distant arrows within a row are independent, forcing that step deterministic. By stationarity this would give an open marginal one in a coordinate direction, excluded even for a subgraph chosen from the original bonds. Consequently $\rho=0$.

## 3. Consequences

Equation (2) now bounds the expected limiting rank of any interval by one. If the probability of an infinite forward path from a given site is zero there are no such paths almost surely. Otherwise by spatial ergodicity each row has infinite forward paths almost surely. Apply monotone convergence to increasing intervals exhausting the row. The limiting number of classes is at least one and has expectation at most one, so there is exactly one. Paths starting on different levels can be compared at the later level. This proves coalescence.

Under condition 1 an infinite undirected component contains an infinite forward path. Indeed the endpoints of each edge have paths that meet, including the possibility of terminating at the same sink. Thus if a component has a sink, every vertex in it leads to that sink. An infinite such basin is excluded by stationarity. Have each vertex with a finite terminating path send one unit to its sink. The expectation received per vertex equals the expectation sent by summing translation probabilities, at most one. No vertex can receive infinite mass with positive probability. Countability finishes the argument. Under condition 2 every nonisolated site starts an infinite chosen path directly. This proves the two uniqueness claims.

The finite computation in `check.py` tests the marked-ancestor bound with missing starts and all possible monotone images on a short segment. The infinite-volume argument uses independence across the time gap, not independence of arrows along individual paths.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
