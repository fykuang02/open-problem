# A local nucleation scale and a Poisson crossover for filling the torus

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90605](https://openrsi.foundation/openrsi-physics/commons/p/PC-090605/) · Research extension · Pending independent review

## Result

Consider the ordinary modified nearest-neighbour rule of [#4501](https://github.com/OpenRSI-Foundation/physics-commons/issues/4501), with independent initial infections of probability $p$. The A result [#5612](https://github.com/OpenRSI-Foundation/physics-commons/issues/5612) answers the third-coefficient question. [#5856](https://github.com/OpenRSI-Foundation/physics-commons/issues/5856) addresses existence and [#8827](https://github.com/OpenRSI-Foundation/physics-commons/issues/8827) gives finer time tails. I examine a different observable, the multiplicative finite-size window for complete infection of an $n$ by $n$ periodic torus. The main comparison below only uses elementary rectangle growth. The connection to the third coefficient additionally uses [#5612](https://github.com/OpenRSI-Foundation/physics-commons/issues/5612).

Write $L=\log(1/p)$, $k=\lceil100L/p\rceil$, $w=\lceil p^{-4}\rceil$. Call a rectangle a witness if it fills from its own initially infected set and the sum of its two side lengths (in sites) belongs to $[k,2k]$. Set
$$
 u=\Pr(\text{a witness is contained in }[1,w]^2),\qquad R=w/\sqrt u .
$$
This normalization is a **single finite product-measure probability**, counting a tile at most once regardless of witness multiplicity. If $n/R\to x$ with $0<x<\infty$, then
$$
 \Pr(\text{complete torus infection})\longrightarrow 1-e^{-x^2}. \tag{1}
$$
Moreover the infection time $\tau$ at the origin in the infinite lattice satisfies
$$
 \Pr\{pR<\tau<p^{-6}R\}\to1. \tag{2}
$$
Thus (using [#5612](https://github.com/OpenRSI-Foundation/physics-commons/issues/5612)) with $a=\sqrt{2+\sqrt2}$ and $c$ the exact constant in Theorem 1 of its [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/b0e18c65d8cbb79d14229cbeb6852de7cdaf251a/pc-90605/proof.md),
$$
 \log R=\pi^2/(6p)-[aL/2+c+o(1)]/\sqrt p .
$$
Indeed (2) changes the rescaled time variable by $O(\sqrt p L)$ with high probability, and $R$ is deterministic. Such a log expansion by itself cannot replace $R$ in (1), which requires relative precision. No limiting law for $\tau/R$ is claimed.

## Geometry and coarse bounds

The rectangle argument is in the tradition of the Aizenman–Lebowitz lemma, see [Hartarsky, Maura and Teixeira, §2](https://arxiv.org/abs/2612.27602v1). Start with infected singleton rectangles, merging any two at sup-distance at most one to their bounding rectangle. The merger is valid because any set connected by horizontal, vertical or diagonal steps fills its bounding rectangle. Add its sites in connected order. A new site alongside a filled rectangle propagates along the side, and at a diagonal corner the two other sites of the elementary square fill first. Conversely, a separated collection of rectangles cannot create any further infection, since two perpendicular witnesses for an update are sup-neighbours. Side sums at a merge are at most the sum of the parental values. A first crossing of any level $h>2$ therefore has side sum in $[h,2h]$. For the torus stop at the first crossing of $k$ and use adjacent lifts of the two rectangles. Their bounding side lengths are at most $2k<n/2$ in the regime considered, so this is an ordinary witness, possibly crossing a seam. Complete infection requires such a crossing because a separated collection of smaller rectangles cannot tile the connected torus.

We have $e^{-C/p}\le u\le e^{-c_0/p}$ for some absolute positive constants. For the upper bound extract a rectangle at $h=\lceil1/(40p)\rceil$ inside a witness. Its longer side is at least $h/2$, and the lines indexed by that side must each initially contain an infection (an empty entire line stays empty in the restriction). Their hit probabilities are at most $2hp<1/10$ for small $p$. The number of rectangles is polynomial in $1/p$. For the lower bound grow a square from its infected corner, extending at each step via a new column and a new row, each hit on at least $j$ sites when extending from side $j$. All these strips are disjoint and the corner at the far end fills by the rule. Stop at side $k$. The probability is at least
$$
 p\prod_{j\ge1}(1-e^{-pj})^2\ge p\,e^{-\pi^2/(3p)}
$$
by comparing the decreasing function $-\log(1-e^{-t})$ to its integral.

## Independent tiles and seam loss

Tile the torus with $\lfloor n/w\rfloor^2$ disjoint $w$-squares, leaving thin remainders. The number containing witnesses has binomial law with parameter $u$, hence converges to Poisson of mean $x^2$. To compare with arbitrary witnesses choose a uniform translation of the tiling independently. Given a configuration with a witness, select one by a fixed rule before choosing the shift. The chance it is missed is at most $2(w/n+2k/w)$ by counting bad offsets in each coordinate. By stationarity the unconditional discrepancy is the same at any fixed shift. This controls the event of existence without any bound on the number of overlapping witnesses.

For a tile require also that every horizontal and vertical segment of length $\lfloor k/2\rfloor$ in it is hit initially. Failure has probability at most $2w^2 e^{-p\lfloor k/2\rfloor}=o(1)$, also conditionally on witness existence by positive association of product measures. Such a tile fills. First extend the shorter side of the witness using the other side, then extend both to the whole tile by successive lines. The number of these successful disjoint tiles is again binomial, with probability $u(1-o(1))$. Globally every segment of $w$ sites is hit with high probability by the bound $2n^2e^{-pw}=o(1)$. One full tile then fills the torus by adding columns and rows. These upper and lower comparisons give (1).

## Infinite-lattice comparison

In a box of radius $t$ the probability of any witness is at most $C(1+t/w)^2u$, using overlapping tiles with spacing $\lfloor w/2\rfloor$ covering every possible witness. If $\tau\le t$, finite propagation yields an internally filled rectangle containing zero inside the box. For side sum at least $k$ this gives a witness. For side sum between $h$ and $k$, repeat the $h$ estimate in the polynomial-size neighbourhood of zero. For smaller rectangles the union bound over the longer side $b$ is at most
$$
 \sum_{b\le h}2b^3(pb)^b=O(p)
$$
by $pb<1/10$. Taking $t=\lfloor pR\rfloor$ proves the lower tail.

In the box of radius $\lceil R/p\rceil$, the expected number of successful disjoint tiles tends to infinity like a constant times $p^{-2}$, and independence gives existence with high probability. All length-$w$ segments there are hit with high probability by the previous union bound. A successful tile fills within $w^2$ synchronous steps since each unfinished step adds a site. Slide a full square horizontally and then vertically to cover zero. Each new line takes at most $w$ steps. Total time is $O(w^2+wR/p)<p^{-6}R$ for small $p$. This proves (2) without invoking any asymptotic expansion of the time.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [dated record](log.md). The finite tests do not establish the asymptotic claims. OpenAI Codex assisted with literature comparison, the mathematical argument, programming, checks and drafting. No independent human review of this note is claimed.
