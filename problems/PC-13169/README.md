# PC-13169 · Exponential localization of low-temperature minima and a monotone angular interval

**Partial answer to [the Potts surface-tension question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013169/).** For every fixed integer $q\ge3$ there are $c,C,\beta_0>0$ such that for $\beta\ge\beta_0$:

* Every minimizing unit normal lies within Euclidean distance $C e^{-c\beta}$ of a signed coordinate axis.
* Along $(s,s,1)/\sqrt{1+2s^2}$ the tension is strictly increasing for
$$
 e^{-c\beta}\le s\le 1-C/\beta .
$$

I do not prove exact axial minimality, monotonicity in the two remaining boundary layers, or the statements throughout the ordered regime. The proof retains the cost of small slopes by charging the interface count and FK component factors to edges transverse to the principal direction.

I use the FK normalization of the problem, $p=1-e^{-\beta}$ and the negative log disconnection probability divided by Euclidean area. For the surface tension framework see [Cerf and Pisztora on Potts partitions](https://www.numdam.org/article/AIHPB_2001__37_6_643_0.pdf) and [their FK construction, Sec. 4, Proposition 4.1 and Corollaries 4.3 and 4.6](https://sites.math.northwestern.edu/~auffing/papers/CerfPistora.pdf#page=32). In particular the homogeneous extension, also denoted by $\tau$, is convex and invariant under signed permutations. The FK construction applies for $p$ sufficiently close to one, where the slab condition and equality of free and wired percolation probabilities hold. See also the discussion of these hypotheses at the start of that paper.

## 1. Estimate for small slopes

Take a unit normal $\nu$ and arrange $v=|\nu_3|=\max_i|\nu_i|$, $w=|\nu_1|+|\nu_2|$. For all sufficiently large $\beta$ I show
$$
 \beta(v+w)-C\{ e^{-c\beta}+w\log(e/w)\}
 \le\tau(\nu)\le\beta(v+w), \tag{1}
$$
with zero logarithmic term at $w=0$. The upper bound follows by convexity and symmetry from $\tau(e_3)\le\beta$. Indeed a horizontal lattice cut in a square cylinder has $n^2+O(n)$ edges and each edge is conditionally closed with probability at least $e^{-\beta}$.

For the lower bound use the event $W$ of Proposition 4.1 cited above with unit square base dilated by $n$, in the plane of normal $\nu$ through the origin, and slab half-width $l=\sqrt n$. It gives a closed-edge witness within height $l$ separating the two ends of the infinite cylinder, with extra lateral pinning that we may ignore. We will encode a portion of this witness with controlled parity. Call direction-three edges vertical, and the other two directions horizontal.

### Reduction to edges with a parity rule

Choose the two transverse orthonormal side directions generically, so that the products of their corresponding components include both signs. This is possible by a rotation in the transverse plane because the sum of the products vanishes and they need not all vanish. This choice avoids spurious infinite components at digital corners. Indeed for either choice of signs of the two transverse coordinates, some signed coordinate step strictly decreases both signed coordinates by at least a fixed positive amount depending on the orientation. By choosing the signs from the current point one can reach transverse depth 20 inside the cylinder in a bounded number of steps from any point. Coordinates near zero can change sign but then remain far from the sides. Two deep points sufficiently far above the slab can be connected there by following a segment, rounding the coordinates at each lattice hyperplane crossing to stay within distance three of the segment. The same holds below. Thus the two high tails are each connected outside the slab up to a fixed height allowance. Any infinite component after deletion of the witness must reach one of them, since the base is bounded. Separation of infinity in the cited definition therefore separates these two tails.

Inside the cylinder label sites by whether they belong to the lower infinite component after removing just the witness edges. Outside assign the ordinary half-space signs. The disagreement edges inside are all closed. The full disagreement set on the lattice agrees with the ordinary half-space cut off a finite region and has even parity around each elementary plaquette.

Join disagreement edges whenever they share a plaquette. Discard all finite components in this adjacency graph. This preserves even plaquette parity since all disagreements on a plaquette are in the same component. It also preserves odd parity along every coordinate line transverse to the plane. In detail, each discarded component is a finite edge set with even plaquette parity. The parity of its intersections with two neighboring parallel lines is the same by summing the plaquette rule on a long rectangle with ends beyond its support. It is therefore zero by comparison with a distant line. Along any transverse line the original signs eventually differ at its two ends and only finitely many edges are disagreements, so removing the components preserves odd parity.

Write $S$ for the retained edges with both ends in the cylinder. There are $M$ of them, of which $h$ are horizontal. They are within the specified slab. For each coordinate $i$ with $\nu_i\ne0$, count the lattice lines in that direction meeting the base plane inside the square at distance at least $C_\nu(l+1)$ from its sides. All potential disagreements on such a line lie inside the cylinder, by taking $C_\nu$ large enough for the line to stay inside over the slab heights. The number of lines is $n^2|\nu_i|-o(n^2)$ by projection of the inset square onto the plane perpendicular to the coordinate, with lattice counting error $O_\nu(n)$ by a unit boundary strip. Hence
$$
 M-h\ge n^2 v-o(n^2),\qquad h\ge n^2 w-o(n^2). \tag{2}
$$
The errors need only tend to zero after division by area at each fixed orientation.

All retained edges outside $S$ sharing a plaquette with $S$ lie in a deterministic fringe of at most $B=O_\nu(n(l+1))=o(n^2)$ edges near the lateral sides within height $l+4$. Record their subset. Every component of $S$ connects to that subset since it came from an infinite component and $S$ is finite. These facts allow us to work solely with the closed edges in $S$ while paying a negligible boundary cost.

## 2. Entropy and FK weights

For fixed $M,h$ and $u\ge1$, the number of possible sets $S$ is at most
$$
 \exp\{C(1+u)(h+B)+C e^{-u}M\}. \tag{3}
$$
First record the fringe subset in at most $2^B$ ways and which of its at most $12B$ plaquette neighbors inside the cylinder belong to $S$. Use all these known interior edges as roots for a deterministic breadth-first exploration. For each visited edge examine its four incident plaquettes in a fixed order. At a vertical edge the default is the opposite vertical edge present and both horizontal edges absent. If no horizontal disagreement is on the plaquette, parity forces this default. Any other pattern is an exception, specified by at most eight choices of the other edges. At horizontal edges count all inspections as exceptions. The recorded pattern determines exactly which new edges in $S$ to queue.

There are at most $C(h+B)$ exceptional inspections since each can be charged to an incident horizontal edge of $S$ or to a recorded fringe edge, with bounded multiplicity. Weighting each exception by $e^{-u}$ gives the bound $e^{Cu(h+B)}(1+8e^{-u})^{4M}$ on the number of words, proving (3).

For fixed $S$ the FK probability satisfies
$$
 \Phi(S\text{ closed})\le
 \exp\{-\beta M+C_q(h+B)+C_q e^{-\beta}M\}. \tag{4}
$$
Condition on the exterior of $S$. Let $r$ be the number of component mergers if all edges of $S$ are opened in that exterior, with the prescribed wiring. The conditional probability all are closed is at most $(1-p)^M q^r$. Indeed the conditional partition function relative to the all-closed component count is a Bernoulli average of $q^{-\text{mergers}}$, bounded below by $q^{-r}$.

Open the edges in exploration order. Each root and each discovery by an exceptional inspection costs at most one merger, giving at most $C(h+B)$ such costs. When a new edge is discovered by a default inspection, both connecting horizontal edges are outside $S$. If open they connect its two endpoints to the endpoints of the already opened parent, so no merger is needed. Thus
$$
 r\le C(h+B)+C\sum_{e\in D}\mathbf1_{\{e\text{ closed}\}},
$$
where $D$ is a deterministic set for this $S$ of at most $CM$ exterior edges, with the constant absorbing the bounded repetition of each edge. One can take all exterior horizontal edges sharing a plaquette with $S$. Single-edge conditional closure probabilities are at most $(1-p)q/[p+(1-p)q]\le q e^{-\beta}$. Iterating that bound, or expanding the product, bounds the expectation of $q$ to the power of the random term by $(1+C_q e^{-\beta})^{CM}$. This proves (4) in finite volume with arbitrary wiring and then in the infinite-volume limit. The saving over a separate factor $q$ at each cut edge is important at very small slope.

## 3. Optimizing the comparison

Sum (3) times (4) over $M,h$ satisfying (2). There are only polynomially many count pairs, as $S$ lies in the finite slab. With $C_q$ enlarged, the exponent is at most
$$
 -[\beta-C_q(e^{-u}+e^{-\beta})]M+C_q(1+u)h+O_{q,u}(B).
$$
For $1\le u\le c_0\beta$ with sufficiently small fixed $c_0>0$, the coefficients of both $M-h$ and $h$ are negative at large $\beta$. Pass to the area limit and use (2). We obtain
$$
 \tau(\nu)\ge\beta(v+w)-C_q[e^{-u}+e^{-\beta}+(1+u)w].
$$
Use $u=\min(c_0\beta,1+\max(0,\log(1/w)))$ with the first option for $w=0$. This proves (1) uniformly in direction.

Since $|\nu_i|^2\le v|\nu_i|$ for $i=1,2$, we have $1-v\le vw/(1+v)\le w/2$. Thus $v+w\ge1+w/2$. Any minimum has $\tau(\nu)\le\beta$, so (1) forces $w\le C e^{-c'\beta}$ for some $c'>0$. Indeed for $w\ge e^{-c'\beta}$ with sufficiently small $c'$, the two error terms together are less than $\beta w/2$. This proves the localization claim.

Let $F(s)=\tau(s,s,1)$ with the homogeneous convention. It is convex and $F(0)\le\beta$. For $0<s\le1$, (1) gives
$$
 F(s)\ge\beta(1+2s)-C[e^{-c\beta}+s\log(e/s)] .
$$
At differentiability points, $(1+2s^2)F'(s)-2sF(s)$ is bounded below by
$$
 \frac{F(s)-(1+2s^2)F(0)}s
 \ge 2\beta(1-s)-C[e^{-c\beta}/s+\log(e/s)] .
$$
The lower bound is positive for $e^{-c'\beta}\le s\le1-C'/\beta$ after choosing $c'$ sufficiently small and $C'$ sufficiently large. Use $s\le1/2$ and $s\ge1/2$ separately. Dividing by $(1+2s^2)^{3/2}$ and integrating proves strict increase of the normalized tension, since a finite convex function is locally absolutely continuous.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The test enumerates the nonempty parity cuts and exterior bond states of a cube to check the encoding and rank saving.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
