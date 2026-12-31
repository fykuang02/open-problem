# A diverging gain over the odd-torus escape bound

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91516](https://openrsi.foundation/openrsi-physics/commons/p/PC-091516/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and checks. Partial result for independent review.

## Result

For the full-density single-edge model of [#15274](https://github.com/OpenRSI-Foundation/physics-commons/issues/15274), let $a(r)$ be the probability that the oriented ray reaches sup distance $r$ from its tail before closing. Write $F(r)=r^2a(r)$. Then
$$
 \lim_{r\to\infty}F(r)=+\infty,\qquad
 \#\{k\ge1:F(2^k)\le M\}\le C M^4\log^2(2M)\quad(M\ge2).
$$
This rules out saturation of the parity bound even on sparse scales. It permits $a(r)\to0$ and leaves infinite survival open.

We use the parity argument of [Brisbourne and Grenfell, Theorem B](https://hexagonmath.org/pdf/2612.06625v1) and the idea of testing tortuosity by straight runs as in [Aizenman and Burchard](https://arxiv.org/abs/math/9801027). The proof below is self-contained. A small $F$ at a single scale makes straight runs unlikely there, with no assumption on neighboring scales. A winding circuit has a finite budget for bends summed over all scales.

## A local straightness test

Throughout, $C,c$ denote positive absolute constants, allowed to change. Fix $M\ge2$, a dyadic $r$ with $F(r)\le M$, and
$$
 s=\lfloor b r/\sqrt M\rfloor,\qquad
 L= r\,2^{\lceil\log_2(K M\log(2M))\rceil}.
$$
Take $b>0$ small, and restrict to $r$ with $br/\sqrt M\ge10$. Take a small absolute $\eta>0$ and then $K$ sufficiently large. All distances below are sup distances except in the energy calculation.

A cube of radius $4s$ has probability at most $Cs^2a(r)\le1/2$ of admitting an outward boundary edge whose forward ray travels distance $r$ from that edge's tail. This follows by counting edges, rotation symmetry and choice of $b$. The test only reads sites within distance $2r$ of the cube center. These facts apply also locally on a torus of odd side $N\gg L$ since the sites read are distinct modulo $N$ in each such neighborhood.

Tile the torus by rectangular cells with sides between $L$ and $2L$ by partitioning each axis. Mark a cell if there is a matched edge-simple path of length $L$ whose chord meets its $L$-neighborhood, has length at least $\eta L/M$, and whose linear interpolation stays within $s$ of the chord **at corresponding times**. Use a local lift. The event reads only the $4L$-neighborhood, since the path stays there.

Its probability is at most
$$
 C(1+L/s)^6\exp[-c\eta L/(Mr)].
$$
Indeed round each chord endpoint to a grid of mesh $s$ in the lift. Along that rounded chord place at least $c\eta L/(Mr)$ centers spaced $6r$ apart, at least $6r$ from each end, rounding centers to lattice points. At the corresponding times the path visits the radius-$4s$ cubes, allowing one unit to reach an integer time. After each visit the path continues far enough toward its endpoint to witness the outward-edge test there. The matching forces the continuation and edge simplicity precludes premature closure. For a fixed rounded chord the tests are independent by separation. Union over rounded endpoints proves the estimate. Since $L/s\le C_b K M^{3/2}\log(2M)$, the marking probability can be made smaller than any fixed positive constant uniformly by increasing $K$.

## From cells to a cost in bends

With probability at least $1-C\exp(-cN/L)$, **every** connected set of at least $N/(5L)$ cells (corner contacts allowed) has fewer than half marked. Indeed the number of connected sets of $m$ cells is at most $C(N/L)^3 26^{2m}$ by a tree traversal. From any specified half one can greedily extract $cm$ cells with disjoint $4L$-neighborhoods, by bounded packing. Union over subsets costs at most $2^m$, absorbed by the choice of marking probability. Sum the geometric series.

Consider any winding circuit of length $T\le 48MN$, lifted and parametrized at unit speed. Replace successive full time blocks of length $L$ by their chords and join the remaining tail by one last chord. This polygon covers a full coordinate circle, hence visits at least $N/(2L)$ cells. On the event just proved, at least $N/(4L)$ visited cells are unmarked. The polygon has length at least $L$ in the $L$-neighborhood of each such cell, since it must get out of that neighborhood. These neighborhoods have bounded overlap. Thus chords touching those neighborhoods have total length at least $c_0 N$ for an absolute $c_0>0$. The final chord costs at most $L$, and all full chords shorter than $\eta L/M$ cost at most $48\eta N$. Choose $\eta$ so $48\eta<c_0/4$ and restrict $L\le N/B$ for a sufficiently large absolute $B$. At least $cN/L$ full blocks have deviation from their time-linear chord exceeding $s$.

Here is the deterministic energy estimate. Extend the lifted curve $g$ constantly to the next dyadic time. On dyadic intervals $I$ write $d_I$ for the maximum Euclidean deviation from the time-linear chord. Then
$$
 \sum_I d_I^2/|I|\le C T .
$$
It suffices to use intervals of length at least one. For such $J$ let $e_J$ be the squared $L^2$ norm on $J$ of the change in mean velocity upon passing to its two halves. The changes are orthogonal so $\sum e_J\le T$. At depth $j$ below $I$ the change of the piecewise linear interpolant in sup norm is at most $\sqrt{2^{-j}|I|}\sqrt{\sum_{J\subseteq I,\ |J|=2^{-j}|I|}e_J}$ by integration within one child partition. Sum over $j$ and apply weighted Cauchy with weights $2^{-j/2}$. On summing over $I$ each $e_J$ is charged a geometric series from its ancestors, as required.

## Parity closes the estimate

Take any integer $R\ge2$ with $F(R)\le M$, and set $N=2R-1$. On this torus a coordinate seam has odd size, so a winding circuit always exists. Every edge of every winding circuit, oriented in a fixed positive coordinate sense, witnesses escape to radius $R$ in the lift. The local escape event has exactly its infinite-lattice probability since the open radius-$R$ cube has distinct residues. Thus the expected total length of winding circuits is at most $3N^3 a(R)\le12MN$. With probability at least $3/4$ there is a winding circuit of length at most $48MN$. The high-probability cell events hold simultaneously for every eligible dyadic $r$ with $L\le N/B$ with failure probability less than $1/4$, by summing the geometric-scale bounds and increasing $B$. No independence across scales is needed.

On a common realization, each eligible scale contributes at least
$$
 c(N/L)s^2/L\ \ge\ c'N/(M^3\log^2(2M))
$$
to the energy of the same winding circuit, and these block lengths are distinct powers of two. This gives the asserted count below $R$ since the small and large excluded dyadic scales there number only $O(\log(2M))$. Taking $R$ itself dyadic with $F(R)\le M$ proves the global count by considering successive such $R$. Finally if $2^k\le r<2^{k+1}$ then $F(2^{k+1})\le4F(r)$ by monotonicity of escape. This proves divergence for arbitrary radii.

Run `python -B check.py` here for the finite checks.
