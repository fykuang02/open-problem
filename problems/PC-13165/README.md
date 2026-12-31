# An anisotropic rate for a large excursion of a curved Ising separator

Research note for [3D Ising C4, PC-13165](https://openrsi.foundation/openrsi-physics/ising-3d/C4/). Partial result on one normal at low fixed temperature.

Take the spin and geometric conventions of [Yu, §1](https://github.com/hmyuuu/OP/blob/c85cde30e20de1fe00e65ca4f0872fc3e50f0b87/problems/PC-13165/proof.md). In $\{0,\ldots,L\}^3$ pin all sites on the inner boundary, with plus and minus data from relatively open boundary patches with a piecewise smooth seam. Use the discretization and hypotheses of [Cerf and Pisztora, §1.2](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf) (CP), plus first, $d=3$, two colors, $p=1-e^{-2\beta}$ in their admissible regime. Our weight is $\exp(\beta\sum_{i\sim j}\sigma_i\sigma_j)$ on unordered nearest-neighbor bonds at zero field and **fixed finite $\beta\ge6$**. Assume a unique continuum minimizing phase partition including the boundary mismatch cost, with a two-sided $C^2$ bulk patch $\Sigma$ separating the minimizing phases. The patch can be curved. No regularity of the tension is added in the main theorem. Existence of a prescribed smooth curved minimizer is an input.

Let $x$ be interior to the patch and $\nu$ its unit normal towards minus. Use a short closed segment $x+t\nu$, $|t|\le a$, inside the tubular chart. Let $C_+$ be all sites with a nearest-neighbor plus-spin path to a plus pin. In its complement let $M$ be the union of components meeting pins and put $P=M^c$. A $P$–$M$ edge has its $P$ end in $C_+$ and its other end raw minus. Both labels have same-label routes to pins. The construction fills enclosed holes and permits overhangs.

Round $Lx+s\nu$, $|s|<aL$, to nearest sites, fixing constant ties and splitting simultaneous jumps in coordinate order. Use one-sided endpoint values. Label vertices $v_i$ by outgoing jump times $s_i$ (last time $aL$). Write $H_L$ for the largest such time labeled $P$, with default $-aL$.

## Result

In the infinite minus phase $\pi^-$ put
$$
 q(z)=-\log\pi^-(0\longleftrightarrow_+ z),\qquad
 \xi(z)=\lim_{k\to\infty}q(kz)/k .
$$
This uses **raw nearest-neighbor plus connectivity**. Extend $\xi$ to a norm on $\mathbb R^3$ and use its dual $\xi^*$. The function $\xi$ is distinct in definition from the thermodynamic surface tension. Use a closed subpatch containing a neighborhood of $x$ in defining
$$
 d(t)=\min_{y\in\Sigma}\xi(x+t\nu-y).
$$
For sufficiently small $a>0$ only interior minimizers occur. There exists a deterministic $w_L=o(L)$, with $w_L\ge\sqrt L$, such that uniformly for $C_0 w_L\le h\le aL$,
$$
 Ld(h/L)-C(w_L+h^{3/4})
 \le -\log\Pr(H_L\ge h)
 \le Ld(h/L)+C(w_L+\log^2(2+h)).                   \tag{1}
$$
The same inequalities hold for $v\in P$ or $v\in C_+$ at any lattice point $v$ within a fixed bounded distance of $Lx+h\nu$. In particular

* for fixed $0<t\le a$, the rate at $h=tL$ divided by $L$ is $d(t)$ in the limit
* if $w_L\ll h\ll L$, the rate divided by $h$ tends to $1/\xi^*(\nu)$
* for a genuine $P$ to $M$ crossing at time at least $h$, (1) holds up to $h\le aL/2$.

The reflected statement exchanges pins and the hole-filling convention together. No lower-tail claim about the *same* last crossing follows by reflection. These are rare-excursion laws. They leave the typical one-point width open.

The only input fixing $w_L$ is a local phase-volume estimate. [Phase estimates](phase.md) give a qualitative choice directly from CP, plus an optional quantitative one conditional on specified results of Bai. [Pure connections](pure.md) prove
$$
 0\le q(z)-\xi(z)\le C\log^2(2+\|z\|_\infty).                    \tag{2}
$$
Thus the rate is expressible through finite Ising boxes with a controlled log-probability error. No numerical fit, Monte Carlo estimate, bootstrap data or extrapolation enters.

## 1. Local volume input

Write $B_R(u)$ for an integer sup-norm cube, $R$ an integer, and $\eta=10^{-5}$. The input at scale $w_L$ is that except on an event of probability $\le e^{-L^{4/3}}$, in every $B_R(u)$ with $R\ge w_L$ and Euclidean ball of radius $4R$ about $u$ inside a single bulk side of the dilated chart,

* on the minus side, $|P\cap B_R(u)|\le\eta R^3$
* on the plus side, the raw minus count is $\le \eta R^3$.

Only a small fixed chart is needed. Constants below can depend on the fixed model and chart. For a site in a plus-side cube as above we will use that **some deterministic** site in the cube has $\Pr(v\in C_+)\ge 1/2$. Indeed the mean raw magnetization averaged over the cube is at least $1/2$ for large $L$. By Edwards–Sokal coloring the magnetization at a site is its probability of an FK path to plus pins minus its probability of an FK path to minus pins. An FK path to a plus pin is a raw plus path.

## 2. A simultaneous cut estimate

In a radius $R$ minus-side cube satisfying the volume bound, let $S_t$ be the union of all components of $P\cap B_t$ meeting $B_{\lfloor R/2\rfloor}$, with the same center throughout. If the inner cube meets $P$, there is some $\lceil3R/5\rceil\le t<R$ for which at most a quarter of the full edge boundary $b_t$ of $S_t$ goes to $P$. Indeed such exits can only go outside $B_t$. Otherwise, writing $v_t=|S_t|$, distinct new sites give
$$
 v_{t+1}>v_t+b_t/24\ge v_t+v_t^{2/3}/4 .
$$
Here $b_t\ge6v_t^{2/3}$ by coordinate projections and discrete Loomis–Whitney. Since $(u+1/14)^3-u^3\le u^2/4$ for $u\ge1$, this implies $v_R\ge(\lfloor 2R/5\rfloor/14)^3>\eta R^3$ for large $R$, a contradiction.

Every component in the chosen union reaches the outer layer of $B_t$ by its same-label path to a pin. Its complement in $\mathbb Z^3$ is connected. Sites labeled $M$ can leave by $M$ paths and other $P$ components can leave by their own paths. The exterior is connected. Thus each component has boundary size $b\ge R/4$ for large $R$, by counting four transverse edges per occupied layer along a coordinate of maximal span.

Take any collection of such cubes whose vertex sets are at graph distance at least two from each other. Use the selected union in every cube with inner $P$ and the empty set otherwise. Simultaneously flip the original spins in all the selected unions. For prescribed sets of total boundary $B$, at least $3B/4$ cut bonds are broken, so the log weight increases by at least $\beta B$. The flip is injective for the prescribed sets. It need not preserve the labels.

For fixed $B$, there are at most $\exp((\log 144+o(1))B)$ possible nonempty lists, uniformly when $R\ge\sqrt L$. Indeed each of at most $4B/R$ components can be rooted anywhere in the lattice box. Sum over ordered positive sizes with total $B$ (at most $(1+B)^j$ choices with $j$ components). For size $b$ and a given root there are at most $b\,144^b$ possibilities by the cut count in [pure.md](pure.md). The total $B$ is $O(L^3)$. No grouping or radii must be recorded to invert the flip. This argument also counts lists chosen in response to the configuration.

Consequently for any fixed $A>0$, except on an event of probability at most $e^{-Ah}$, every such list has $B\le K_A h$, since $\beta>\log144$. The projection inequality then gives
$$
 \sum_{\rm cubes}|P\cap B_{\lfloor R/2\rfloor}|
 \le (K_A h/6)^{3/2}.                                         \tag{3}
$$
Here and below we intersect with the local volume input. This joint bound, independent of the number of cubes, is important. A one-site exponential bound with an unspecified rate would not suffice.

## 3. Transfer to the homogeneous law

Set $D=Ld(h/L)$ and $R=\lceil w_L+h^{3/4}\rceil$. In a sufficiently small chart $c h\le D\le C h$, by norm equivalence and the tubular property. For a site $v$ as in (1) the norm ball
$$
 W=\{u:\xi(u-v)\le D-JR\}
$$
lies in the minus side with a Euclidean buffer of $10R$, for $J$ large and $R/h$ small. Indeed distances to the surface change by at most the norm displacement, and the entire construction stays strictly inside the chart by choosing $a$ small. Here and below increase $C_0$ if needed.

Cover $W$ by inner cubes as in (3), centering on a mesh $\lfloor R/2\rfloor$ and using only cubes meeting $W$ in their inner parts. Color by mesh indices modulo 10 in each coordinate to ensure separation within colors. All outer cubes meet the local input. The inner cube radii are at most $R/2$, so their centers are within Euclidean distance $R$ of $W$. Applying (3) gives
$$
 |W\cap P|\le C_A h^{3/2}                                      \tag{4}
$$
outside an exception of probability at most $e^{-Ah}+e^{-L^{4/3}}$ (increase $A$ in (3)). If $v\in P$, some $u\in C_+$ is within sup distance $C'_A\sqrt h$. Otherwise a connected cube of larger volume centered at $v$ inside $W$ avoids $C_+$ and therefore belongs to $P$.

Let $b_0>1+\max_i\xi(e_i)$. Among integer thresholds $r$ in $[D-(J+2)R,D-(J+1)R]$ one has
$$
 |C_+\cap\{r\le \xi(\cdot-v)\le r+b_0\}|
 \le C''_A h^{3/2}/R.                                         \tag{5}
$$
This follows from (4) by summation. **Do not condition on (4) or on a chosen threshold.** Take a union bound over deterministic $r,u$ satisfying the geometric restrictions.

For each $r$ explore plus from all plus pins, revealing all neighbors of reached plus sites as long as the neighbors have norm distance at least $r$ from $v$. The interior remains untouched. All exposed free plus spins are connected to pins, and the only exposed plus sites neighboring unexposed sites are in the shell in (5). All pins are far outside. Conditional on the exploration history, unexposed spins have exactly the original Gibbs kernel there, with the exposed spins as boundary. This follows by induction on the revealed sites, whose choices are determined by past answers. Discard histories with more than $C''_A h^{3/2}/R$ exposed plus sites in the shell.

On $u\in C_+$ a path from $u$ to its first exposed plus site supplies a raw plus path through unexposed spins from $u$ to a neighbor $z$ of an exposed plus. In particular $\xi(z-u)\ge r-O(1+\sqrt h)$. Replacing all exposed plus boundary by minus costs at most $\exp(24\beta C''_A h^{3/2}/R)$ in the probability ratio, by comparing both weights and partition functions, with at most six bonds per site. The resulting all-minus law is dominated for increasing events by $\pi^-$. Hence the conditional probability is at most
$$
 C(1+h)^3 \exp\{-r+O(1+\sqrt h+h^{3/2}/R)\}.
$$
The polynomial counts candidate neighbors. Summing over the polynomially many $r,u$ and adding the exceptions proves $\Pr(v\in P)\le\exp(-D+O(R))$, since $h^{3/2}/R\le R$ and $A$ can exceed $\sup D/h+1$. This uses no product approximation to the two sides of an interface.

## 4. Matching lower bound and the digital path

Choose a minimizer $y$ for $d(h/L)$. Move $Ly$ by $10\lceil w_L\rceil$ along its inward plus normal and round. The radius $\lceil w_L\rceil$ cube there meets the plus-side condition. Section 1 supplies a deterministic site $u$ with $\Pr(u\in C_+)\ge1/2$ and $\xi(v-u)\le D+O(w_L)$. Both $u,v$ are deep in the free box and at separation $O(h)$. By FKG,
$$
 \Pr(v\in C_+)\ge\tfrac12\Pr(v\longleftrightarrow_+ u)
 \ge \tfrac14 e^{-q(v-u)} .
$$
For the last inequality use an all-minus subbox and the finite-volume comparison of [pure.md](pure.md), shrinking $a$ so the subbox fits. This proves the other bound by (2).

For clarity, $d$ increases at speed bounded below even for a nonsmooth norm. In tangent coordinates the surface is $x+u+g(u)\nu$ with $g(0)=Dg(0)=0$. A minimizer at $t$ has $|u|\le C t$ by equivalence of norms. For $0<s<t$ test at $(s/t)u$. Taylor's bound gives
$$
 d(s)\le(s/t)d(t)+C s(t-s)
$$
since $|g(\lambda u)-\lambda g(u)|\le C\lambda(1-\lambda)|u|^2$. Hence $d(t)-d(s)\ge c(t-s)$ after reducing $a$. Comparing to the tangent plane in both directions gives $d(t)=t/\xi^*(\nu)+O(t^2)$, as the plane distance is the minimum of $\xi(w)$ subject to $\nu\cdot w=t$.

For $H_L$ use the first vertex with time at least $h$ for the lower bound. Its time differs by a bounded amount. For the upper bound sum over all later vertices. The linear increase absorbs the additional $C(s_i^{3/4}-h^{3/4})$ for large $h$, and $\log L=O(w_L)$. Finally, the event that the selected vertex is in $C_+$ and the endpoint is in $M$ supplies a genuine crossing. Subtracting the probability of a $P$ endpoint is negligible for $h\le aL/2$, by the strict rate gap of order $L$ and $w_L=o(L)$. A crossing upper bound is immediate from $H_L$.

## Scope and prior work

[Yu #4726](https://github.com/OpenRSI-Foundation/physics-commons/issues/4726) gives exponential order for fixed fractions. The component growth, hull count and phase estimates here build on that proof. [Bai #8671](https://github.com/OpenRSI-Foundation/physics-commons/issues/8671) obtains exponential order on shrinking scales and treats much higher temperatures. [Huang #5658](https://github.com/OpenRSI-Foundation/physics-commons/issues/5658) and [Abylkairov #15721](https://github.com/OpenRSI-Foundation/physics-commons/issues/15721) study different geometric and symmetry bounds. [Gheissari and Lubetzky](https://arxiv.org/abs/1901.04980) identify a large-deviation rate for planar Dobrushin pillars and a maximum law. We use a different separator and do not equate their constant with ours. The contribution proposed here is the rate throughout a curved tube via simultaneous cuts, stopped exploration and a quantitative bulk connection argument. [Checks](checks.md) cover finite parts only.

The two standard-library scripts test finite geometry and the stopped conditional distributions. See [scope](checks.md).

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B verify.py
python -I -B recheck.py
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
