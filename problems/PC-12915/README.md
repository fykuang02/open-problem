# PC-12915 · Isolated components at a growing cutoff from independent boundary trials

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012915/) · [Chatterjee and Dey, Theorems 1.6–1.7 and component question on p. 12](https://arxiv.org/pdf/1309.5757) · [Product BK inequality recalled by van den Berg and Jonasson](https://arxiv.org/abs/1105.3862)

**Partial solution.** Take deterministic integer $m=m(t)\to\infty$. For $4<\alpha<5$ put $\sigma=\alpha-4$ and $D=t^{1/\sigma}$. Then

* If $m=o(D^2)$, the number $N_t(m)$ tends to infinity in probability.
* If $m/D^2$ stays between two strictly positive finite constants, $N_t(m)$ is tight. Both zero components and at least $k$ components have probability bounded below away from zero, for every fixed positive integer $k$.
* If $m/D^2\to\infty$, then $N_t(m)=0$ with high probability.

Thus no growing deterministic cutoff gives one component with high probability in this regime, even along oscillating cutoffs by passing to a subsequence. For $\alpha>5$ I also obtain divergence in probability whenever $m=o(t^{2/(\alpha-4)})$. At a cutoff $m\sim c t^2$ strictly between zero and the area of the limit shape times $t^2$, there is one component with high probability. The intervening linear-growth cutoffs, the boundary exponents and $2<\alpha<4$ are left open. I do not identify limiting count distributions.

## 1. Directed representation and filling squares

Use sup distance for geometry and the specified $\ell_1$ rates throughout. At any deterministic restart time, conditional on the infected set, put independent fresh exponential costs on **ordered** pairs. Grow from the entire current set by directed paths. This has the required conditional law. In either model the next infection occurs via competing clocks from infected to uninfected vertices, with the same rates. Their residual times are fresh exponentials by memorylessness. Nonexplosion follows by domination by a pure birth process with total rate at most $\Lambda n$ at size $n$, where $\Lambda=\sum_{y\ne0}\|y\|_1^{-\alpha}<\infty$. In particular, a trial defined by costs with heads in a given strip can be made independent of every trial in a disjoint strip.

Let $H(L)=L^\sigma$ for $4<\alpha<5$, and $H(L)=L$ for $\alpha>5$. For a square of $L$ lattice sites per side the expected directed passage diameter **internal to the square** satisfies
$$
 \mathbb E\operatorname{diam}_T\le C H(L).
 \tag{1}
$$
For $\alpha>5$ use deterministic Manhattan routes, at most $2L$ edges each. At exponential parameter $1/2$ their moment generating functions are bounded by $2^{2L}$, and a maximum over at most $L^4$ routes has the asserted mean.

For $4<\alpha<5$ we give the multiscale argument. Between two sites at distance $s\ge1$ use only edges of length $\le2s$ inside the square. The resulting time divided by $s^\sigma$ has exponential moment at a fixed $\theta>0$ bounded by a constant $B$. To see this, take $b<1/8$ with $2b^\sigma<1$ and select the cheapest directed edge from the $bs$ neighborhood of the first site to that of the second, both clipped to the square. There are at least $c_b s^4$ pairs and their lengths are between $(1-2b)s$ and $(1+2b)s$. The scaled connector cost thus has exponential moment at most two at sufficiently small $\theta$. Conditional on its endpoints and cost, edges of length $\le2bs$ are untouched. By induction on integer $s$, Cauchy–Schwarz and concavity, the two connecting paths together have scaled exponential moment at most $B^{2b^\sigma}$, with coincident endpoints costing zero. Choose $B\ge 2B^{2b^\sigma}$.

Bisect the square recursively in both coordinates with integer rounding until singletons remain. Connect one representative per nonempty cell to the representative of its parent in both directions. At depth $j\ge1$ there are at most $2\cdot4^j$ directed connections of distance at most $C L 2^{-j}$ through the last level $\lceil\log_2 L\rceil$. By the exponential bound and a union bound, the expected maximum internal cost at this level is at most $C(j+1)(L 2^{-j})^\sigma$. Twice the sum over levels bounds the expected diameter. This proves (1).

## 2. Preventing fast penetration from anywhere

For $4<\alpha<5$ let $Q(u,R)$ be the supremum over centers of the probability of a directed path entirely inside a sup ball of radius $3R$, with displacement at least $R$ and cost at most $u$. We will use
$$
 Q(u,R)\le C u/R^\sigma .
 \tag{2}
$$
For completeness I give the directed version of the crossing estimate used in my companion analysis of PC-12913. Its proof requires disjoint occurrence for increasing events in independent variables. Generate costs by dividing $-\log U$ by rates, with independent uniforms represented by independent binary digits. Truncating uniforms from below to finitely many digits permits product BK for cheap paths witnessed by disjoint sets of directed edges, iterated for multiple witnesses. Passage to the limit is valid since individual nonempty paths have atomless costs and there are countably many finite paths.

Fix $M\ge2$ integer and $r=R/(4M)$. For $R\ge1$, any edge in the ball longer than $r$ and costing at most $u$ has union probability at most $C_M u/R^\sigma$, by counting pairs. For a crossing using only shorter or equal edges, erase cycles and mark successive first displacements at least $r$ from the preceding mark. Each finished piece moves at most $2r$, and the unfinished part less than $r$. At least $2M$ pieces finish and among the first $2M$ at least $M$ cost at most $u/M$ each.

Round each piece's start to the nearest grid point of mesh $r$. Its path lies inside a ball of radius $3r$ there. The first center has $O(M^2)$ choices and every next center a bounded number given its predecessor. Sum over these lists and choices of cheap pieces, applying BK to their disjoint witnesses. In particular the short-edge crossing event alone has probability at most
$$
 C M^2 [C Q(u/M,r)]^M
 \tag{3}
$$
with constants independent of $M$. To prove (2), choose a fixed $M$ so large that $(4M)^\sigma/M<1$. For $R<1$ a union bound over the boundedly many edges gives (2). For larger $R$ write $\delta=u/R^\sigma$. Take $A$ twice the larger of the initial constant and the long-edge constant $C_M$. Choose $\delta_0$ small enough that $C M^2(C A\delta)^M\le A\delta/2$ when $\delta\le\delta_0$. Induction in factors $4M$ of $R$ now gives $Q\le A\delta$ for such ratios, since the smaller-scale ratio does not increase. For larger ratios use $Q\le1$. This fixes the constant in (2) independently of any later choice of $M$ in (3).

For $\alpha>5$ the needed substitute is that, for fixed $A$ and sufficiently large fixed $K$,
$$
 Q(A L, K L/4)\longrightarrow0 .
 \tag{4}
$$
Indeed let $R=K L/4$. The linear shape theorem gives a $v>0$ such that a fixed start reaches sup distance $R/2$ by $vR$ with probability tending to zero. Cover the ball of radius $3R$ by a bounded number of lattice-centered balls of radius $\eta R$. From each center deterministic directed Manhattan routes reach all points of its small ball by $vR/2$ with high probability, by the exponential bound of Section 1 for sufficiently small $\eta<1/4$. Any crossing can then be prefixed by one of these routes and would reach distance $R/2$ from that center by $vR$ if $A L\le vR/2$. Translation invariance and the finite union bound give (4).

## 3. An isolated square above a column

Set $L=\lceil\sqrt m\rceil$, $\Delta=A H(L)$, and restart at $t-\Delta$. In the claimed divergence ranges $\Delta=o(t)$. Choose $A$ so large that an $L$-square has internal diameter at most $\Delta/3$ except with probability at most $1/8$, by (1). Then choose an integer $K\ge24$ large enough that $Q(\Delta,K L/4)\le1/8$ for large $L$, by (2) or (4).

Take a vertical lattice strip of width $4KL+1$ containing any infection at restart. Select a highest infected site there by deterministic tie breaking, of height $h$. Place an $L$-square $S$ containing this seed in the strip with top at $h$. Use a sup ball $G$ of radius $K L$ centered on the strip midline at height $h+2KL$. This ball is empty at restart. Put an $L$-square $F$ in its center. Make the following requirements on the fresh clocks.

1. Both $S,F$ have internal diameters at most $\Delta/3$. Inside $G$ there is no path using only edges of length at most $2L$, costing at most $\Delta$, with displacement at least $KL/4$. For the last estimate $G$ has radius $KL$, slightly larger than $3KL/4$. Stop such a path at its first displacement $KL/4$ and round its start to a grid of mesh $KL/4$. There are boundedly many centers and each stopped path fits a ball of radius $3KL/4$. Thus we can and do enlarge $K$ above to make the union probability at most $1/8$. All these requirements together have probability at least $5/8$ and concern only short edges.
2. Of edges of length greater than $2L$ with head in $G$, demand that at least one from $S$ to $F$ costs at most $\Delta/3$ and that all except the family $S\to F$ cost more than $\Delta$. The rate of the allowed family is at least $c_K L^{4-\alpha}$ by its $L^4$ pairs. The total long incoming rate is at most $C_K L^2\sum_{j>2L}j^{1-\alpha}\le C'_K L^{4-\alpha}$. By independence, the probability of this second requirement is at least $c_{K,A}H(L)L^{4-\alpha}$ since $H(L)L^{4-\alpha}\le1$.

The two requirements are independent. They force infection of all of $F$ by time $t$. The ring of radii $[KL/3,2KL/3]$ stays empty. Indeed, trace any directed path to the ring since restart and consider its last entry from outside $G$ or its last long step in $G$, whichever is later. A long step must land in $F$, and a short entry lands within $2L$ of the outer boundary. Either case would require a subsequent short path of displacement at least $KL/4$ inside $G$, which was excluded. Thus $F$ is part of a nearest-neighbor component inside the ring. All requirements depend only on heads in the chosen strip, including for edges whose tails are arbitrarily far away.

Partition the plane into disjoint such strips. Put $D=t$ when $\alpha>5$. For any $\varepsilon>0$, with probability at least $1-\varepsilon$ at restart a square of side $\lfloor bD\rfloor$ around the origin is full, for sufficiently small fixed $b>0$, by (1) and Markov's inequality. There are then at least $c_b D/L$ available strips. Conditional on the restart state the trials are independent and their successes give distinct components. Their conditional expected number is at least
$$
 c_b' (D/L)H(L)L^{4-\alpha}
 =
 \begin{cases}
 c_b' D/L & 4<\alpha<5,\\
 c_b' t/L^{\alpha-4} & \alpha>5.
 \end{cases}
$$
This diverges in the stated ranges. Conditional variance is at most the mean. Chebyshev's inequality and arbitrariness of $\varepsilon$ prove the two divergence assertions.

## 4. Macroscopic cutoffs

Suppose first $4<\alpha<5$. To reach radius $R\ge1$, either a step longer than $R$ leaves some site of the radius-$R$ ball at cost at most $t$, or there is a crossing counted in (2) by stopping at first exit. The first probability is at most $C t R^{-\sigma}$ by summing rates. Thus the outer radius divided by $D$ is tight. This gives the upper claims by counting sites.

If $m\ge cD^2$, choose $R=aD$ with $4a^2<c$. Suppress all edges longer than $R/(4M)$ from the radius-$R$ ball at cost at most $t$. This has probability at least $\exp(-C_M a^{-\sigma})$ by the rate sum. Independently, a short crossing before exit has probability at most
$$
 C M^2 [C' a^{-\sigma} M^{\sigma-1}]^M
$$
by (2)–(3), below $1/2$ for a sufficiently large fixed $M$. Without an exit there are fewer than $m$ sites, giving the positive lower bound for zero.

Finally suppose $m\le c'D^2$, with fixed $c'>0$. We can force $k$ separate components of this size even if $c'$ is large. Use fresh directed costs at time zero and $L=\lfloor bD\rfloor$ with $b$ small so that each $L$-square has internal diameter at most $t/3$ with probability at least $1/2$ by (1). Choose a fixed integer $J$ with $Jb>\sqrt{c'}$. Take a source $L$-square containing zero and $k$ target squares of side $JL$, each tiled by $J^2$ disjoint $L$-squares. The internal diameter conditions on source and individual tiles hold together with probability at least $p=2^{-1-kJ^2}$.

Center each target within a separate guard ball of radius $KL$, taking centers at $(4iKL,0)$ for $1\le i\le k$. Choose $K$ sufficiently large compared to $J$ so that all tiles lie at radius at most $KL/12$ and the total probability of any forbidden short crossing in the guards is below $p/2$, by (2) and the covering argument above. Only edges of length at most $2L$ have been tested so far. Independently demand one or more links from the source to **each tile** by cost $t/3$, suppressing all other long incoming families to guards at cost $\le t$. This has probability bounded below by a fixed positive constant by the same rate sums, since $tL^{4-\alpha}$ stays between positive constants. All targets fill by $t$, each as one nearest-neighbor connected square of at least $m$ sites. The separating rings are empty by the last-entry argument. This proves the final lower bound.

For $\alpha>5$ write $W$ for the unit ball of the limiting time norm of Theorem 1.7 in the source. Its lattice interior at scale $(1-\varepsilon)t$ is infected with high probability and the infection lies in the dilation $(1+\varepsilon)t W$. The inner lattice set is nearest-neighbor connected because the norm is invariant under coordinate sign changes and its ball is convex, so shrinking a coordinate toward zero preserves membership. The inner count divided by $t^2$ tends to $(1-\varepsilon)^2|W|$ and the surrounding shell contributes at most $4\varepsilon |W|+o(1)$ in these units. For $0<c<|W|$ choose $\varepsilon$ small enough to obtain exactly one component at cutoff $m\sim c t^2$.

Run `python -I -B -X utf8 check.py` for finite checks of the directed restart representation, separation margins and exponents. The probability estimates above supply the asymptotic argument.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
