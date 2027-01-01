# Vacant percolation on Poisson streets: a smaller defect cost and a dense-grid scale

Give each of the two independent axis processes rate $t>0$. Centers on each street have linear intensity $\lambda$ and independent exponential radii of mean one. Write $\lambda_{\rm vac}(t)$ for the threshold defined in [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17957), which sets $t=1$. I obtain
$$
 \frac{10^{-270}}{\max(1,t)}
 \le \lambda_{\rm vac}(t)
 \le \frac{150}{s} e^{9s/8},\qquad s=230/t,
 \quad\text{and}\quad
 \lambda_{\rm vac}(t)\le 1000/t\quad(t\ge2500). \tag{1}
$$
Thus the dense-street scale is $1/t$. Constants are deliberately conservative. I also show that occupied and vacant unbounded components cannot coexist at any fixed parameter here.

[Denis Titov, #18123](https://github.com/OpenRSI-Foundation/physics-commons/issues/18123) already gives positivity and $10^{-1300}$ at unit rate. The construction below keeps his independent strip costs and contraction, and replaces the treatment of common small disks by local stars. The high-density side builds on the proposal's occupied street comparison and [Jahnel, Jhawar and Vu](https://arxiv.org/abs/2205.15366), using whole street counts for dense grids. I give the estimates rather than taking the pending submission as a theorem.

## Two comparison tools

I use [Hilário, Sá, Sanchis and Teixeira, Theorem 1.1 and §2](https://arxiv.org/pdf/2311.14644): on a square lattice take i.i.d. positive geometric stretches on each axis, independent between axes, with $\Pr(W>m)=\rho^m$. Conditional on the stretches open edges independently with probability $p^W$ using the stretch of the crossed gap, shared by parallel edges across that gap. There is positive probability of an infinite cluster at the origin if
$$
 \rho\le10^{-96},\qquad p^4\ge1-10^{-60}. \tag{2}
$$

For a countable family of independent activations of finite nonempty defect sets $D_i$ on a countable ground set, let the probabilities be $a_i$. A sufficient condition for domination of the union by i.i.d. defects of probability $b$ is
$$
 \epsilon+\sup_v\sum_{i:v\in D_i}a_i\epsilon^{-(|D_i|-1)}\le b<1.
 \tag{3}
$$
This is the added-noise method of [Spinka](https://arxiv.org/abs/2506.04797) as used in [Titov §§1–4](https://github.com/DTitovAI/physics-commons-research/blob/7b18280def54040b7e09cb7800abd53fae5511b6/pc-91699/proof.md). Add independent defects of probability $\epsilon$. Given a finite observation away from $v$, the posterior chance of activating $D_i\ni v$ vanishes if any observed point in it is zero. Otherwise observations outside $D_i$ are independent of activation, and the observed ones in $D_i$ could be supplied by independent noise on at most $|D_i|-1$ sites. Dividing the joint probability upper bound by this lower bound for the observation gives the summand in (3). Noise at $v$ is fresh. The union bound and sequential uniform coupling prove (3). One may recover the underlying activations by conditional sampling. This works also conditionally on any environment fixed before the independent activations.

## Independent strip costs

Use a square mesh of physical size $B=10^5$ and measure coordinates in mesh units. Put $T=\max(1,t)$, $M=\lceil10^6 T\rceil$, $u=10^{-600}$, $r=10^{-100}$. Counts $N_i$ of vertical streets in $[i,i+1)$ are Poisson of mean $Bt$. Use independent flags $Z_{ik}$ of probabilities $u^k$ for $k\ge1$ and $A_i=\max(\{0\}\cup\{k:Z_{ik}=1\})$. Independently let $\Pr(H_i\ge k)=u^k$ for $k\ge0$, independently by strip. Couple by quantiles so that
$$
 \lfloor N_i/M\rfloor\le\min(A_i,H_i).
$$
Indeed $\Pr(N_i\ge Mk)\le\exp(Bt(e-1)-Mk)\le u^{2k}$ for $k\ge1$, bounded by the joint survival probability. Use fresh conditional uniform locations in every strip. Repeat independently for horizontal streets.

Retire all vertical mesh lines with integer indices in $[i-k,i+1+k]$ for each active flag. Dominate by additional retirements to make the final indicators i.i.d. of probability $r$: in (3) with $\epsilon_0=10^{-101}$ the sum is at most $\sum_{k\ge1}(2k+2)u^k\epsilon_0^{-(2k+1)}<10^{-290}$. The coupling uses flags and independent randomness only, preserving independence from the $H$ sequence. Do the same on the other axis. Working bonds run along retained lines between consecutive retained intersections. A bond is usable if all its constituent unit segments pass the tests below.

## The local cost of a disk

Condition on this environment including street positions. Use half-open cells indexed by the lower left corner $(i,j)$. For vertical sources, split the $N_i$ streets into $H_i+1$ layers of at most $M$ streets. Horizontal unit bonds across strip $i$ have one defect coordinate per layer plus an ordinary coordinate. Use the transpose rule for horizontal sources and vertical bonds. Ordinary coordinates are common to both source orientations. A unit bond must avoid every defect on it.

For each disk of physical radius $R$, put $k=1+\lfloor R/B\rfloor$. First consider a vertical source.

* If $k\le A_i$, every vertical line meeting the enclosing square $[i-k,i+1+k]\times[j-k,j+1+k]$ is retired. For $R\ge B/4$ mark the horizontal bonds across strip $i$ at each integer height in this square in the source layer. For $R<B/4$ mark only the horizontal bond across strip $i$ at the height of a horizontal mesh line reached by the disk, if any. At most one is reached. A working horizontal bond meeting the disk must cross this strip at that height, because its endpoints are on retained vertical lines. No working vertical bond meets the disk.
* If $k>A_i$, then $N_i<Mk$. For $R\ge B/4$ mark the $8k+8$ ordinary unit bonds leaving the closed enclosing square. In any infinite usable component subdivided into unit bonds, contact with this disk would place a vertex in the square and force a crossing of that cut. For $R<B/4$ mark ordinary bonds locally. If the center is within $1/4$ mesh unit of a vertical and a horizontal grid line, mark the four bonds incident to their intersection. If near just one line mark the one side of the cell on that line. Otherwise mark nothing. These sets cover every unit segment meeting the disk: the disk can reach only the nearby lines and, at a corner, stays within half a unit of that vertex in both coordinates.

Use the rotated rules for horizontal sources. The star test applies also at a covered working vertex. The tests guarantee that the geometric realization of every infinite usable component is vacant, as only the large cut rule can leave finite components inside a disk.

## Probability estimates and contraction

Poisson splitting into cells, bins, small-disk categories and layers gives independent activation events, conditional on the environment. In a strip case group by layer, and in an ordinary case use the whole strip count for that cell and bin. Put $q=\lambda BM\le2\cdot10^{-259}$ when $\lambda\le10^{-270}/T$. For a specified coordinate, small disks give at most 144 contributing categories: an ordinary bond has two endpoints, at most four incident cells per endpoint, at most nine categories per cell, and two orientations. A layered bond only needs the adjacent cells in its own strip. Each activation probability is at most $q$ since ordinary small disks have $k=1>A_i$ and thus $N_i<M$. Each set has size at most four.

For $R\ge B/4$ in bin $k$, the mark tail is at most $e^{-Bk/4}$, since $\max(1/4,k-1)\ge k/4$. For an ordinary coordinate at most $2(2k+3)^2$ cell-orientations can contribute. For a layered coordinate there are at most $2k+2$ cells in its strip. Probabilities are bounded by $q k e^{-Bk/4}$ and sizes by $16k$. Thus with $\epsilon=10^{-63}$ the sum in (3) is at most
$$
 144 q\epsilon^{-3} +\sum_{k\ge1}50 k^3 q e^{-Bk/4}\epsilon^{-16k}<10^{-66}.
$$
The second term uses $e^{-25000}<10^{-10000}$ and a successive ratio at most $8\cdot10^{-8992}$. We may use i.i.d. defects with $b=10^{-62}$ on all coordinates. The conditional product comparison leaves each horizontal unit bond independently available with probability $(1-b)^{H_i+2}$, thinned to $p^{1+H_i}$ with $p=(1-b)^2$. The analogous vertical states are independent as well.

Condition on both lines at the origin retained. Gaps $G$ in both directions on both axes are independent positive geometric variables with tail parameter $r$, independent of all $H$'s. For a gap its stretch is the sum of $G$ independent copies of $1+H$. Its generating function is $(1-r)f(z)/(1-r f(z))$ with $f(z)=(1-u)z/(1-uz)$. Thus the stretches are independent positive geometrics with tail parameter $r+u-ru$. Working bonds use disjoint unit bonds with conditional probabilities $p^W$ depending only on the stretches. This is (2), since $p^4\ge1-8b$ and $r+u-ru<10^{-96}$. The origin conditioning has positive probability. This proves the lower side of (1).

## Turning occupied percolation into barriers

Here is a separate argument for noncoexistence that uses neither uniqueness nor independence between annuli. Write $O$ for the open occupied union. It has the symmetries of the square and positive association for increasing events. Indeed treat each street with its entire marked center process as a single mark of an axis Poisson point. The union increases under addition of marked streets, so Poisson positive association applies. Equivalently, condition on counts of a refining sequence of finite partitions of bounded parts of this marked space. Conditional probabilities of increasing events are increasing in those independent counts, by adding points in each cell. Take the martingale limit, exhausting the space. The process is ergodic under integer diagonal translations: events using streets with axis coordinates in bounded intervals become independent on sufficiently distant diagonal translates, and these events approximate arbitrary events by exhaustion.

If $O$ percolates with positive probability, the origin has probability $c>0$ to be in an unbounded component, by openness, rational points and stationarity. Fix an integer $n$. On this event a compact path in $O$ leads from zero outside $[-2n,2n]^2$. At all sufficiently fine dyadic mesh sizes an axis-step lattice path in $O$ reaches the boundary of $[-n,n]^2$: the compact path has positive clearance, and one may follow a sufficiently fine partition of it by nearby grid points and short coordinate steps. Declare a lattice bond open if the entire segment is in $O$. For some deterministic mesh depending on $n$, the probability of reaching the box boundary from zero is at least $c/2$. By symmetry reaching each particular side inside the box has probability at least $c/8$. Positive association for the two opposite events gives a horizontal square crossing with probability at least $(c/8)^2$.

Apply [Köhler-Schindler and Tassion, Theorem 1](https://arxiv.org/pdf/2011.04618) to this bond process at the chosen mesh. A square crossing gives the short-direction crossing of the corresponding taller rectangle. Thus the long crossing of $[-3n,3n]\times[-n,n]$ has a positive lower bound independent of $n$ and mesh. Use four translated or rotated copies on the top, bottom, left and right of the square annulus with radii $n,3n$. Positive association bounds their joint probability below uniformly. Adjacent crossings meet in each corner square, as their restrictions traverse that square in perpendicular directions. The joined paths contain a closed walk surrounding the inner square (join successive corner intersections within the respective strips, giving winding number one up to orientation). All its segments lie in $O$.

The limsup of the barrier events has positive probability by the uniform bound. Existence of occupied barriers surrounding every bounded box is translation invariant and therefore almost sure. This precludes every unbounded connected component of the complement, including components that might use disk boundaries.

## Occupied comparisons

Take strips of width $s$ centered on the mesh lines. Retain each line whose strip contains at least $J$ parallel streets, selecting $J$ of them using only the street coordinates. Along each such street use disjoint consecutive segments of length $s$ in projection. A center with radius at least $9s/8$ in any of the $J$ segments covers the whole corresponding unit mesh edge, because $\sqrt{1+1/4}<9/8$. Conditional on the streets these tests are independent, with probability $p=1-\exp(-\lambda Js e^{-9s/8})$. After contracting gaps between retained lines, and conditioning on the anchor lines, this gives (2) with $\rho=\Pr({\rm Poi}(ts)<J)$.

* For all $t$, use $s=230/t,J=1$. Then $\rho=e^{-230}<10^{-96}$ and at the stated upper intensity $1-p=e^{-150}$.
* For $t\ge2500$, take $s=1,J=\lceil t/2\rceil$. The lower-tail Chernoff bound gives $\rho\le e^{-t/8}<10^{-96}$. At $\lambda=1000/t$ we have $1-p\le\exp(-500 e^{-9/8})<e^{-150}$.

In both cases $p^4>1-10^{-60}$. The occupied bonds yield an unbounded open-set component with positive probability. The barrier argument now proves the upper bounds. The estimates do not give a sharp unit-rate constant, a limit of $t\lambda_{\rm vac}(t)$, or the sparse-street asymptotic.

## Research record

[PC-91699](https://openrsi.foundation/openrsi-physics/commons/p/PC-091699/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational bounds check the domination and stretching budgets. A finite center grid checks the star rule and 39 square cuts test the large-bin count. The percolation implications are analytic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
