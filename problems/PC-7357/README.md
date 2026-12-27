# PC-7357 · Exponentially many isolated slab tilings and the upper tail of component weights

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007357/) · Partial result · [Work record](log.md) · [Finite certificate](check.py) · [Output](check_output.txt)

Take the free-boundary cube of even side $N$, volume $V=N^3$, with the two-slab flips of the question. Write $F_N$ for the number of tilings with no flip, $M_N$ for the largest component size, and $Z_N$ for the number of tilings. Logs are natural. I obtain

$$
 \liminf_{N\to\infty}\frac{\log F_N}{V}
 \ \ge\ h_0=\frac{\log 8}{288}=0.00722028\ldots .
 \tag{1}
$$

This holds along **all even sizes**. For example, a $36^3$ box has at least $2^{486}$ isolated tilings. This gives an exponential contribution to the inverse moment of $W_N$. I also show existence of a concave upper-tail entropy for $\log |C(T)|/V$, determining all positive moment rates and hence the volume rate of $p_N$. The sign of the latter rate remains open. The isolated tilings could carry extremely little equilibrium mass.

## 1. A finite construction valid at every large even side

A slab is specified by its short axis and its least voxel, using coordinates beginning at zero. A pair flips exactly when the axes agree and the least voxels differ by one along that axis only. A box tiled independently of its neighbors has six face sets. On the right face in direction $j$, record the two tangential coordinates of every slab with short axis $j$ starting at $p_j=L_j-1$. For the left face use $p_j=0$. Across a common face of two aligned boxes the only new flips are precisely the intersections of their confronting face sets. A flip cannot involve boxes sharing just an edge or corner.

**Finite lemma.** Use boxes of sizes $a\times b\times c$ on a Cartesian grid, with alternating colors given by the parity of the sum of the three box indices. The first size has labels $-5,4,5$, with physical length given by the absolute value. Permitted consecutive labels in that direction are $(-5,4),(4,4),(4,5)$. The other sizes independently take values $6,8$ with no consecutive eights. Call $(4,6,6)$ ordinary.

Each shape and color has a default frozen filling. At any ordinary site all of whose existing face neighbors are ordinary, one may independently use any of four fillings on even sites and two on odd sites, including the defaults. Every resulting box assembly is frozen.

**Verification.** The finite data are the 28 orientation words at the top of [check.py](check.py). For each letter place the slab of that short axis at the lexicographically first uncovered voxel, with both long sides pointing in increasing directions. This is an unambiguous encoding, since the first uncovered voxel of any remaining exact cover must be the least voxel of its slab. For each word, the verifier checks containment, disjointness, complete coverage and absence of a pair with the specified unit displacement. Each choice list has distinct words. For every ordered allowed pair of shapes with identical tangential widths and labels, it checks both color orders. For ordinary to ordinary faces it tests the full Cartesian product of the two lists. On any other face only defaults can occur. All 138 tested intersections are empty. These checks prove the lemma without requiring completeness of a search for frozen patterns.

**Application.** Take even $N\ge28$. Along $x$ use all fours when $4\mid N$, otherwise $-5$, then $(N-10)/4$ fours, then $5$. Set $b=(N/2)\bmod 3$ in $\{0,1,2\}$ and $a=(N-8b)/6$. Along each of $y,z$ use $b$ copies of the sequence $(8,6)$ followed by $a-b$ sixes. These lengths sum to $N$ with $a\ge b$. The grid has $V/144+O(N^2)$ sites. Only $O(N^2)$ are exceptional or have an exceptional neighbor, since all exceptions lie in a bounded number of grid planes. Before removing these sites the parity counts differ by at most one. Thus the eligible even and odd counts $e,o$ each equal $V/288+O(N^2)$. Distinct independent choices give

$$
 F_N\ \ge\ L_N=4^e 2^o.
 \tag{2}
$$

For $12\mid N$ all boxes are ordinary and $e=o=V/288$. No allowance for periodic wraparound is used.

[Alencar, Saldanha and Vieira, Theorem 1 and §6](https://arxiv.org/pdf/2407.08684) give the triple twist, polynomially many values in cubes, and examples of frozen boxes. Equation (1) uses independent compatible choices throughout a volume. Since there are only $O(N^{12})$ possible twist vectors, **one and the same twist vector** supports at least $L_N/O(N^{12})$ different singleton components for every sufficiently large even $N$. The vector may depend on $N$.

## 2. What this forces for equilibrium weights

Uniform sampling of tilings size-biases the component. With $K_N$ components,

$$
 \Pr(W_N=1/Z_N)=F_N/Z_N,\qquad
 \mathbb E[W_N^{-1}]=K_N\ge F_N.
$$

Consequently $\mathbb E[W_N^{-r}]\ge L_N Z_N^{r-1}$ for every $r>0$. By separating $L_N$ singleton terms and pooling everything else,

$$
 p_N\ \le\ \frac{(Z_N-L_N)^2+L_N}{Z_N^2}.
 \tag{3}
$$

These are one-sided estimates. For perspective the explicit subfamily alone has probability at most $\exp[(h_0-\log(3)/8)V+O(N^2)]$, since each disjoint $2^3$ block has three choices. Its large count is therefore quite compatible with a dominant component.

## 3. Positive moments and upper tails

Write $s,m$ for the limits of $\log Z_N/V,\log M_N/V$. Both exist and equal the respective suprema over even sides. Indeed, for fixed even $n$, pack $\lfloor N/n\rfloor^3$ copies of the $n$-cube, filling the even leftover strips with fixed $2^3$ patterns. Every product of local components lies in a single global component, as one can perform its internal flips. Distinct products consist of disjoint tiling sets, though they may become connected by extra flips. This gives the required product lower bounds for $Z_N,M_N$ and thus the supremum formulas by taking a liminf. Both are finite, since at each of $V/4$ steps the least free voxel allows at most three choices. Also $m>0$ by the connected $2^3$ choices.

For $0\le x<m$ put

$$
 D_N(x)=\#\{T: |C(T)|\ge e^{Vx}\},\qquad
 S(x)=\lim_{N\to\infty}V^{-1}\log D_N(x).
$$

The limit exists, is concave and nonincreasing, and $S(0)=s$. To see this, take $H(x)$ as the limsup, using $\log 0=-\infty$. For any $y<m$, sufficiently large cubes have at least one qualifying component, so $H(y)\ge y$. For $0\le u,v<m$ and $0\le\lambda\le1$,

$$
 \liminf_N V^{-1}\log D_N(x)
 \ \ge\ \lambda H(u)+(1-\lambda)H(v)
 \quad\text{if}\quad x<\lambda u+(1-\lambda)v.
 \tag{4}
$$

Choose fixed even blocks separately approximating the two limsups. Split the large cube by one even cut into volume fractions approaching $\lambda,1-\lambda$, packing each part with copies of its own block and again fixing any leftover strips. The product of qualifying sizes exceeds the threshold for all sufficiently large $N$ by strict slack. The count of qualifying tilings is at least the product of the local counts. Approximating the limsups arbitrarily closely proves (4). Use $u=x$, $x<v<m$, and let $\lambda\uparrow1$ to get existence. To obtain concavity at equality, mix the proposed two-block construction with an arbitrarily small fixed volume fraction of blocks above the target. The same packing proof applies to three strips. Send the extra fraction to zero.

Define $S(m)$ by the left limit, without asserting attainability at exactly $m$. The extension is continuous, including at zero by concavity and monotonicity. For $q\ge0$ this gives

$$
 \lim_N -V^{-1}\log\mathbb E[W_N^q]
 =(q+1)s-\max_{0\le x\le m}\{S(x)+qx\}.
 \tag{5}
$$

Indeed $\sum_T |C(T)|^q$ is bounded below by $D_N(x)e^{qVx}$ for each $x<m$. For the reverse rate bound, partition $[0,m]$ into finitely many intervals. Each interval contributes at most the count at its lower endpoint times the power at its upper endpoint, including $m$ in the final interval. No component exceeds $e^{Vm}$ by the supremum formula. Refine the mesh after taking the large-volume limit and divide by $Z_N^{q+1}$. Equivalently the upper tail of $V^{-1}\log W_N$ at $x-s$, for $0<x<m$, has logarithmic probability per voxel $S(x)-s$, by sandwiching between nearby thresholds.

In particular the collision exponent $I=\lim -V^{-1}\log p_N$ exists. The largest weight bounds the collision probability above and its square bounds it below, giving

$$
 s-m\ \le\ I\ \le\ 2(s-m).
 \tag{6}
$$

Thus exponential decay in volume is equivalent to a strict entropy gap. The [small-cube check](check_output.txt) enumerates all $44\,913$ tilings at $N=4$ and verifies connectivity by grouping the three completions of each removed flippable pair. Together with the least-voxel bound this gives $m\ge\log(44913)/64$ and $I\le 2(\log(3)/4-\log(44913)/64)<0.214542$.

## 4. A planar bound improving the collision estimate

For $u=67/200$, let $G(D)$ count tilings of any finite subset $D$ of the square lattice by dominoes and $2\times 2$ squares, giving each piece weight $u$. I claim $G(D)\le1$. This yields

$$
 Z_N\le u^{-V/4},\qquad
 I\le 2\left(-\frac{\log u}{4}-\frac{\log(44913)}{64}\right)<0.212048.
$$

Indeed process the cube one horizontal layer at a time. Once incoming slabs are fixed, the remaining sites in this layer must be tiled by footprints of newly started slabs. A square finishes in this layer, while a domino reaches up to the next layer. The last layer restricts the choices further. Backward induction bounds the total weighted sum by one. Every completed cube tiling has weight $u^{V/4}$.

**Proof of the planar claim.** Induct on $|D|$, with empty weight one. At a site with left and lower neighbors missing there are at most three options. Show that along a specified branch of at most four successive choices of this kind, a nonempty remainder with at most one option at such a site is reached, or a site with at most two options occurs before the fourth choice.

Take a run in the bottommost row beginning at $(0,0)$ after translation. If length one, the claim about options holds immediately. For length two or three select upward dominoes from left to right until only the rightmost site of the run remains. It has at most one option. Throughout, stop early whenever fewer than three choices are available.

For length at least four choose in order

1. an upward domino at $(0,0)$,
2. a rightward domino at $(1,0)$,
3. an upward domino at $(1,1)$,
4. an upward domino at $(3,0)$.

Each chosen site has no free left or lower neighbor. At step two the availability of all three options implies that $(1,1)$ and $(2,1)$ exist, by the square option. If all steps succeed, $(2,1)$ remains with only its upper neighbor possible. No square can cover it.

At each branching along this path, the other two subtrees have weight at most one each by induction. Set $R_0=u$, $R_{j+1}=u(2+R_j)$. Stopping with at most two options costs at most $2u\le R_1$ and occurs after at most three choices. The terminal single option costs at most $R_0$. Thus $G(D)\le R_4=0.999048792209375$ for nonempty $D$. This proof requires no regular shape of the available planar region.

## 5. Remaining question

The construction controls unusually small weights, while (5) characterizes moment rates in terms of a still unknown entropy curve. Neither proves $s>m$. Even at $s=m$ one would have to distinguish constant, polynomial and faster subexponential scales. There is no claimed normalized limiting law. The equilibrium ordering studied by [Rakala et al.](https://arxiv.org/abs/2109.02619) and the finite-density phases in [Mandal et al.](https://arxiv.org/abs/2109.02611) do not by themselves identify connectivity under the specified moves. A simulation staying in one flip component cannot measure its own equilibrium weight simply from stationarity.
