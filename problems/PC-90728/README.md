# A band-centre bound for real random hopping at square-lattice pi flux

Partial result on the extension in Milestone 6 of [PC-90728, #5730](https://github.com/OpenRSI-Foundation/physics-commons/issues/5730). On the nearest-neighbor square lattice use fixed real signs with product $-1$ around each plaquette. Independently multiply each edge, in both directions, by an i.i.d. positive magnitude $w$ with $w\le C_0<\infty$ and $\mathbb E w^{-s}<\infty$ for some $s>0$. Use no site terms. Write $\nu$ for the expected spectral measure per site of the infinite operator. For large $T$,
$$
 \boxed{\displaystyle \nu([-e^{-T},e^{-T}])\le C T^{-5/3}(\log T)^{1/3}.} \tag{1}
$$
In particular there is no atom at zero. If $1-W\le w\le1+W$ with $0\le W\le1/2$, uniformly over these laws,
$$
 \nu([-e^{-T},e^{-T}])\le C\left(T^{-2}+W^{2/3}T^{-5/3}(\log T)^{1/3}\right). \tag{2}
$$
Both estimates also hold on the honeycomb with positive hopping, including (1) for uniform $[1-W,1+W]$ up to $W=1$.

[Bai, #6836](https://github.com/OpenRSI-Foundation/physics-commons/issues/6836) proved (1) for uniform $[0,1]$ on the honeycomb. We follow the monomer, boundary compression and determinant scheme of [that proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/0032379b8ae79d296a5e50821f065e2a1021be2a/pc-90728/PROOF.md). The square geometry requires a different tile, a simultaneous four-side rounding with new corner indices, and a staggered tiling to join arbitrary deterministic boundary patterns. We also track disorder strength in the boundary concentration step. For background see [Kenyon's lectures](https://arxiv.org/abs/0910.3129), [Motrunich, Damle and Huse](https://arxiv.org/abs/cond-mat/0107582) and [Mudry, Ryu and Furusaki](https://arxiv.org/abs/cond-mat/0207723).

## 1. Geometry and signs

Rescale magnitudes by their fixed upper bound so $w\le1$. This shifts $T$ by a constant, uniformly bounded in (2). Write $X_e=-\log w_e$. For the square graph use $A=\mathbb Z^2$ and $B=\mathbb Z^2+(1/2,1/2)$, with each $B$ joined to its four corners. The map $(x,y)\mapsto(x+y,x-y)$ gives the ordinary square graph. All sign patterns with the indicated flux are gauge equivalent by multiplying at vertices, since the ratio of two patterns has trivial product on each cycle. Thus the expected diagonal spectral measures are identical under translations.

The tile $Q_L$ consists of both kinds of sites in $[0,L]^2$. It has $(L+1)^2$ corners and $L^2$ centers. Only the $4L$ perimeter corners can meet exterior edges. Let $Z_L(U)$ be the weighted perfect matching sum after omitting a feasible set $U$ of perimeter corners. Such a set has size $2L+1$. An example matches each center to its southwest corner. We use unsigned products of magnitudes as weights.

If no deleted or exterior site lies strictly inside any cycle of a finite matched region, the absolute determinant of its signed bipartite hopping block equals the matching sum. On an alternating cycle of length $2m$ the $v$ interior sites are matched internally. There are $v+m-1$ enclosed squares by Euler's identity. The flux sign $(-1)^{v+m-1}$ cancels the relative permutation sign $(-1)^{m-1}$ because $v$ is even. Apply this on each symmetric-difference cycle. It applies to $Q_L\setminus U$.

## 2. Free boundary comparison

Let $W_L(y)$ sum over all matchings in $Q_L$ with weight given by their edge product times $y^k$, where $k$ counts unmatched vertices off the perimeter. Hence $W_L(0)=\sum_U Z_L(U)$.

First, for a constant $a$ large enough,
$$
 \mathbb E\log(W_L(e^{-aL})/W_L(0))=O(1).                             \tag{3}
$$
Move an unmatched center to its southwest corner by inserting the edge. If a match is displaced the next unmatched center has strictly lower coordinate sum. Continue to a free corner and repeat until all centers are matched. Then for an unmatched interior corner insert the edge to its northeast center. Continue from the displaced corner of strictly larger coordinate sum until reaching the perimeter. Each procedure reduces $k$ and uses at most $2L+2$ distinct inserted edges. The possible alternating paths including the final displaced edge number at most $e^{CL}$, by choosing a start, direction, length and at most three displacement choices per step. The final matching and the ordered path list recover the original by reversing symmetric differences. For initial count $k\ge1$ there are at most $e^{C' Lk}$ lists.

By the exponential moment for $X_e$ and a union bound, except with probability $O(e^{-cL})$ the sum on the inserted edges of every possible path is at most $bL$ for fixed large $b$. Each path then loses at most a factor $e^{bL}$ in weight since removed weights are at most one. Sum the geometric bound in $k$ for $a>b+C'+1$. On the exceptional event use the trivial log-ratio bound $CL^2+\sum_e X_e$ from counting subsets and one deterministic matching, with second moment $O(L^4)$. This proves (3) by Cauchy–Schwarz.

### Compressing the perimeter

Grow $Q_L$ outward on all four sides by $h$ layers, $1\le h\le L$, so the final side is $R=L+2h$. Orient the perimeter cyclically. For current side $n$ assign to each side its starting corner and exclude its last, numbering its old perimeter sites $j=0,\ldots,n-1$. Each has a fresh exterior center just outside the side and half a step ahead, called center $j$. This assigns $4n$ different centers, leaving four extra centers at the corners of the new layer.

Match each old perimeter hole to its assigned center. Each remaining assigned center $j$ can take the new perimeter site of index $j+1$ or $j+2$ on the same side, since the new side starts one step earlier along that coordinate. Match the four extra centers to the four new starting corners of index zero. Thus a nonhole index can be advanced by one or two at each layer, with one new nonhole born at zero on each side.

On one side let $b_0<\cdots<b_{p-1}$ be the original nonhole indices. Put
$$
 c_i=i+h\lceil(b_i-i)/h\rceil,\qquad
 b_i(r)=r+\min(b_i+r,c_i),\quad 0\le r\le h .
$$
These lists increase strictly with $i$, advance by one or two with $r$, and stay within the side. The new corner indices born along the way advance by exactly one per later layer, occupying $0,\ldots,r-1$ at layer $r$ and disjoint from the original list. Every original matching therefore extends, keeping its edges. For $r=h$ the data of the original list reduce to the multiplicities of the nondecreasing values $(c_i-i)/h$ in $0,\ldots,\lceil L/h\rceil$. Including all four sides and all possible counts, the family $\mathcal U$ of output omission sets has
$$
 \log|\mathcal U|\le C (L/h)\log(2L).
$$
Let $J$ be the set of bonds of the larger tile touching the added layers, $|J|\le CLh$. The extension is injective by restriction. Conversely any free-boundary matching at size $R$ restricts to one at $L$, with at most $2^{|J|}$ extensions of no greater weight. Consequently
$$
 W_R(0)\le 2^{|J|} W_L(0)
 \le 2^{|J|} e^{\sum_{e\in J}X_e}\sum_{U\in\mathcal U}Z_R(U).           \tag{4}
$$

### Concentration and small disorder

For $f_U=\log Z_R(U)$ a single-coordinate change of $X_e$ costs at most the size of the change. In the exposure martingale each increment conditional on previous coordinates has the form $g(X)-\mathbb Eg(X)$ with $g$ 1-Lipschitz. Jensen with an independent copy $X'$ gives the moment bound $\mathbb E\cosh(\lambda(X-X'))$ by symmetrization. This is at most $\exp(C\lambda^2)$ for $|\lambda|\le s/2$ by the exponential moment. For (2), $X$ ranges over an interval of length at most $3W$ after rescaling, so one has $\exp(CW^2\lambda^2)$ for all $\lambda$ by the cosh bound. At $W=0$ there is no fluctuation.

Set $D=(L/h)\log(2L)$. Iterating over $O(L^2)$ variables and bounding the maximum by a log sum of exponentials gives a cost $C L\sqrt D$ for $\mathbb E\max_U(f_U-\mathbb Ef_U)$ on this family, taking $\lambda$ of order $\sqrt D/L$. Under (2) the cost is $C W L\sqrt D$ by using $\sqrt D/(WL)$. The constants in (3) can be chosen uniformly in (2) since $X$ is bounded. Combining (3)–(4), including the log family size, gives
$$
 \mathbb E\log W_R(e^{-aR})\le \max_U\mathbb E\log Z_R(U)+C L h,
 \quad h=\max(1,\lceil (\delta^2 L\log(2L))^{1/3}\rceil),            \tag{5}
$$
where $\delta=1$ in (1), $\delta=W$ in (2). The separate additive log family size is bounded by $\min(CD,4R\log 2)$.

## 3. Joining the square tiles

Tile the vertex set by translates of $Q_R$ with origins $i v+j w$ for integers $i,j$, where
$$
 v=(R+1/2,1/2),\qquad w=(-1/2,R+1/2).
$$
These vectors preserve the full lattice, interchanging its colors. The translates are disjoint: any translation with $i^2+j^2\ge2$ has length greater than the tile diameter, and for the four remaining neighbors one coordinate separates the tiles. The lattice index is $2|\det(v,w)|=2R^2+2R+1$, exactly the tile population, proving coverage.

Choose a deterministic omission set maximizing (5) and assign each hole to **one** incident side, including at corners. Reflect the template horizontally when $i$ is odd and vertically when $j$ is odd (reverse the first and second coordinate respectively). Each side facing the next tile in the $v$ direction therefore has identical assigned hole indices in increasing physical height on both sides of that seam. Join these bijectively: the edge from $(R,k)$ to $v+(0,k)$ has displacement $(1/2,1/2)$. For the $w$ direction the edge from $(k,R)$ to $w+(k,0)$ has displacement $(-1/2,1/2)$. The rule matches each hole once.

Take the tiles $0\le i,j<n$. Omit only holes whose prescribed partner is outside these tiles. Every omitted site connects to infinity through its missing partner and the exterior tiles, using their internal connectivity and the same geometrically available seam edges. Thus no cycle of the remaining graph encloses any missing vertex. With the signs of Section 1 and $K_n$ the resulting square hopping block of size $m_n$ we have
$$
 \mathbb E\log|\det K_n|\ge n^2\max_U\mathbb E\log Z_R(U)-C n^2 R.     \tag{6}
$$
Indeed restrict the matching sum to these joins. Only $O(n^2R)$ deterministic seam edges are used. The interior weights have the same law after reflection and reversal of colors. The signs of other seam choices cannot cause cancellation by the cycle argument. Also $2m_n=n^2(2R^2+2R+1)-O(nR)$.

For $\eta=e^{-2aR}$, use Cauchy–Binet as in Bai's Section 3. The square root of $\det(K_n^*K_n+\eta^2 I)$ is at most the sum of the absolute minors of size $j$ times $\eta^{m_n-j}$ over all $j$ and choices of rows and columns. Bounding each minor by its permanent in absolute entries gives the full matching sum with fugacity $\sqrt\eta$ per unmatched site. Drop seam edges and restore omitted vertices as perimeter holes. There are at most $2^{C n^2 R}$ seam choices and all endpoints so exposed have free perimeter status in their own tiles. Hence the sum is bounded by this factor times the product of the tile quantities $W_R(e^{-aR})$. Subtract (6) in expectation and apply (5). With $s_j$ the singular values,
$$
 \tfrac12\mathbb E\sum_{j=1}^{m_n}\log(1+\eta^2/s_j^2)\le C n^2 R h .
$$
The expected measures putting mass $1/(2m_n)$ at each $\pm s_j$ converge weakly to $\nu$ at fixed $R$. Indeed all fixed power moments agree away from the outer boundary layer, a vanishing fraction, and the operators are uniformly bounded. Pass first with continuous upper truncations of the log integrand, then by monotone convergence to get
$$
 \int \log(1+e^{-4aR}/x^2)\,d\nu(x)\le C h/R .
$$
Take $L=\lfloor T/(12a)\rfloor$ increasing $a$ to at least one. Then $R\le3L$ and $R\asymp T$. On $|x|\le e^{-T}$ the integrand is at least $T$. This proves (1) and (2).

## 4. Honeycomb and scope

On the honeycomb use [Bai's Sections 1–4](https://github.com/wwwbxy123/physics-commons-solutions/blob/0032379b8ae79d296a5e50821f065e2a1021be2a/pc-90728/PROOF.md) with the same $h$ as (5). The triangular extension there uses $R=L+3h$, the same log family bound and $O(Lh)$ new edges. The perimeter size gives the extra $O(R)$ bound on the log family size. The path estimate uses at most $L$ new edges and the exponential moment of $X$, and the concentration calculation is exactly the one above. The three-color seam matching and determinant bound are distribution independent apart from the finite mean cost of a seam. Taking $L=\lfloor T/(16a)\rfloor$ gives the two claims there as well.

The Gade exponent remains undetermined. Estimate (1) gives the range $\alpha<5/3$ of the logarithmic test in the square extension. We assume fixed plaquette sign and exclude random sign reversals. [#8774](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774) mentions this problem in a different model with magnetic phases and diagonal disorder.

Run `python -B -I -X utf8 check.py` with the standard library. The [finite checks](check.py) test tiling, seam offsets, corner handling, rounding and determinant signs on small tiles. They do not certify the infinite-volume asymptotic. [Output](check_output.txt) · [Work log](log.md).
