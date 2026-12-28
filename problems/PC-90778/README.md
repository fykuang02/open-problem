# Pointwise heat capacity above the harmonic floor and local plane selection on kagome

Partial result for [PC-90778, proposal #5777](https://github.com/OpenRSI-Foundation/physics-commons/issues/5777). Write $b=\beta J$, $\varepsilon=b^{-1/2}$, $h=\sqrt{\varepsilon}$. There are $N=3L^2$ unit spins. The up triangle at cell $p$ contains its three spins $S_k(p)$ and the down triangle there contains $S_0(p), S_1(p-e_1), S_2(p-e_2)$. For triangle sums $s_t$ put
$$
 U=H/J+N=\tfrac12\sum_t |s_t|^2,\qquad c_L=N^{-1}\operatorname{Var}(bU).
$$
At a spin $C$ shared by two triangles let $F_C$ be the largest $|\det(C,P,Q)|$ over spins $P,Q$ chosen one from each of the two triangles, excluding $C$.

**Theorem.** For some absolute $\eta>0$,
$$
 \liminf_{b\to\infty}\liminf_{L\to\infty} c_L\ \ge\ \frac56+\eta .
 \tag{1}
$$
Also, under the canonical law, for every site and sufficiently large $b,L$,
$$
 \mathbb E\log_+(F_C/h)\ \le\ C_0(1+L^{-1}\log b)
 \tag{2}
$$
with $\log_+(0)=0$. Thus the local fold divided by $b^{-1/4}$ is tight in the order of limits of the question. Every local limit as volume and inverse temperature go to infinity in that order is supported on common-plane ground states, hence on three-colorings with a global choice of triad.

[Bai, #6457](https://github.com/OpenRSI-Foundation/physics-commons/issues/6457) proved the free-energy coefficient and logarithmically averaged specific heat. I use Lemmas 1 and 3, the diagonal integral and the partition-function lower bound of [Bai's proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/e97d51f19518a910549e234435b53a62764407c0/pc-90778/PROOF.md). Below I introduce marked transfers to prove (2), obtain a conditional Gaussian and quartic law on fixed patches, and show that the quartic part adds strictly positive variance per site. This addresses the soft-mode picture of [Chalker, Holdsworth and Shender](https://pubmed.ncbi.nlm.nih.gov/10046010/) and [Zhitomirsky](https://arxiv.org/pdf/0805.0676). It does not establish the pointwise value $11/12$ or the below-equipartition upper bound.

## 1. Controlling large folds

### The diagonal integral

Let $W=\int\exp(-bU)\,d\sigma^{\otimes N}$ with $\sigma$ uniform probability on the sphere. The lower bound in the preceding work gives $W\ge C^{-L^2}\varepsilon^{(11/2)L^2}$. For upper bounds use integer bins $k_t\ge1$, imposing $|s_t|\le k_t\varepsilon$ and summing with weights $\prod_t e^{-(k_t-1)^2/2}$. Constants $C,c$ can change from line to line.

Here is the transfer notation and the accounting from §3 of Bai. Drop the down constraints at diagonal $D_0$, with $D_j$ the cells of coordinate sum $j\bmod L$. Sweep $D_{L-1}$ down to $D_0$. At a given diagonal number cells cyclically by $p_{i+1}=p_i+e_1-e_2$. With $n_i=S_0(p_i)$ fixed, the up condition at $p_i$ costs at most $C(k_t\varepsilon)^3\,d\theta_i$ for the other two spins, which lie within $Ck_t\varepsilon$ of
$$
 a_i=-n_i/2+(\sqrt3/2)u_i(\theta_i),\qquad b_i=-n_i-a_i ,
$$
where $u_i$ is a unit circle in $n_i^\perp$ oriented so $a_i'=n_i\times a_i$, $b_i'=n_i\times b_i$. Integrating $S_0$ on the next higher diagonal at $q_i=p_i+e_1=p_{i+1}+e_2$ costs at most $(k'_i\varepsilon)^2$ for the down condition there and leaves a constraint on the two spins at $p_i,p_{i+1}$. In angles it implies
$$
 |f_i|\le C\varepsilon K_i,\quad
 f_i=a_i\cdot b_{i+1}+\tfrac12,\qquad
 K_i=k_{p_i}+k_{p_{i+1}}+k'_i
 \tag{3}
$$
with $k_p$ an up bin and $k'_i$ the down bin at $q_i$. This constraint is used on diagonals $D_0,\ldots,D_{L-2}$ only.

The indicator in (3) is the kernel of $T_i$ in variables $(\theta_i,\theta_{i+1})$. Its $L^2$ operator norm is at most $C h\sqrt{K_i}$ by Bai's Lemma 3, also valid for pointwise smaller nonnegative kernels. The cyclic integral is bounded by the product of these norms except that the first and last kernels use Hilbert–Schmidt norms at most $2\pi$. This is uniform in the $n_i$, so the sweep continues. The total power of $\varepsilon$ is at least
$$
 3L^2+2L(L-1)+(L-1)(L-2)/2.
$$
All fixed powers of local sums of bin labels can be paid for by the Gaussian bin weights at total cost $C^{L^2}$ provided each label enters boundedly often.

### Marking a spin

A spin at role 1 of the up triangle at $p_i$ is shared with the down triangle at $q_i$. Its fold differs from $|\partial_{\theta_i} f_i|$ by at most $C\varepsilon K_i$. Indeed one determinant uses $n_i$, the shared spin and the spin at role 2 of $p_{i+1}$. Replacing either auxiliary spin by the other available choice changes the determinant up to sign by at most the corresponding triangle error. Apply the up approximations above. The fold shared at role 2 with $p_{i+1}$ similarly gives $|\partial_{\theta_{i+1}}f_i|$. These restrictions on angles can therefore be imposed **before** dropping the down spin from the integral. They do not depend on that spin.

Consider a mark with $Mh\le F_C<2Mh$ for dyadic $M\ge1$. Its gain will be $M^{-1/4}$ over the preceding norm bounds, allowing increased fixed powers of nearby bins. To choose a sweep, take the up triangle containing this spin in the original coordinates.

1. If another spin of that triangle has fold at least $h$, make this triangle a down triangle and the two indicated spins its roles 1 and 2, respectively.
2. Otherwise keep this triangle up and make the marked spin its role 1. The role 2 spin on that up triangle has fold below $h$.

These choices use at most twelve coordinate systems. In the honeycomb incidence graph a spin joins $U(p)$ to $D(p+d_k)$ for $d_k=0,e_1,e_2$. For any permutation the differences of the permuted last two vectors from the first form a unimodular basis. A linear change of cells and a shift of the down indices implement that permutation. Negating the cells while exchanging the two kinds of triangles also preserves incidence.

Write $K=K_i+K_{i-1}$ for a mark at $i$. When $K\ge c/h$ with a sufficiently small fixed $c>0$, the extra gain follows just by allowing a larger power of $K$, since $M\le1/h$. Otherwise all derivative errors are at most $h/4$, choosing $c$ small. Two elementary section estimates will be useful. For a sinusoid of amplitude $A>0$, the length where its value lies in an interval of size $R$ is at most $C\sqrt{R/A}$. If restricted to absolute derivative at least $d>0$, the bound is $CR/d$. Both follow by splitting the circle into monotone arcs.

In case 1 the two absolute derivatives of $f_i$ are at least $Mh/2$ and $h/2$. Schur's test with the two section lengths gives $\|T_i^{\rm restricted}\|\le C hK M^{-1/2}$.

In case 2 require $|\partial_{\theta_i} f_i|\ge Mh/2$ and $|\partial_{\theta_i} f_{i-1}|\le2h$. Split into two branches.

- If $|a_i-n_{i+1}|\ge hM^{-1/2}$, the $\theta_i$ section has length at most $ChK/M$. The $\theta_{i+1}$ section has length at most $ChKM^{1/2}$. To see the latter, put $d=|a_i-n_{i+1}|$. As a sinusoid in the second angle, $f_i$ has offset $d^2/4$ and amplitude $(\sqrt3/2)|a_i\times n_{i+1}|$. Near $d=0$ the amplitude is comparable to $d$ and the offset is less than half the amplitude. The allowed length is then $O(\varepsilon K/d)$ by a derivative bound when the interval is narrow, and trivially also when it is wider. Away from $d=0$ the amplitude is bounded below on the support, since near the antipode $f_i$ is close to one. Use the square-root section bound there. Schur gives $ChK M^{-1/4}$.
- If $|a_i-n_{i+1}|< hM^{-1/2}$, transfer this restriction on $\theta_i$ to $T_{i-1}$. Its allowed length is $O(hM^{-1/2})$ since $a_i$ runs around a circle of fixed radius. At fixed $\theta_i$ the $\theta_{i-1}$ section has length $O(h K)$. Indeed, if $b_i$ is away from $n_{i-1}$, apply the square-root bound to $f_{i-1}$, again excluding the antipode. If $b_i$ is within a sufficiently small fixed distance of $n_{i-1}$, use $|\partial_{\theta_i} f_{i-1}|=|a_{i-1}\cdot(n_i\times b_i)|\le2h$. This sinusoid in $\theta_{i-1}$ has amplitude bounded below and offset small compared with its amplitude because $|n_i\times b_i|=\sqrt3/2$ and $n_{i-1}$ is close to $b_i$. The section length is $O(h)$. Thus the Hilbert–Schmidt norm of the restricted preceding kernel is at most $Ch\sqrt K M^{-1/4}$. Leave $T_i$ at its ordinary bound.

This proves a gain on one member of the pair $(i-1,i)$, keeping the ordinary bound on the other. Branching uses at most two positive terms. All estimates are uniform in the axes fixed at this stage of the sweep.

### Summing without a logarithmic multiplicity per site

Let $W_F=\sum_C\log_+(F_C/h)$. Each configuration admits a set of marks in one coordinate system, with disjoint transfer pairs on each diagonal, such that
$$
 W_F\le C_1\left(L^2+L\log(1/h)+\sum_{\rm selected}\log M\right).
 \tag{4}
$$
Indeed keep the coordinate system carrying the largest total weight, losing at most a factor twelve. Discard the omitted layer and any marks whose pairs touch a trace exception, losing $O(L)$ spins of weight at most $\log(1/h)$ each. Each role 1 identifies a unique kernel. Color the bounded-degree overlap graph of kernel pairs with boundedly many colors and retain the heaviest class. Rounding down to dyadic weights costs at most $N\log2$.

For $\delta>0$ with $\delta C_1<1/8$, majorize $\exp(\delta W_F)$ by summing the resulting upper bounds from (4) over choices of systems, selected subsets, mark types and dyadic labels, imposing only the selected restrictions. No dyadic label is summed at an unselected spin. For each fixed choice the restrictions can be weakened to the angular restrictions above on the relevant diagonals. There are at most $C^{L^2}$ choices apart from the dyadic labels, and on each selected mark the sum $\sum_{M=1,2,4,\ldots}M^{\delta C_1-1/4}$ converges. The disjoint pairs ensure that each gain is counted once. Summing bin weights and dividing by the lower bound on $W$ gives
$$
 \mathbb E\exp(\delta W_F)\le C^{L^2}\varepsilon^{-C L}.
$$
Jensen and site symmetry give (2). In addition, concavity of $-\log W$ in $b$ and the same two ordinary partition bounds at $b,b/2$ give
$$
 \mathbb E |s_t/\varepsilon|^2\le C(1+L^{-1}\log b)
 \tag{5}
$$
by triangle symmetry. In fact $b\mathbb E U\le2\log(W(b/2)/W(b))$. Thus locally all triangles become perfect stars and all adjacent stars have the same plane in the limit. A neighbor of a star in that plane sharing one spin must use the same other two directions, proving the selection assertion.

## 2. Fixed-patch limits with a common exterior

It suffices for (1) to work along sequences with $b,L\to\infty$ and $(\log b)/L\to0$. For each $b$ in an approximating sequence for the iterated lower limit we can take $L$ arbitrarily large. On such sequences (2),(5) are bounded by absolute constants.

Fix a patch of $m$ by $m$ whole cells and let $\mathcal T$ be all triangles touching it. Write
$$
 H_{\rm loc}=\tfrac12\sum_{t\in\mathcal T}|s_t/\varepsilon|^2 .
$$
Condition on the exterior spins. Use a frame anchored by a whole exterior triangle immediately outside the patch. Choose its first spin as the first axis and the normalized component of its second spin perpendicular to the first as the second axis. Degenerate frames can be defined arbitrarily on a null set. In this plane use the three unit vectors spaced by $120^\circ$ beginning with the first axis. Assign each spin to the nearest of these three in azimuth, breaking ties arbitrarily. Condition also on the patch assignment. Let $H_{\rm loc}^{(1)},H_{\rm loc}^{(2)}$ be energies of two independent draws with this same exterior and assignment, sampled over the original Gibbs distribution of the conditioning data. Then
$$
 \mathbb E\operatorname{Var}(H_{\rm loc}\mid\text{exterior, assignment})
 =\tfrac12\mathbb E (H_{\rm loc}^{(1)}-H_{\rm loc}^{(2)})^2 .
 \tag{6}
$$
We will pass this pair to a finite-dimensional weak limit. This use of two copies avoids an assumption that conditional variances are lower semicontinuous in the exterior.

### Coordinates and tightness

On this fixed patch and a fixed connected collar including the anchor, the heights above the anchor plane are $O_{\mathbb P}(h)$ and the azimuthal deviations from the assigned directions are $O_{\mathbb P}(\varepsilon)$. Here the constants in tightness may depend on $m$. To verify it, the triangle errors are $O_{\mathbb P}(\varepsilon)$ by (5). Thus all within-triangle pair dot products are $-1/2+O_{\mathbb P}(\varepsilon)$, by squaring the sum of each pair. Start with the anchor, whose third spin has height $O_{\mathbb P}(\varepsilon)$. A triangle sharing a spin with an already reached triangle has its new spins within $O_{\mathbb P}(h)$ of the plane spanned by the shared spin and one earlier companion, by (2) and a cross product bounded away from zero with probability tending to one. This propagates the height bound. Taking planar projections changes the dot products by $O_{\mathbb P}(h^2)$, so planar relative angles are within $O_{\mathbb P}(\varepsilon)$ of $\pm 120^\circ$. Propagate through finitely many triangles. Every triangle then has three different labels with probability tending to one. The argument applies to each replica by its marginal law.

Write $n_i$ now for the assigned planar unit vectors and $p_i$ for their positive quarter turns. Write $y_i$ for height and $\varepsilon x_i$ for azimuthal deviation. Let $M$ be the scalar triangle incidence matrix on interior sites with rows $\mathcal T$, and $M_o$ its exterior columns, so the vertical residual is $(My+M_o y_o)/\varepsilon$. Let $M^+$ be the Moore–Penrose inverse. Use the coordinates
$$
 y=-M^+ M_o y_o+h v+\varepsilon u,\qquad
 v\in\ker M,\quad u\in(\ker M)^\perp .
$$
Here $y_o$ denotes only exterior heights. The tight exterior data needed are $y_o/h$, $x_o$ and $d=(I-MM^+)M_o y_o/\varepsilon$, along with the labels. Tightness of $d$ and $u$ follows by orthogonal projection of the vertical residual and (5), since $M$ is fixed. This also gives tightness of $v$.

Pass to any subsequential limit of these data and both replicas. Denote the limiting scaled height field by $z$ with $z_o=\lim y_o/h$ and $z_{\rm in}=-M^+M_o z_o+v$. Each triangle in $\mathcal T$ has zero sum of the $z_i$ since its physical sum of heights is $O_{\mathbb P}(\varepsilon)$. In the following formulas $x,u,v$ denote interior coordinates. The limiting local energy is
$$
 \mathcal H(x,u,v)=\tfrac12\|Ax+a_o+Q(z)\|^2+\tfrac12\|Mu+d\|^2 ,
 \tag{7}
$$
where
$$
 (Ax)_t=\sum_{i\in t,\ {\rm in}}p_i x_i,\quad
 (a_o)_t=\sum_{i\in t,\ {\rm out}}p_i x_i,\quad
 Q_t(z)=-\tfrac12\sum_{i\in t} n_i z_i^2 .
$$
This follows by expanding the planar components $\sqrt{1-y_i^2}(n_i\cos(\varepsilon x_i)+p_i\sin(\varepsilon x_i))$. On compact sets in the scaled variables the convergence holds also for first derivatives in interior coordinates.

**Conditional law in this limit.** Given the limiting exterior data and assignment, the two replicas are independent with common density proportional to $\exp(-\mathcal H)$ in their Euclidean coordinates. To see this, the sphere area in height and azimuth is flat. Every interior coordinate change above has constant Jacobian for fixed exterior data. For bounded scaled coordinates and small $\varepsilon$ the sector and height boundaries are absent. Integrate by parts in any interior coordinate against a smooth compactly supported test of both replicas, times any compactly supported continuous test of the conditioning data, on proper label patterns. Pass to the limit by the stated compact convergence. After disintegration, using a countable dense collection of tests, the conditional measure multiplied by $\exp(\mathcal H_1+\mathcal H_2)$ has all distributional derivatives zero on the full product of the two coordinate spaces. It is a constant times Lebesgue measure. Normalization gives both integrability and independence for almost every conditioning datum. No uniform integrability at infinity was invoked. Truncation from below in (6) now gives a lower bound by the mean conditional variance of (7), via nonnegativity and weak convergence of the energies.

### The hard coordinates

$A$ is injective. Sweep cells in increasing order of coordinate sum for a homogeneous solution with frozen exterior. The down equation fixes the role 0 variable since the other two are already zero. The up equation then sets the other two to zero by nonparallel tangents. For $M$ the same sweep leaves at most one scalar freedom per cell, so $\operatorname{rank}M\ge2m^2$. Put
$$
 P=I-AA^+,\qquad r=P(a_o+Q(z)),\qquad V(v)=\tfrac12\|r\|^2 .
$$
At fixed $v$, translating $x$ to its least-squares center and integrating out $x,u$ gives a Gaussian energy of variance $(3m^2+\operatorname{rank}M)/2$, independent of $v$, plus $V(v)$ and a constant. The Gaussian determinant is independent of $v$, and the soft density is proportional to $e^{-V(v)}$ on $\ker M$. Thus the mean conditional variance from (7) is at least
$$
 \tfrac52m^2+\mathbb E\operatorname{Var}_{v}(V).
 \tag{8}
$$
The outer expectation includes the conditioning data. If an energy variance diverges, the corresponding pair lower bound suffices directly. We next give a uniform extensive bound for the second term.

## 3. An extensive variance from soft directions

### Local witnesses that survive the projection

Use the honeycomb graph of triangles, whose edges are spins. At an interior vertex $t$ take the three faces meeting there. The first two hexagons share an edge $s$ and the third uses the other two edges at $t$. Let $w_1,w_2$ take alternating values $\pm1$ around the first two hexagons, respectively, and vanish elsewhere. They lie in $\ker M$. The Hessian of $Q$ on them is supported at the endpoints of $s$, with values $\pm n_s$ since their only common edge is $s$.

There is a dual vector $\ell\in\ker A^*$ supported at the six vertices of the third hexagon. At each such vertex choose plus or minus the spin direction of its outgoing edge off the loop, choosing the sign to give inner product $\sqrt3/2$ with the incoming loop tangent and $-\sqrt3/2$ with the departing loop tangent in a cyclic traversal. This is possible by the three colors. Contributions cancel along each loop edge, and off-loop tangents pair to zero. The third hexagon hits just one endpoint of $s$, namely $t$, where $\ell_t=\pm n_s$. Hence
$$
 \|P Q''[w_1,w_2]\|\ge1/\sqrt6 .
$$
By polarization one of $w_1,w_2,w_1+w_2$, normalized to unit length and denoted by $w$, satisfies
$$
 \|P Q''[w,w]\|\ge c_*>0 .
 \tag{9}
$$
Indeed the squared norms before normalization are at most fourteen, so $c_*=1/(21\sqrt6)$ suffices. This construction also works when an individual face rotation would be exactly flat.

Choose $J\ge c_4 m^2$ such triples with disjoint neighborhoods for all sufficiently large $m$, by using translates at a fixed sufficiently large spacing and omitting a fixed boundary strip. Use all triangles of each triple and all their spins as a neighborhood. Write $I_j$ for its triangle set. Their spin sets are disjoint, the unit directions $w_j$ are orthogonal, and the support of each $Q'[w_j]$ is in $I_j$. Choices depend only on the label pattern. Denote differentiation in $w_j$ by $\partial_j$.

### Uniform control of local variables

Let $L_j z$ denote the residual after orthogonal projection of the heights on the spins of the $j$th neighborhood onto the two-dimensional tilt space
$$
 z_i=\tau\cdot n_i\qquad(\tau\in\mathbb R^2).
$$
The variables $\|L_j z\|$ are tight uniformly in $m,j$ under the joint limiting law. Indeed, on configurations with zero triangle height sums, each triangle has a unique tilt. The first-order forms of the folds are the determinants with columns $(n_i,z_i)$ for the corresponding triples of spins. This follows by dividing the physical determinants by $h$ and passing to the fixed-patch limit. If all such forms within a connected neighborhood vanish, adjacent tilts agree, since a shared direction and a companion span the plane. Thus $\|L_j z\|$ is bounded by a constant times the maximum absolute form there by finite-dimensional linear algebra, uniformly over the finitely many local labelings. Use (2) and truncation to bound the logarithmic moments of these forms. Also
$$
 \mathbb E\sum_{j=1}^J\|r_{I_j}\|^2\le\mathbb E\|r\|^2\le C m^2 .
 \tag{10}
$$
Indeed, $\|r\|^2\le2\mathcal H$, and (5) bounds the mean limiting energy by truncation and passage to the limit. Constants do not grow with the patch except for its area.

Subtracting a tilt in $Q'(z)[w_j]$ does not change its projection by $P$. For a tilt the derivative on each triangle is
$$
 -\sum_i n_i n_i^{\mathsf T}\tau\, w_{j,i}
 =\sum_i p_i p_i^{\mathsf T}\tau\,w_{j,i}
$$
because the $w_{j,i}$ sum to zero there. The right side belongs to the range of $A$ since $w_j$ has interior support. Hence let $U_j=Q'(L_j z)[w_j]$, extending the residual by zero off the neighborhood. Then
$$
 \partial_j r=P U_j,\quad S_j:=\partial_j V=r\cdot U_j,\quad
 \partial_j\partial_k V=U_j\cdot P U_k+
 \mathbf1_{\{j=k\}}r\cdot Q''[w_j,w_j] .
 \tag{11}
$$
In particular $U_j$ has local support and norm at most $C\|L_j z\|$. Although $P$ is generally nonlocal, it has operator norm one.

### A variance test

For a fixed sufficiently large absolute $K$, call $j$ good at $v$ if $\|L_j z\|,\|r_{I_j}\|\le K$. By tightness and (10),
$$
 \mathbb E\sum_j \mathbf1_{\{j\ {\rm good}\}}\ge J/2 .
 \tag{12}
$$
Here and below $\mathbb E$ averages over both the conditional soft law and the exterior data. If $j$ is good then along $v+s w_j$, $0\le s\le1$, both norms are bounded by a constant $K'$ depending only on $K$. For the second one use
$r(v+s w_j)-r(v)=s P U_j+(s^2/2)P Q''[w_j,w_j]$.
Also $|V(v+s w_j)-V(v)|\le C_K$ by (11), since $S_j$ sees only $r_{I_j}$. Choose a smooth $0\le\chi_j\le1$ of the two local vectors $L_j z,r_{I_j}$, equal to one when both norms are at most $K'$ and zero if either is at least $2K'$, with uniformly bounded derivatives.

The polynomial $s\mapsto S_j(v+s w_j)$ is cubic with leading coefficient $\|P Q''[w_j,w_j]\|^2/2$. Its squared integral over $[0,1]$ is bounded below by $c_*^4/(4\cdot2800)$ by (9) and the squared distance of $s^3$ from lower degrees. Average this inequality on the good set. Translating by $s w_j$ with unit Jacobian, the ratio of densities is bounded by $e^{C_K}$ on that set, and at the translated point $\chi_j=1$. Thus
$$
 \mathbb E\sum_j\chi_j S_j^2\ge c_5 J .
 \tag{13}
$$

Put $f_j=\chi_j S_j$ and $T=\sum_j(S_j f_j-\partial_j f_j)$. Integration by parts under the conditional law gives $\mathbb E_v T=0$ and
$$
 \mathbb E_v(VT)=\mathbb E_v\sum_j\chi_j S_j^2,\qquad
 \mathbb E_v T^2
 =\mathbb E_v\left(\sum_{j,k} f_j(\partial_j\partial_k V) f_k+
                   \sum_{j,k}(\partial_k f_j)(\partial_j f_k)\right).
 \tag{14}
$$
For the last identity move $S_j-\partial_j$ onto the other factor, commute $\partial_j$ through $S_k-\partial_k$, then integrate by parts in $k$. These integrations are valid directly along the selected coordinates. With all orthogonal coordinates fixed, the cutoff in $L_j z$ has bounded support in the $j$th coordinate, independent of the other selected coordinates. In fact $L_j w_j\ne0$ since a pure tilt would violate (9) by the tilt identity. For each cross term one may therefore integrate in the two selected coordinates first. Alternatively the integrable conditional moments in (14) follow from the bounds below and finite mean of $V$. In the case of infinite second moment of $V$ the variance lower bound already holds.

Both sums on the right of (14) are bounded above by $C_K J$ pointwise. For the first, $\|\sum_j f_j U_j\|^2\le C_K J$ by disjoint support, and the diagonal remainder in (11) sees only bounded local residuals when $f_j\ne0$. For the second, denote by active indices those with both cutoff arguments of norm at most $2K'$. Inactive indices have zero $f_j$ and derivatives. The diagonal derivatives are bounded by (11). For $k\ne j$ both active,
$$
 |\partial_k f_j|\le C_K\|(P U_k)_{I_j}\|,
$$
since the local height residual and $U_j$ are unchanged under the other direction. The squared sum over $j$ is bounded by $C_K\|U_k\|^2\le C_K'$ by disjointness and contraction. Bound the cross products by half the sum of squares. This proves the asserted estimate without any decay assumption on entries of $P$.

Apply Cauchy–Schwarz to $V-\mathbb E_v V$ and $T$ in the joint law. Equations (13),(14) give
$$
 \mathbb E\operatorname{Var}_{v}(V)\ \ge\
 \frac{(c_5 J)^2}{C_K J}\ \ge\ c_6 m^2 .
 \tag{15}
$$
In particular, no spatial independence of the projected quartic modes is required.

## 4. From patches to (1)

Fit $\lfloor L/(m+1)\rfloor^2$ patches into the torus, leaving at least one vacant cell row and column between them, including across the seams. Each triangle touches at most one patch. Given the exterior spins the patches are independent. Conditioning in addition on the individual patch assignments preserves this independence. Anchors can be chosen on the vacant rows. Therefore total variance bounds $\operatorname{Var}(bU)$ below by the number of patches times (6), by translation symmetry. The argument of §§2–3 holds on every convergent subsubsequence of the tight replicated variables. Thus (8),(15) yield for all sufficiently large fixed $m$
$$
 \liminf_{b\to\infty}\liminf_{L\to\infty}c_L
 \ \ge\ \frac{(5/2+c_6)m^2}{3(m+1)^2}.
$$
Let $m$ increase to obtain (1). The extra constant is existential and these estimates do not identify it with the predicted $1/12$.

Run `python -B -I -X utf8 check.py` to check the coordinate changes, all 66 labeled hexagon colorings, the three-face witness geometry and the cubic integral in exact arithmetic. See [output](check_output.txt) and [research record](log.md). These finite checks supplement the analytic estimates.
