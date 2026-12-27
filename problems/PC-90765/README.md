# PC-90765 · A converging upper bound for the close-packing entropy

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090765/) · [Proposal #5811](https://github.com/OpenRSI-Foundation/physics-commons/issues/5811) · [Log](log.md) · [Checks](check.py) · [Output](check_output.txt)

## Result and notation

For each ideal crystal in the question the entropy densities of frozen cubes and commensurate periodic cubes with fixed center of mass have the same limit. Both errors are $O((\log n)/n)$ in side length. I give a two-sided interval requiring just one frozen volume per lattice. This addresses the boundary question in part (b) and supplies a convergent upper bound missing in the proposal. It does **not** determine which crystal wins, prove series convergence or optimize the axial ratio. The interval is too wide at practical sizes to distinguish the simulated splitting.

Use exactly the contact vectors, index cubes, isotropic gap one and frozen exterior of the question. For physical context compare the frozen volumes in [Koch, Radin and Sadun, §II](https://arxiv.org/pdf/cond-mat/0506066), the periodic systems of [Mau and Huse](https://arxiv.org/pdf/cond-mat/9810287) and [the entropy calculation of Elser](https://arxiv.org/abs/1403.1784). The argument uses none of the numerical estimates.

Let $V(m)$ be the frozen volume of $Q_m=\{0,\ldots,m-1\}^3$, $s(m)=m^{-3}\log V(m)$ and $C$ its limiting entropy density. We use the existence and finite bounds in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5811). Briefly, summing the contact slacks gives the number of incident edges by local force balance. The three backward coordinate slacks at each site give a triangular change of variables with absolute Jacobian $2^{-m^3/2}$ into a simplex of total slack at most $12m^3$. Independent radius-$1/2$ balls give the lower bound. For existence pack translates of $Q_m$ on a grid of spacing $m+g$ divisible by six with $1\le g\le6$, inside a much larger frozen cube. Contract each copy by $1-1/m$ and allow remaining sites independent balls of radius $1/(2m)$. Each contact constraint survives by the slack left on the boundary. This gives $\liminf_k s(k)\ge s(m)-O(\log(m)/m)$, proving existence.

Let $n\ge6$ be divisible by the layer period (three for fcc and two for hcp). Use periodic shifts of $n$ in each index and the infinite-lattice contact vectors across the seams. Put $N=n^3$. Fix one displacement to zero and measure Lebesgue volume in all the others, writing $W(n)$ for this volume and $a(n)=N^{-1}\log W(n)$. Changing the anchor has determinant of absolute value one. Subtracting the mean to pass to the center-of-mass hyperplane multiplies this volume by $N^{-3/2}$. Indeed in each Cartesian coordinate the Gram matrix on the $N-1$ input coordinates is $I-\mathbf1\mathbf1^T/N$, of determinant $1/N$.

Set
$$
 \begin{aligned}
 r_n&=(1-1/n)^3,\qquad R(n)=4096n^5,\\
 v(n)&=-3r_n\log(1-1/n)+(1-r_n)\log(6n^3/\pi),\\
 u(n,t)&=3(1-r_n)\log(2R(t)),\\
 F_n&=r_n s(n-1).
 \end{aligned}
$$
Then
$$
 F_n-v(n)\ \le\ C\ \le\
 F_n+u(n,n)+\frac{2}{n}
 \left[6+3\log(6n^3/\pi)+9\log(8192(2n)^5)+54\log 2\right].        \tag{1}
$$
Comparison at successive common multiples of six will eventually certify either strict ordering if the two limits differ, given sufficiently accurate finite volumes. These volumes are computable, for example by exact polytope triangulation over real algebraic numbers. No claim about feasible running time is intended.

## 1. A polynomial displacement bound on the torus

The total of all $6N$ nonnegative slacks is $6N$ by local force balance. Thus the absolute value of every relative displacement projected on its unit contact direction is at most $M=6N$. A bound exponential in $n$ on individual displacements would spoil (1).

Use the planar unit vectors $a_1,a_2$ of the question and their difference $a_2-a_1$. In a fixed layer put $x_{ij}=u_{ij}\cdot a_1$, $y_{ij}=u_{ij}\cdot a_2$. The first is within $nM$ of its row average $X_j$ and the second within $nM$ of its column average $Y_i$. Also $y-x$ is within $nM$ of its average along $i+j$ constant modulo $n$. On each such diagonal the average of $Y_i-X_j$ is the layer average of $y-x$. It follows that
$$
 |Y_i-X_j-(\bar y-\bar x)|\le5nM.
$$
Average over either index. Each of $x,y$ is within $6nM$ of its layer mean, so the horizontal vector is within $12nM$ of its layer mean (the two directions make an angle of $60$ degrees).

The three upward vectors have form $(d_\nu,h)$ with $h=\sqrt{2/3}$, $\sum_\nu d_\nu=0$, $\sum_\nu d_\nu d_\nu^T=I_2/2$. Each matches two layers bijectively. Averaging each projected contact bound gives $|d_\nu\cdot w+h z|\le M$ for the difference $(w,z)$ of the layer means. Thus $|hz|\le M$ and $|w|\le\sqrt{24}M$. Across an individual upward edge the horizontal difference is consequently at most $24nM+5M$ and the vertical difference at most $(M+24nM+5M)/h$. Its total length is below $70nM$. Any two horizontally adjacent sites share an upward neighbor (the three differences of the upper offsets, with signs, are the six planar unit directions). So any horizontal edge costs at most $140nM$ in displacement. At most $3n$ coordinate steps join any two indices, since the same-index vertical step is also a contact. In the anchored coordinates $\max |u_p|\le420n^2 M<R(n)$.

## 2. A centered section estimate

In center-of-mass coordinates the mean displacement at **each site** of the uniform measure is zero. A $120$-degree rotation about the vertical line through that site preserves the entire crystal and the period lattice, and kills the horizontal mean. For hcp, reflection through that site's layer reverses the vertical component. For fcc, central inversion about the site does so, since fcc is a Bravais lattice. These symmetries act on both sites and displacement vectors. They preserve hyperplane volume. Anchoring subtracts the displacement of one site from all the others by a linear map of constant Jacobian, so the anchored uniform measure is centered too.

For any set of $d$ scalar coordinates of the anchored displacements let $f(y)$ be the volume of the section with those coordinates fixed to $y$. The full polytope has interior and is bounded by §1. The function $f$ is log-concave by Brunn–Minkowski applied to the parallel sections. The marginal density is $p=f/W$ and has barycenter zero. Jensen and the entropy bound on the containing box give
$$
 \log p(0)\ \ge\ \int p\log p\ \ge\ -d\log(2R(n)).
$$
The second inequality follows by integrating $x\log x$ against the uniform probability on the box. In particular
$$
               W(n)\le (2R(n))^d f(0).                             \tag{2}
$$
The section need not be a maximizer. The symmetry concerns the expectation of the cut coordinates, not a reflection of all displacements at fixed sites.

## 3. Cutting and doubling

On a torus of side $t=n$ or $2n$, pin to zero the sites having at least one index equal to $n-1$ modulo $n$. Place the anchor at one of those sites. The remaining sites form $(t/n)^3$ copies of $Q_{n-1}$ with origins at multiples of $n$. No contact bypasses a cut. Indeed the six in-plane offsets change each index by at most one, and the three upward offsets at each layer have the same property by the displayed shifts in the question. All pieces are translates by crystal periods. The exact section volume is thus $V(n-1)^{(t/n)^3}$. With $d=3[(1-r_n)t^3-1]$, (2) yields
$$
                   a(t)\le F_n+u(n,t).                             \tag{3}
$$

For the other direction take one frozen $Q_{n-1}$ in the side-$n$ torus, scale its displacements by $1-1/n$ and let every cut site except the anchor move independently within a radius-$1/(2n)$ ball. Edges to the cut retain at least $1/(2n)$ slack. Cut-to-cut contacts also hold. The same construction repeats in a large frozen cube with a negligible leftover strip, by using every cell of side $n$ and allowing the leftover sites the same small balls. Since each ball has volume $\pi/(6n^3)<1$ we can charge the anchor for one too. This proves
$$
                  a(n),\ C\ \ge F_n-v(n).                          \tag{4}
$$
By (3) and (4), $a(n)\to C$ along the allowed periods. To turn (3) into a converging upper bound on $C$ itself, subtract (4) from (3) at $t=2n$:
$$
 a(2n)-a(n)\le v(n)+u(n,2n)
 \le \frac{6+3\log(6n^3/\pi)+9\log(8192(2n)^5)}{n}.
$$
Here $1-r_n\le3/n$ and $-\log(1-1/n)\le2/n$. Under doubling the numerator on the right increases by $54\log 2$. Sum along $n,2n,\ldots$ and use $\sum_{j\ge0}2^{-j}=\sum_{j\ge0} j2^{-j}=2$. This gives (1). Cutting a single arbitrarily large torus at fixed mesh would instead introduce an unbounded logarithmic cost.

Equations (1), (3) and (4) give the error rate for $s(n-1)$ and the periodic density, including the center-of-mass correction. To cover an arbitrary frozen $m$, choose the closest admissible sizes of the form $n-1$ above and below $m$. If $k\le l$ are large with $l-k\le3$, the same small-ball extension from a contracted $Q_k$ inside $Q_l$ gives
$$
 l^3 s(l)\ge k^3s(k)+3k^3\log(1-1/l)+(l^3-k^3)\log(\pi/(6l^3)).
$$
Use this inequality on both sides of $m$ and the uniform bounds on $s$ to get the asserted rate for every frozen cube.

## Reproduction

Run `python -B -I -X utf8 check.py` here with Python 3. Exact arithmetic checks the contact geometry, symmetries and separation of the cut pieces. The script also evaluates the interval widths. This is an author check. No finite crystal entropy is estimated from sampling and no official checking program is supplied.
