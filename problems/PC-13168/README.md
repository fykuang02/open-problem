# PC-13168 · A low-temperature bound on the sharp simplex constant and a restricted lower bound

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013168/) · [Cerf and Pisztora, Potts partitions](https://www.numdam.org/article/AIHPB_2001__37_6_643_0.pdf)

For fixed integer $q\ge3$, let $\kappa_*(\beta)$ be the largest admissible constant, allowing zero. For all sufficiently large $\beta$ I obtain
$$
0\le\kappa_*(\beta)\le C_q e^{-c_q\beta}. \tag{1}
$$
In contrast, normalize the three face vectors $x_i=|F_i|\nu_i$ by a common factor so $\sum_i\|x_i\|_1=1$. Put $X=\sum_i x_i$, $D=\sum_i|x_i|-|X|$ with Euclidean lengths, and $a=\min_j |X_j|/\|X\|_1$. I show
$$
\sum_i\tau(x_i)-\tau(X)\ge c a D-2r_\beta
\quad (a\ge e^{-\beta/4}), \tag{2}
$$
where $r_\beta=o(1)$ is the uniform remainder described below. Thus the sharp inequality holds with constant $ca/2$ whenever additionally $caD\ge4r_\beta$. This includes all families with $a,D$ bounded below, even with input normals on different octant boundaries. No claim of a positive unrestricted constant at fixed temperature is made.

## 1. The diagonal direction of a coordinate plane

Here $p=1-e^{-\beta}$. [Cerf and Kenyon, Theorem 1.1](https://www.imo.universite-paris-saclay.fr/~raphael.cerf/papers/k.pdf) already gives $\tau(1,1,0)=2\beta+o(1)$. We need an exponential error. We adapt the plaquette parity and merger arguments of my [PC-13169 calculation](https://github.com/fykuang02/open-problem/tree/abc087097d8a4e1eda68c788d583029a6dbc1806/problems/PC-13169) by encoding whole runs of edges. The earlier estimate charges two directions of edges, which gives an order-one error here. I include the needed details independently.

Use the cylinder event $W$ of [Cerf and Pisztora, Sec. 4, Proposition 4.1](https://sites.math.northwestern.edu/~auffing/papers/CerfPistora.pdf#page=32) with $\nu=(1,1,0)/\sqrt 2$, a square of side $n$ along $(1,-1,0)/\sqrt 2$ and $e_3$, and slab half-width $l=\sqrt n$. It computes $\tau(\nu)$ from closed cuts inside this slab. Remove a witnessing set of closed edges. The lower and upper tails are separated. Indeed beyond the slab each tail sufficiently far out lies in a single component on its side. At fixed third coordinate one can move level by level in $x_1+x_2$ while bringing $x_1-x_2$ toward zero, then use the central zigzag with $x_1-x_2$ equal to zero or one. The third-coordinate steps connect these paths. Any unbounded component must reach a tail.

Give points of the lower component sign minus, all other cylinder points sign plus. Off the cylinder assign signs by the ordinary half-space. The lattice edges with different endpoint signs agree with the ordinary plane cut off a finite region, obey even parity around every plaquette and are closed whenever both ends are in the cylinder. Connect these edges if they share a plaquette and discard all finite components. Even parity survives. Each finite component has even intersection size with every complete coordinate line, since summing plaquette parity on a long rectangle compares neighboring parallel lines beyond the ends of the support, and a distant line misses the component. Hence the remaining edges still intersect each line along $e_1$ or $e_2$ oddly. On a fixed such line only finitely many edges were involved.

Let $S$ be the retained edges inside the cylinder, $M=|S|$, and $b$ the number along $e_3$. The first two directions must contribute
$$
M-b\ge \sqrt 2\,n^2-o(n^2). \tag{3}
$$
Indeed for each of these directions project the base inset by $10(l+1)$ onto the coordinate plane normal to that direction. Each lattice point therein supplies a line whose possible cut edges are inside the cylinder. The projected area is $n^2/\sqrt2-o(n^2)$ and the boundary strip error is $O(n)$. All retained edges outside $S$ sharing a plaquette with it are in a fixed fringe of size $B=O(n(l+1))=o(n^2)$ near the sides within height $l+5$. Every component of $S$ touches this fringe in plaquette adjacency since it came from an infinite component.

### Run count and encoding

For each edge along $e_1$ or $e_2$ consider its successive translates by $e_3$. Group the members of $S$ on each such line of translates into maximal consecutive runs. The number of runs is $O(b+B)$. At a terminal edge the next translate is absent from $S$, so the intervening plaquette contains either a third-direction edge of $S$ or a retained fringe edge, by parity. Each such witness is used only boundedly often.

For fixed $M,b$ the number of possible $S$ is at most
$$
\exp\{C(1+u)(b+B)+Ce^{-u} M\},\qquad u\ge1. \tag{4}
$$
Record which of the $O(B)$ possible interior roots adjacent to the fringe are in $S$. On encountering any previously undiscovered member mark its entire run immediately, recording the two lengths from the seed to the ends as unary strings (a third-direction edge is a singleton). Queue all newly marked edges for deterministic exploration of their at most twelve plaquette neighbors. In each slot record a one if a new member is encountered, zero otherwise. The number of ones is $O(b+B)$ since each discovery marks a new run or singleton. The two length strings per run have total length $O(M)$ with $O(b+B)$ terminators. Both records can be padded separately with zeros to length $CM$, using a one as terminator, and decoded in exploration order. Every edge is reached from a root. Weighting each one by $e^{-u}$ and summing over all binary words proves (4), including the root bits.

### FK weight

For fixed $S$,
$$
\Phi(S\text{ closed})\le
\exp\{-\beta M+C_q(b+B)+C_q e^{-\beta}M\}. \tag{5}
$$
In finite volume condition on the other bonds, with any wiring. If opening $S$ merges $r$ components in the sense of decreasing component count by $r$, the conditional all-closed probability is at most $e^{-\beta M}q^r$. This follows by dividing the conditional partition sum by the all-closed component factor, after which the Bernoulli expectation of the component factor ratio is at least $q^{-r}$.

Open the third-direction edges first and then each run in order from an end. Each initial run edge may cost one merger. At subsequent edges the two vertical connectors to the previous edge already join the corresponding endpoints if open, so a merger requires a closed connector outside $S$. The deterministic list of exterior connectors has length at most $2M$ and bounded multiplicity. Every exterior edge has conditional closure probability at most $qe^{-\beta}$, also given only part of the other edges. Iteration gives an expectation bound $(1+C_q e^{-\beta})^{2M}$ for the random part of $q^r$, proving (5) and allowing passage to infinite volume.

Multiply (4) and (5) and take $u=c_0\beta$ with $c_0$ sufficiently small. The net coefficient of $b$ after splitting $M=(M-b)+b$ is negative. Apply (3) and sum over polynomially many count pairs. Taking the area limit yields
$$
\tau(1,1,0)\ge 2\beta-C_q e^{-c_q\beta}.
$$
Meanwhile $\tau(e_i)\le\beta$ by a horizontal cut since each edge conditionally closes with probability at least $e^{-\beta}$. Use the three vectors $e_1,e_2,t e_3$ in the simplex inequality (realized by a right tetrahedron up to reflection and common scale). Send $t\downarrow0$. The Euclidean deficit tends to $2-\sqrt2$, proving (1).

## 2. Mixed signs and the entropy correction

Let $L(t)=-\int_0^t\log(2\sin s)\,ds$ and on the probability triangle define $f(u)=\pi^{-1}\sum_{j=1}^3 L(\pi u_j)$. Extend homogeneously to the positive cone by $H(y)=\|y\|_1 f(y/\|y\|_1)$. Write $y^+$ here for the vector of coordinatewise absolute values. By the cited Cerf–Kenyon theorem for the three-dimensional FK model,
$$
r_\beta=\sup_{\|y\|_1=1}\big|\tau(y)-\beta+H(y^+)\big|\longrightarrow0.
$$

Reflect axes so $X$ is positive and put $u=X/\|X\|_1$. The following tangent estimate is uniform up to arbitrarily small $a=\min u_j>0$,
$$
\nabla H(u)\cdot v-H(v)\ge c a |v-u|^2
\quad (v_j\ge0,\ \sum v_j=1). \tag{6}
$$
In coordinates $u_1,u_2$, put $c_j=\cot(\pi u_j)$. The matrix of $-D^2 f/\pi$ has diagonal $c_1+c_3,c_2+c_3$ and off-diagonal $c_3$. Its diagonal entries are positive by the sine addition rule and its determinant is one since the angles sum to $\pi$. Thus $f$ is concave. On the first half of the segment to $v$ each coordinate is at least $a/2$, so the trace is at most $C/a$ and the smallest eigenvalue at least $ca$. Integrate Taylor's remainder on this half, use concavity on the rest, and pass to boundary endpoints by continuity. This proves (6) using equivalence of the two-coordinate and induced three-coordinate lengths.

Also $(\nabla H(u))_j=f(u)+f_j'(u)-\sum_k u_k f_k'(u)$ where $f_j'=-\log(2\sin(\pi u_j))$ in ambient coordinates. Since $f$ is bounded, $f_k'\ge-\log 2$ and $\sin(\pi u_j)\ge2a$, each gradient component is at most $C+\log(1/a)\le\beta/2$ for the stated range and large $\beta$.

For any signed $y$ of unit $\ell^1$ length let $v=y^+$ and $\theta=\sum_{y_j<0}|y_j|$. Put $b_*=\beta{\bf1}-\nabla H(u)$. Then
$$
\beta-H(v)-b_*\cdot y
=\nabla H(u)\cdot v-H(v)+2\sum_{y_j<0} (b_*)_j|y_j|
\ge c a |v-u|^2+\beta\theta \ge c' a |y-u|^2.
$$
The last step uses $|y-v|\le2\theta$. On the other hand $|y|-u\cdot y/|u|\le C|y-u|^2$ by squaring the distance of the normalized directions and using $|y|,|u|\ge1/\sqrt3$. Weight this bound by the original $\ell^1$ lengths with $y=x_i/\|x_i\|_1$ and sum. The supporting linear term agrees with the leading expansion at $X$ by homogeneity. The total expansion error is bounded by $r_\beta(1+\|X\|_1)$, proving (2). The argument never differentiates the unknown remainder. Small deficits and nearly coordinate-plane resultants remain uncontrolled by this lower bound.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` to test the run charging rule and the curvature identity.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
