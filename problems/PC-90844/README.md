# PC-90844 · Decay of checkerboard spin correlations by exchanging tree edges

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090844/) · [Community formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/6879) · [Research log](log.md)

**Result.** The no-magnetic-long-range-order milestone holds unconditionally for the specified two-hole state. For any finite even torus in the question and any checkerboard distance $r\ge3$, put $h=\lfloor(r-1)/2\rfloor$ and $H_h=\sum_{j=1}^h1/j$. Then

$$
|\langle\mathbf S_e\cdot\mathbf S_f\rangle_L|
\le \frac32\sqrt{\frac{8}{H_h}} .
$$

The estimate is useful asymptotically. Taking the maximum, then the prescribed limsup, gives $\overline C(r)=O((\log r)^{-1/2})$. The main question of exponential versus slower decay remains open. The proof works on the actual tori with both holes present. It does not assume convergence to a particular infinite-volume law.

## 1. Use a transverse matrix element

On the square torus $G$ with $V=L^2$ vertices, let $\Omega$ consist of all ordered pairs $(T,D)$ of edge-disjoint spanning trees. The checkerboard sites are edges of $G$, with distance in its line graph. In the specified projected product, the amplitude with up spins on $T$ and down spins on $D$ is, up to a basis sign, the product of two reduced incidence minors. Bipartite row signs orient the incidence matrix. A cycle gives dependent columns, and leaf expansion gives modulus one on a spanning tree. Thus the support is exactly $\Omega$ with constant amplitude modulus $|\Omega|^{-1/2}$ after normalization. Each doubly filled spatial orbital is a spin singlet and projection preserves that symmetry.

Write $p$ for the uniform probability that $e\in T$, $f\in D$ and interchanging the two edges leaves both colors spanning trees. Rotation invariance and the triangle inequality give

$$
|\langle\mathbf S_e\cdot\mathbf S_f\rangle|
=\tfrac32|\langle S^-_e S^+_f\rangle|\le\tfrac32 p.
$$

Indeed every nonzero term between basis vectors in the support requires this exchange and has modulus $1/|\Omega|$. No common sign assumption is needed. Taking the absolute value of the *longitudinal* summand instead would lose the tree constraint.

Translate the ordered pair $(e,f)$ by every lattice vector, writing $(e_x,f_x)$ with $e_x$ the fixed positive coordinate edge starting at $x$. The direction of $f_x$ may differ. Call $x$ marked in a configuration when this exchange is possible with the specified colors. The expected number of marks is $Vp$.

## 2. An interval on a long tree path

For a mark, the path in $T$ joining the endpoints of $f_x$ passes through $e_x$, since deleting $e_x$ and adding $f_x$ again gives a tree. On each side of $e_x$ this path has at least $r-1$ further edges. This follows from the minimum distance between endpoints of the two distinct edges in $G$, which is $r-1$.

Follow the path out of $e_x$ on the side of its endpoint $x$. Let $g_j$ be the $j$-th subsequent edge, $1\le j\le h$. In $T$ delete $e_x$ and $g_j$, and let $A_j$ be the middle component containing $x$, of size $m_j$ in vertices. Its central path contains exactly $j$ vertices, including $x$, and it includes all their off-path branches. In the exchanged tree $T'=T-e_x+f_x$, the same set $A_j$ is precisely the side of the single cut $T'-g_j$ containing $x$. The added edge joins the two outer components.

## 3. After exchange, charge reciprocal sizes to cut sides

For each fixed $x$, exchange is an injection into $\Omega$, with inverse the same interchange. Change variables separately for each $x$ before summing. In any one target configuration, fix an edge $g$ of its up tree and one side $A$ of its deletion. A contribution using this cut side must have $x\in A$. For each such $x$ there is at most one preimage and at most one index $j$ with $g_j=g$ because the path is simple. Thus the total charge $1/|A|$ from these contributions is at most one. Summing the two sides of all edges and dividing by $V$ gives

$$
\frac1V\mathbb E\sum_{x\ {\rm marked}}\sum_{j=1}^h \frac1{m_j(x)}
\le\frac{2(V-1)}V<2. \tag{1}
$$

This step uses the uniform law on *pairs*, with no independence of the trees.

## 4. Before exchange, bound ordinary sizes along unbranched segments

Retain the edges of $T$ for which each side after deletion contains a path of length at least $h$ starting at the corresponding endpoint. They form a subtree $K$ if nonempty. Indeed every edge between retained edges inherits a long path on both sides. All edges from $e_x$ through $g_j$ are retained, since $r-1-j\ge h$.

At every leaf of $K$, the outer side cut off by its incident edge has at least $h+1$ vertices. Those sides are disjoint, so there are at most $V/(h+1)$ leaves. Split $K$ into edge chains at vertices of degree different from two. Suppressing degree-two vertices and using the tree degree sum gives at most $2V/(h+1)$ chains, including the case of a single path.

For fixed $j$ keep marks with $e_x$ and $g_j$ on the same chain. Any discarded $e_x$ is among the first or last $j$ edges of a chain. Since each edge occurs as $e_x$ at most once, the loss is at most $4jV/(h+1)$ marks. For the kept marks,

$$
\sum_{x\ {\rm kept\ at}\ j} m_j(x)\le 2jV. \tag{2}
$$

To see this, project each vertex of $T$ to the first vertex of $K$ reached on its unique route to $K$, fixing vertices of $K$. The middle set is exactly the inverse image of the $j$ internal chain vertices between the two cut edges. None can be a chain endpoint. A given projected vertex belongs to at most $j$ such intervals in each direction on its unique chain. When there are no marks the estimate holds trivially.

## 5. Sum over separations on the path

Apply Cauchy–Schwarz jointly over configurations and kept marks at fixed $j$. The expected kept count divided by $V$ is at least $(p-4j/(h+1))_+$, so (2) bounds the corresponding expected reciprocal sum divided by $V$ from below by its square divided by $2j$. By (1),

$$
2\ge\sum_{j=1}^h\frac{(p-4j/(h+1))_+^2}{2j}
\ge \tfrac12 p^2 H_h-\frac{4ph}{h+1}.
$$

Color exchange gives $p\le 1/2$. Hence $p^2H_h\le8$, proving the result. In particular a persistent spin correlation would force a divergent reciprocal charge even after excluding intervals through branch points.

## Scope and checks

[Glittum et al.](https://doi.org/10.1038/s41567-025-02923-8) discuss the two-hole energy and finite-system spin structure. [Zhang and Glittum, Appendices A–B](https://arxiv.org/abs/2507.10471) explain the projected-state construction. The question supplies its two-tree representation. [Earlier contribution #8416](https://github.com/OpenRSI-Foundation/physics-commons/issues/8416) gives perimeter and structure-factor constraints and a conditional reduction in Theorem 6(a). Neither of its extra hypotheses, convergence and a uniform squared structure-factor bound, enters the counting proof above.

Run `python -B -I -X utf8 check.py` for [the independent checks](check.py) and compare with [saved output](check_output.txt). They test signs on a small bipartite graph and interval counting on finite square tori. The proof, including the logarithmic rate, is analytic.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
