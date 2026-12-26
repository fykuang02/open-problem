# PC-3536 · Finite reconstruction from a surface and a sharp resolution exponent

**Partial result for the nearest-neighbor dot-product model.** In a cube $W=\{1,\ldots,\ell\}^d$ with $\ell\ge3$ write $N=\ell^d$, $M=(\ell-2)^d$, $B=N-M$. There is a deterministic set $S$ of $B$ sites such that, almost surely in the couplings, the [rotation-quotiented entropy](https://openrsi.foundation/openrsi-physics/commons/p/PC-003536/) obeys
$$
 K_0(S)\ \le\ K_0(W)\ \le\ K_0(S)+M\log 2.                               \tag{1}
$$
This compares exact entropies, including infinite values. In particular **finiteness is equivalent** for the two windows. At finite resolution there is a bound requiring no entropy assumption on the surface. Record the Gram matrix of the spins in $W$ to mesh $\epsilon\in(0,1)$ by taking the floors of its off-diagonal entries divided by $\epsilon$, and denote the entropy by $H_\epsilon$. Put $r=\min(m,B)$ and
$$
 D=(r-1)B-r(r-1)/2,\qquad P=N(N-1)/2 .
$$
Then
$$
 H_\epsilon\le (mN+M)\log 3+\log(D+1)+D\log(8P/\epsilon).             \tag{2}
$$
Thus the coefficient of any logarithmic resolution divergence is at most $D=O_{m,d}(\ell^{d-1})$. For the set satisfying just the interior torque equations, the exponent $D$ in the covering count is sharp. Which of these patterns the Gaussian metastate charges is not decided. In particular even zero information dimension would not imply finite Shannon entropy.

[Read, Sec. III B 3 and discussion of complexity](https://arxiv.org/abs/2108.11849) discusses infinite information from continuous symmetry. Here all variables are already quotiented by $O(m)$. The arguments work sample by sample for **every** choice of nonzero nearest-neighbor bonds. No ground-state uniqueness or analyticity under a change of disorder is assumed.

## 1. A finite-valued propagation rule

The set $S$ consists of the first two layers in direction 1 and the lateral faces, i.e. sites with $x_1\le2$ or some $x_j\in\{1,\ell\}$ for $j\ge2$. Its complement is the translate by $e_1$ of the strict interior $U$. Write $v_x\in\mathbb R^m$ for unit spins. For $x\in U$ stationarity under one-site rotations requires
$$
 J_{x,x+e_1}v_{x+e_1}=\lambda_x v_x-h_x,\qquad
 h_x=\sum_{y\sim x,\ y\ne x+e_1} J_{xy}v_y .
$$
This includes zero local field. Fill in order of increasing $x_1$. All terms in $h_x$ are then known. The component of the next spin perpendicular to $v_x$ is
$$
 u_x=-\frac{h_x-(h_x\cdot v_x)v_x}{J_{x,x+e_1}} .
$$
If $\|u_x\|>1$ reject this branch. Otherwise
$v_{x+e_1}=u_x\pm\sqrt{1-\|u_x\|^2}\,v_x$.
Thus no continuous freedom is introduced by the update, even when the roots coincide. A countable collection of Gaussian bonds is nonzero almost surely. Two lists of spins have the same Gram matrix exactly when an orthogonal transformation takes one list to the other, by extending the isometry between their spans. Fixing any representative of the surface therefore leaves at most $2^M$ possibilities for the full Gram matrix.

The entropy of the pattern means the supremum over finite measurable partitions, so a nonatomic part gives infinite entropy. Restriction to $S$ gives the lower bound of (1). If the surface entropy is finite, the surface law is countably atomic and the ordinary conditional entropy on each fiber is at most $M\log 2$. This proves (1). As a further test, finiteness on $W$ is equivalent to finite Shannon entropy for **each scalar** $v_i\cdot v_j$ with $i,j\in S$ by finite subadditivity. Testing only bonds would require a separate rigidity theorem.

## 2. Precision without a conditioning assumption

The square roots preclude assuming a uniformly bounded inverse derivative. Instead take the compact set $\mathcal V$ of all unit spins and multipliers satisfying the displayed stationarity equations on $U$. The multipliers are bounded by the incident absolute bond sums. Let $X\subset[-1,1]^P$ be its Gram image. We need two properties.

* **Dimension.** A rank-$s$ surface pattern modulo rotations uses at most $D_s=(s-1)B-s(s-1)/2$ real parameters. Choose $s$ independent sites and put their ordered vectors in triangular position by orthogonalization. The successive unit vectors have $0,1,\ldots,s-1$ parameters, and each remaining vector has $s-1$. The propagation rule preserves the span. On every choice of signs and of steps at which a radicand vanishes, all output coordinates are restrictions of smooth functions on open chart domains. At a zero step use the value zero in place of that square root throughout the extension, and at a positive step keep the ordinary smooth square root. The formulas agree on the chosen subset. A countable cover by compact chart pieces therefore gives countably many Lipschitz images of subsets of $\mathbb R^{D_s}$. Since $D_s\le D$, every coordinate projection of $X$ to $D+1$ or more axes has Lebesgue measure zero. This last fact also follows by covering a bounded parameter patch with small cubes and summing their image volumes.
* **Uniform section bound.** The preimage in $\mathcal V$ of any coordinate section of $X$ is cut out by equations of degree at most two in $mN+M$ variables, including all the prescribed dot products. [Milnor, Theorem 2](https://www.math.uchicago.edu/~shmuel/QuantCourse%20/Milnor,%20betti%20numbers%20of%20real%20varieties.pdf) bounds its sum of Betti numbers by $2\cdot3^{mN+M-1}$. Each connected component has connected image. Hence the section has at most $C=3^{mN+M}$ components as well. If $D\ge P$ the dimension bound is vacuous and the following count can stop after $P$ cuts.

Shift each coordinate grid independently by an arbitrarily small generic amount so that no section fixing $D+1$ distinct coordinates at grid values meets $X$. Such shifts exist by the first property. Count **closed** grid boxes meeting $X$. Within a section with $j$ coordinates fixed, a box either contains a whole component in its relative interior or has an intersection on a grid face. Indeed, a component meeting the open box and avoiding its boundary is contained in the box. The first type costs at most $C$ boxes. For the second type charge the boundary face. On each remaining axis there are at most $4/\epsilon$ grid values within the data range. Every intersected face box is incident to at most two boxes at the previous step. Thus the count is at most
$$
 C\sum_{j=0}^{D}(8P/\epsilon)^j.
$$
This argument covers intersections of any codimension, including tangencies. For the original floor convention choose one representative in every occupied half-open box. There are finitely many. Sufficiently small shifts of all grid lines in the negative direction retain all their original box labels simultaneously. Generic shifts of this kind exist. Taking the logarithm proves (2).

## 3. Why stationarity alone cannot reduce this exponent

Start with all spins equal. Each update has zero perpendicular part and a strictly positive radicand, so the plus branch continues on an open neighborhood of the aligned surface by continuity, for fixed $W,J$. This neighborhood contains rank-$r$ lists. At any such point with specified independent pivots, the triangular surface coordinates can be recovered smoothly from their Gram matrix by the triangular factorization with positive pivots and linear solves. On a small closed chart ball this inverse is Lipschitz. Since the full projection includes the surface Gram entries, covering the image needs at least $c(W,J)\epsilon^{-D}$ boxes for small $\epsilon$. A distribution with bounded density on this chart ball also has $H_\epsilon\ge D\log(1/\epsilon)-O_{W,J}(1)$. This sharpness test concerns the torque variety alone. It imposes neither stability against all finite changes nor metastate selection.

Run `python -B -I -X utf8 check.py` with NumPy for the [propagation, orthogonal covariance and rank checks](check.py). [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
