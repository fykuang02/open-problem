# PC-13623 · Uniform nonordering-mode bound at large activity

This note gives a pointwise high-activity result on even tori of side at least four. The proof uses site reflections and a two-copy exchange on finite disagreement components. The activity condition is very expensive in dimension. It does not approach the small-activity, high-dimensional regime motivating [Biskup, Problem 8.3](https://arxiv.org/pdf/math-ph/0610025). For the very different question of critical-activity estimates see also [On the critical fugacity of the hard-core model on regular bipartite graphs](https://arxiv.org/abs/2603.27144).

## Result

Use the hard-core law of the question on $(\mathbb Z/L)^d$, $L\ge4$ even, $d\ge2$, $V=L^d$, at activity $\lambda\ge1$. Set $\rho=\mathbb E n_0$, $Q=(\pi,\ldots,\pi)$, $c(k)=d^{-1}\sum_j\cos k_j$, and
$$
 p=2^{2^{d-1}}\lambda^{-1/2},\quad
 t=2(6d)^2 p^{1/d},\quad
 A=d\sum_{m\ge1}(2m+3)^{2d}t^m,\qquad
 B=d\sum_{m\ge1}(32m)^{2d}t^m .
$$
If $t\le2^{-40d^2}$, let $\epsilon=(A+4B)/(1-B)+4B$. Then for **each** allowed $k\ne Q$,
$$
 S(k)=\frac1V\mathbb E\left|\sum_x e^{ik\cdot x}(n_x-\rho)\right|^2
 \le\epsilon\le\frac{2\epsilon}{1+c(k)}. \tag{1}
$$
The bound includes the centered density fluctuation at $k=0$. For fixed $d$ the prefactor vanishes at least as fast as $O_d(\lambda^{-1/(2d)})$. Consequently
$$
 \frac{S(Q)}V\ge\rho(1-\rho)-\epsilon
 \ge\frac{1-p^2}{4}-\epsilon .
$$
Indeed $\sum_k S(k)=V\rho(1-\rho)$ and $1-2\rho\le p$ by the single-edge estimate below. Here $A\le B\le d\sum_{m\ge1}(2^{12d}t)^m<10^{-4}$ since $32m\le64^m$. This proves staggered order in the squared volume-average sense. The first inequality in (1) is the substantive one. Its random-walk form costs just a factor of two in the numerator.

## 1. A probability estimate for specified vacant edges

Call an edge vacant if both ends are vacant and denote their collection by $H$. For any specified set $E$ of $e>0$ edges **parallel to the same coordinate axis**,
$$
 P(E):=\mathbb P(E\subset H)\le p^e . \tag{2}
$$

Here are details of the reflection argument, including even lengths which are not powers of two. Maximize $P(E)^{1/e}$ over nonempty sets in that direction. Bisect at two opposite parallel site planes. Conditional on spins in the planes, the two open halves are independent and reflection identifies their conditional laws. Applying Cauchy-Schwarz to the conditional probabilities of the two half-events gives
$$
 P(E)^2\le P(E_+)P(E_-).
$$
Each new set retains the edges of one closed half and their reflections. Edges within the planes are present in both halves and are counted once in each new set, so $|E_+|+|E_-|=2e$. The empty set has probability one. Both nonempty results from a maximizer are therefore maximizers.

Starting from an edge of a maximizer, extend a consecutive run in its longitudinal direction by reflecting at its last vertex, retaining the run. This doubles the run as long as it has length at most $L/2$. Once a half-circle is covered reflect that half. In a transverse direction start with one filled slice and propagate every other slice. A list at $0,2,\ldots,2r-2$ doubles by reflecting at $2r-1$ whenever $2r-1\le L/2$. If $2r-1>L/2$, the list already covers the even positions of $[0,L/2]$, so reflect that half. In each step only containment of the indicated product of runs is needed. Existing other edges do not interfere. Applying this in each transverse direction produces a maximizer with $e\ge V/2^{d-1}$.

There are exactly $V-2\sum_x n_x$ vacant edges in the chosen direction. Thus $P(E)\le2^V\lambda^{-e/2}$ by comparison with one perfect checkerboard. Taking the root at the large maximizer proves (2).

For an arbitrary edge set, use its largest parallel subset. For two independent samples let $U=H\cup H'$. Summing over the allocation of each edge to a sample gives
$$
 \mathbb P(E\subset U)\le (2p^{1/d})^{|E|}. \tag{3}
$$

## 2. A phase on the event of small components

Declare edges adjacent when they lie on a common elementary plaquette. The degree is at most $6d$. Through a given edge there are at most $(6d)^{2m}$ connected sets of size $m$, by walking a doubled spanning tree. Let $G$ be the event that all components of $H$ have size $<L/32$. Let $F$ be the same event for $U$. By extracting a connected subset of size $r=\lceil L/32\rceil$ and using (3),
$$
 F\subset G\cap G',\qquad V\mathbb P(F^c)\le dV^2t^r\le B . \tag{4}
$$

Use arithmetic modulo two. The bit $s_x=n_x+\sum_j x_j$ has edge gradient $1_H$: alternation gives zero gradient and a vacant edge gives one. On $G$, the indicator of each component is itself a gradient. Indeed the plaquette sums are zero because all edges of $H$ on a plaquette belong to one component. A component of size $m$ has all its endpoints in a coordinate box of radius $m+1$ about any one endpoint, using torus distances. Thus it misses a representative of each coordinate winding loop, so all its periods vanish. One can integrate along paths since elementary squares and winding loops generate cycles.

Choose the primitive equal to zero off this box. The complement is connected in $d\ge2$, and the choice is independent of the anchoring endpoint because two possible exteriors overlap. Subtracting the sum of these primitives from $s$ defines a constant bit $a$. Odd translations toggle $a$, while even translations preserve it. In particular each phase has conditional probability $1/2$ on $G$. For the short lengths with threshold at most one there are no components on $G$ and the same definition works.

On $F$ we can group the primitives by components of the larger set $U$, doing so for each sample. The resulting primitives still vanish off the corresponding larger boxes. For clarity, their gradients are supported there and we can compare at a site far from the entire component, outside all individual boxes. Such a site exists since the individual boxes are contained in radius $2m+2$ of the anchor and $m<L/32$.

## 3. Exchange cancels the cross terms

Work on $F\cap\{a=a'\}$. Put $D=\{x:n_x\ne n'_x\}$. Its indicator equals the sum modulo two of the paired primitives grouped as above. On each nearest-neighbor component $C$ of $D$, every such primitive is constant. Indeed an internal edge of $D$ must alternate in both samples by the exclusion constraint, so it is absent from $U$. At least one paired primitive is one on $C$. Charge $C$ to that component of $U$. In particular
$$
 \sum_C |C|^2\le\sum_{T\text{ component of }U}(2|T|+3)^{2d}. \tag{5}
$$
For a fixed box the charged components are disjoint subsets, and the sum of their squared sizes is at most its squared volume.

Interchange the two samples on one such $C$. This is an involution preserving weights. On an edge leaving $C$ the common outside value is zero and exactly one sample has a vacant edge. Thus $D,U$ and $F$ stay unchanged. The individual phase bits are also unchanged. Only the grouped primitives for components touching the edge boundary of $C$ can change, and each vanishes outside its own box. With $M$ the largest component size of $U$, all these boxes and $C$ lie within radius $3M+4$ of the anchor of the charged box. Indeed the boundary meets $C$ and each box has diameter at most $2M+2$ in sup distance. For $M\ge1$ this radius is less than $L/2$ by the cutoff. Evaluate both phase bits outside the indicated neighborhood. If $U$ is empty there is no $C$ on the equal-phase event.

For $Y=\sum_x e^{ik\cdot x}n_x$, the exchange changes the sign of the contribution of $C$ to $Y-Y'$ while leaving all others unchanged. Its mixed terms therefore integrate to zero, by indexing components for example by their least site. From (3), (5) and the connected-set count,
$$
 \mathbb E[|Y-Y'|^2\,1_{F,\ a=a'}]\le VA. \tag{6}
$$

## 4. Removing the conditioning

Write $g=\mathbb P(G)$. At $k\ne Q$, the two conditional means given $G,a$ coincide. For $k\ne0,Q$ both vanish by the even translations, and for $k=0$ an odd translation preserves $Y$. The conditional variances coincide as well, because translations multiply $Y$ by a phase. For complex random variables variance denotes mean squared modulus after centering. Using independent copies,
$$
 g^2\operatorname{Var}(Y\mid G)
 =\mathbb E[|Y-Y'|^2\,1_{G,G',\ a=a'}]
 \le V(A+4B)
$$
by (4), (6) and $|Y|\le V$. Centering at $\mathbb E(Y\mid G)$ in the original law now costs at most $4V^2\mathbb P(G^c)$ on its complement. Divide by $V$ and use $g\ge1-B$ to obtain (1).

The argument uses a count of connected vacant-edge sets. It provides no Gaussian domination principle at moderate activity and makes no claim about a threshold decreasing with $d$.

## Reproduction

Run `python -B -I -X utf8 check.py` using the standard library. The exact enumeration checks the reflection maximum on a small torus. A second construction tests localized phases and exchanges for separated holes on a larger torus. Neither is used as evidence for a bound beyond its proved range. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
