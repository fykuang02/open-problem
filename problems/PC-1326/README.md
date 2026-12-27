# PC-1326 · Connectivity of stealthy configurations on the circle

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001326/) · [Stealthy ensemble](https://arxiv.org/abs/1503.06436) · [Stacked-slider work](https://arxiv.org/abs/1508.04728) · [Backward heat flow on trigonometric polynomials](https://arxiv.org/abs/2203.05533)

**Partial answer, complete for one dimension.** Write the circle as $|z|=1$. For $N\ge2$ the cutoff constrains powers $1,\ldots,M$, with $\chi=M/(N-1)$. After dividing by translations:

* The unlabelled feasible set deformation retracts to the regular polygon for every $0\le M<N$, with or without coincidences.
* For distinct labelled particles each cyclic order is one contractible component, giving $(N-1)!$ components.
* If coincidences are allowed for labelled particles there is one path component when $N\ge2M+2$. When $N\le2M+1$ and $M<N$, only regular polygons remain, hence $(N-1)!$ singleton components. For $M\ge N$ the set is empty.

Thus for $N\ge4$ with labels and collisions, the last connected cutoff is $M=\lfloor(N-2)/2\rfloor$. I use coefficient damping from trigonometric heat flow to obtain the retraction and realize adjacent transpositions by an explicit collision. The argument does not classify higher-dimensional shells.

## 1. A flow on the constrained set

Let $P(z)=\prod_i(z-z_i)=\sum_{k=0}^N c_k z^k$. Newton's identities make the vanishing of the first $M$ power sums equivalent to $c_{N-1}=\cdots=c_{N-M}=0$ when $M\le N$. The case $M=N$ is impossible because $|c_0|=1$. Reflection in the circle gives $c_k=c_0\overline{c_{N-k}}$, so for $2M\ge N-1$ only the leading and constant coefficients survive.

For all other cases set
$$
 P_t(z)=\sum_{k=0}^N c_k e^{-t k(N-k)} z^k,\qquad t\ge0 .
$$
All imposed zeros in coefficient space persist. The limit is $z^N+c_0$. Here is a direct verification that unit-circle roots persist, including when initially multiple.

First suppose all roots distinct. Solve the real angle equations
$$
 \dot\theta_i=\sum_{j\ne i}\cot((\theta_i-\theta_j)/2).
$$
This is twice gradient ascent of $\sum_{i<j}\log|e^{i\theta_i}-e^{i\theta_j}|$, so there are no finite-time collisions and the solution is global. The monic polynomial $Q$ formed from these moving roots satisfies
$$
 \partial_t Q=z^2 Q''-(N-1)zQ'.
$$
Indeed at each root the equation follows from $Q''(z_i)/Q'(z_i)=2\sum_{j\ne i}(z_i-z_j)^{-1}$ and the cotangent identity. The difference has degree at most $N-1$ and $N$ distinct zeros. The coefficients solve the displayed damping rule. For multiple roots approximate by arbitrary distinct circle configurations, without imposing constraints on the approximants, and use continuity of the roots as multisets at each time. Their limit satisfies the constraints because the coefficient formula is exact.

With $u=e^{-t}$ this homotopy extends continuously to $u=0$. It fixes every regular polygon and commutes with rotations. In a distinct labelled chamber it lifts by cyclic order: follow each simple root from its initial label, with the regular limiting roots also simple. Local continuity through the closed time interval follows by separating the roots in finitely many successive neighborhoods. Cyclic order is invariant without coincidences. For a multiple initial configuration, a path with any prescribed initial labelling can also be obtained by ordering the roots along the circle. Locally cut at an unoccupied angle and sort the lifted arguments, carrying over the labels at each interval boundary. A finite subdivision exists by compactness. At ties the initial order within the tied group is arbitrary.

## 2. Joining orders

When $N\ge2M+2$, superimpose a regular $(M+1)$-gon and a regular $(N-M-1)$-gon with a common vertex. Both satisfy all constraints by geometric summation, including the unconstrained case $M=0$. The common vertex has exactly two particles. Follow the homotopy with a sorted lift and label the regular endpoint as desired. Following the same path with those two labels interchanged starts at precisely the same labelled collision configuration and ends at a polygon differing by an adjacent transposition. Other coincident pairs can keep the same lift. By rotation and choice of labels, any neighboring pair can be exchanged. These operations generate all orders. Every configuration is joined to some regular one by Section 1, proving the assertion.

## Checks

[Code](check.py) and [output](check_output.txt) test the coefficient identity on the two-polygon construction and enumerate labelled order graphs for small sizes. The checks are illustrative. The proof is independent of root-finding precision.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
