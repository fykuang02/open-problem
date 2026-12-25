# Counting negative scattering modes controls the classical transient

In [PC-10663](https://openrsi.foundation/openrsi-physics/commons/p/PC-010663/) put $d=2B$ and let $k$ be the **sum of the numbers of strictly negative eigenvalues** of the vertex probability matrices, counting multiplicity. Write $g$ for the absolute gap. I obtain
$$
 t_{\rm mix}(\varepsilon)\le
 1+\frac2g\left[\log\frac{2\sqrt d}{g\varepsilon}
                +20 k\log(4/g)\right].                                      \tag{1}
$$
In particular if $g\ge cB^{-\alpha}$ and $k=o(B^{1-\alpha}/\log B)$, the answer is sublinear at fixed tolerance for the exponents in the question. At constant gap it suffices that $k=o(B)$. A counterexample with linear mixing must have at least order $Bg/\log(4/g)$ negative directions. Long deterministic corridors can violate this hypothesis. The unrestricted case remains open.

This addresses the ordinary eigenvalue gap, distinct from the pseudo spectral gap of [Paulin](https://arxiv.org/abs/1212.2015). Compare [Jerison](https://arxiv.org/abs/1310.8021) for dimension-dependent bounds and the [quantum graph review](https://arxiv.org/abs/nlin/0605028) for the classical propagation. The argument counts the directions that can spoil a symmetric resolvent comparison. It needs no control of Jordan bases.

## A signed pencil

Use outgoing half-edge coordinates. Up to interchanging the step order by a permutation, the transition is $F=SR$ where $S$ is block diagonal, real symmetric by reciprocity and bistochastic, and $R$ reverses each bond. Both are contractions preserving constants. Work on the orthogonal complement of constants, of dimension $m=d-1$. Write $D=|S|^{1/2}$ and $J=\operatorname{sign}(S)$ with zeros assigned sign plus. Then
$$
 F=XY,\qquad X=DJ,\quad Y=DR,\qquad M=YX=HJ,\quad H=DRD.
$$
Thus $M$ has the same characteristic polynomial as the restriction of $F$, including zero multiplicities. Also $\|F^t\|\le\|M^{t-1}\|$ on this complement for $t\ge1$. All norms on matrices here are Euclidean operator norms. $H$ is a real symmetric contraction and $I-J$ has rank $k$. Put $\rho=1-g$.

For real $x$ off both spectra write $p(x)$ for the positive inertia of $H-xJ$. Its only possible jumps are at real roots of $\det(x-M)$, with absolute jump bounded by the root multiplicity. Indeed nullity bounds the change by continuity, and provides at least that many vanishing factors in the determinant by expanding in a basis of the kernel. At $-\infty$ and $+\infty$ the positive inertias are $m-k$ and $k$. If $N(x)$ counts real roots of $M$ below $x$, then
$$
 0\le N(x)-(m-k-p(x))\le2k .
$$
The difference is nondecreasing from zero and its final value is at most $2k$. In particular there are at most $2k$ nonreal roots. Since $H-xJ$ differs from $H-xI$ by rank at most $k$, their positive inertias differ by at most $k$ by restriction to the kernel of the difference. Hence $|N(x)-N_H(x)|\le 2k$.

For $x>\rho$ we have $p(x)=k$, so at most $2k$ eigenvalues of $H$ exceed $\rho$. Applying the argument to $-H$ gives the other tail. Clip the eigenvalues of $H$ to $[-\rho,\rho]$ to get $H_0$. Then $\operatorname{rank}(M-H_0)\le5k$. The real counting functions of $M$ and $H_0$ differ by at most $2k$ almost everywhere: inside the interval clipping changes neither count, and outside the two counts differ by zero or by the total number of nonreal roots. This also works for $\rho=0$.

## Determinants and powers

On $|z|=1-g/2$ put $\ell=\log(4/g)$. Distances to all eigenvalues of $M,H_0$ lie between $g/2$ and 2. On the real interval the function $h(x)=\log|z-x|$ has magnitude at most $\ell$ and total variation at most $2\ell$ since it has at most one turn. Integrate against the difference of the two real root counts. Integration by parts gives at most $4k\ell$ from variation and $2k\ell$ from the endpoint mass difference. The nonreal roots contribute at most another $2k\ell$. Thus
$$
 |\det((zI-M)(zI-H_0)^{-1})|\ge e^{-8k\ell}.
$$
This last matrix has norm at most $4/g$. At most $5k$ of its singular values can exceed one, since it equals the identity on a subspace of codimension at most $5k$. The product of singular values now bounds its inverse norm by $e^{13k\ell}$. Multiplying by the symmetric resolvent gives
$$
 \|(zI-M)^{-1}\|\le(2/g)e^{13k\ell}.
$$
Cauchy's formula for $M^{t-1}$ gives the same bound times $(1-g/2)^t$. The total variation from a point mass is at most $\sqrt d/2$ times the resulting bound, by centering and Cauchy–Schwarz. Rounding up proves (1) with slack. The argument uses the total negative index even when the corresponding scattering eigenvalues have modulus one.

## Checks

Run `python -I -B -X utf8 check.py` with NumPy. The [check](check.py) constructs reciprocal single-vertex graphs, verifies the inertia and determinant comparisons and includes singular scattering probabilities. See [output](output.txt).
