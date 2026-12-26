# PC-13164 · A single rational rotation test for critical isotropy

Let $h(n)=\tau_\beta(n)/\tau_\beta(e_3)$ in the [simple cubic Ising question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013164/), let $\sigma$ be probability area on the unit sphere and define
$$
 R=\frac15\begin{pmatrix}-3&-4&0\\4&-3&0\\0&0&5\end{pmatrix},
 \qquad E=\int (h(n)-h(Rn))^2\,d\sigma(n).
$$
**Reduction with a sharp exponent.** The desired pointwise limit is equivalent to $E\to0$. Quantitatively,
$$
 \frac E4\le\|h-1\|_\infty^2,\qquad
 \|h-1\|_\infty^3\le \frac{2048\sqrt3}{1-\sqrt5/3}\,E.             \tag{1}
$$
The power $1/3$ for the uniform error in terms of the mean squared discrepancy cannot be increased on the class of cubic norms, even if the three customary reference tensions are exactly equal. This gives a scalar comparison to prove for Ising interfaces. No estimate of its decay in $\beta-\beta_c$ is established here.

## 1. Inputs and the rotation comparison

Use positivity, cubic symmetry and convexity of the homogeneous extension of surface tension, the standard properties discussed by Cerf and Pisztora in their [Wulff crystal study](https://sites.math.northwestern.edu/~auffing/papers/CerfPistora.pdf) and [phase coexistence analysis](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf). The proof below applies to any such norm, without a stiffness or regularity assumption. Coordinate sign averaging and the triangle inequality imply
$$
 \|v\|_\infty\le h(v)\le \|v\|_1 .
$$
In particular $M=\max_{S^2}h\le\sqrt3$, $m=\min_{S^2}h>0$ and $m\le1\le M$. Write $D=M-m$.

Use the six-rotation case of the [Lubotzky–Phillips–Sarnak sphere estimate](https://doi.org/10.1002/cpa.3160400402), also described in the [Breuillard–Lubotzky survey, Section 4](https://www.ma.huji.ac.il/~alexlub/PAPERS/Expansion%20in%20simple%20groups.pdf). For $p=5$ the norm-five quaternions $1\pm2i,1\pm2j,1\pm2k$ give rotations around the three coordinate axes with cosine $-3/5$ and both signs of sine $4/5$. Their average $P$ on mean-zero functions on $S^2$ has norm at most $2\sqrt5/6$. The factor six divides the unnormalized Hecke sum. For the qualitative implication one could also use density of the generated rotations and compactness, but the gap supplies the power in (1).

Cubic conjugation makes each squared rotation difference integral equal to $E$. Thus for $f=h-\int h\,d\sigma$,
$$
 E=2\langle f,(I-P)f\rangle\ge 2(1-\sqrt5/3)\operatorname{Var}_\sigma h .
$$

## 2. A cap estimate using self-consistency of the oscillation

Represent $h$ as the support function of the dual unit ball. For a supporting point $z$ at $n$, $|z|\le M$ and $z\cdot n=h(n)\ge m$. Its component transverse to $n$ has length at most $\sqrt{2MD}$. For $r=|n-n'|$, the identity $1-n\cdot n'=r^2/2$ gives
$$
 |h(n)-h(n')|\le Mr^2/2+\sqrt{2MD}\,r.                           \tag{2}
$$
Indeed $h(n')\ge z\cdot n'$ gives one direction and exchanging the normals gives the other. This gains a factor of order $\sqrt D$ in the linear term near isotropy.

For $D>0$ one extremum differs from the mean by at least $D/2$. Throughout its chordal cap of radius $\sqrt{D/(64M)}$, (2) bounds the change by $D/4$. The probability area of a cap of chordal radius $r$ is $r^2/4$. Consequently
$$
 \operatorname{Var}_\sigma h\ge \frac{D^3}{4096 M}.
$$
Combining the estimates and $\|h-1\|_\infty\le D$ proves the upper bound in (1). The other bound is immediate. If the original pointwise limit holds then bounded convergence gives $E\to0$, so the limit must in fact be uniform.

For an implementation on lattice planes, choose spherical cells of chordal radius $\rho$ about normals $n_i$ proportional to integer triples. The partners $Rn_i$ also have integer representatives. Let $E_{\rm grid}$ use the cell areas as probability weights and approximate normalized tensions with absolute errors at most $\epsilon$. The triangle inequality in $L^2$ and (2) give
$$
 |\sqrt E-\sqrt{E_{\rm grid}}|\le2\epsilon+M\rho^2+2\sqrt{2MD}\,\rho .
$$
This is a deterministic quadrature error. It does not bound finite-box bias in estimating thermodynamic tensions.

## 3. Sharpness even with exact high-symmetry data

[Bittner, Nußbaumer and Janke](https://arxiv.org/abs/0905.4569) investigated the $100,110,111$ orientations. Consider the orbit $V$ of $(1,4,5)/\sqrt{42}$ under signed permutations. For small $s>0$ form
$$
 h_s(v)=\max\left\{|v|_2,\ (1+s)\max_{a\in V} a\cdot v\right\}.
$$
This is a cubic norm. Its axis, face diagonal and body diagonal values on the sphere are all one for sufficiently small $s$, since none of those directions lies in $V$. Yet $\|h_s-1\|_\infty=s$.

There are 48 points in $V$, and $V\cap R^{-1}V$ is empty. Indeed rotating any of the first two signed components, before normalization, gives nonintegral coordinates since the pair has distinct absolute values from $\{1,4,5\}$ and its squared length is nonzero modulo five. Thus the 96 caps centered at the two orbits with angular radius $\arccos(1/(1+s))$ are disjoint for small $s$. Each contributes
$$
 \frac12\int_{1/(1+s)}^1((1+s)t-1)^2\,dt=\frac{s^3}{6(1+s)}
$$
to the squared discrepancy. Hence $E=16s^3/(1+s)$. This proves the exponent claim and shows exactly why three-direction agreement alone cannot prove the Ising limit from convexity and cubic symmetry. The comparison norms are geometric examples without an asserted Ising realization.

Run `python -B -I -X utf8 check.py` with the standard library. The [calculation](check.py) uses integer directions to test disjointness and exact cap counts, and an independent polynomial moment calculation for a smooth cubic perturbation. [Results](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
