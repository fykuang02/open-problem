# Coefficientwise positivity and a strip lower bound for magnetic energy covariance

Feng-Yuan Kuang (Huazhong University of Science and Technology)

AI assistance by OpenAI GPT-6 via Codex

Partial result for [PC-13175](https://openrsi.foundation/openrsi-physics/commons/p/PC-013175/). The cylinder scaling theorem and conventions used here are due to Huai-Ming Yu in #14583. Related discussions include [#14583](https://github.com/OpenRSI-Foundation/physics-commons/issues/14583).

We work conditionally on [#14583, §§1–5 and its scaling theorem](https://github.com/hmyuuu/OP/blob/c3f642fa0885984510dd75fb2dba69cab89548c9/problems/pc-013175-magnetic-scaling-limit-energy-correlations-weakly-interacting-ising/proof.md), including the external preprint inputs there. Keep precisely its isotropic critical branch, square-dihedral invariant even perturbations and notation. In the cylinder $(\mathbb R/P\mathbb Z)\times(0,H)$ with free ends, let $F_B(t)$ be the reference nearest-neighbor zero-field expectation in the scaling limit of
$$
 \prod_{i\in B} a^{-1}(\sigma_{u_i}\sigma_{v_i}-1/\sqrt2)
 \exp(t a^{15/8}\textstyle\sum_x\sigma_x).
$$
Bonds tend to distinct interior marks. Write $F_0=F_\varnothing$ and $N=F_{12}F_0-F_1 F_2$. The covariance in #14583 is $Z_e^2 N(t)/F_0(t)^2$ at $t=hZ_\sigma$.

## A positive expansion

Every Taylor coefficient of $N$ at zero is nonnegative and odd ones vanish. In particular for real $h$ the limiting covariance is at least
$$
 Z_e^2\,N(0)/F_0(hZ_\sigma)^2. \tag{1}
$$

Indeed, first work on the finite reference lattice. Constants subtracted from the two bond variables cancel exactly in the determinant. Up to a positive constant independent of $t$, the remaining determinant is
$$
 Z_{A\cup B}Z_\varnothing-Z_A Z_B
$$
where $A,B$ are the two disjoint pairs of endpoints and $Z_S$ is the partition sum with spin product on $S$. Add a free ghost vertex with coupling $t a^{15/8}$ to each vertex. This doubles each partition sum since each insertion has even cardinality. Expand each exponential by edge multiplicity. Summing the spins retains precisely edge lists whose odd degree set is the specified insertion.

In each product fix the combined multigraph with odd set $A\cup B$, distinguishing parallel edge copies. The product factorial denominators give exactly the number of two-colorings with the required odd sets times a common positive weight times $t^{\#\text{ghost edges}}$. The first product permits the all-red choice. If the two vertices of $A$ are connected, switching the color on any fixed connecting path changes the red odd set from $A\cup B$ to $B$ and blue from empty to $A$. This bijects the two counts. Otherwise the second product is impossible by even total parity on every component. All surviving coefficients are therefore nonnegative. Spin symmetry eliminates odd powers. The derivative convergence in §5 of #14583 passes each coefficient to the limit. No positivity of the perturbed couplings was used.

## A nonvanishing numerator

For equal heights $y$ and horizontal separation $0<r<P$ set
$$
 K_y(s)=\frac{|z'(iy)z'(s+iy)|}{\pi^2}
 \left(\frac{1}{|z(iy)-z(s+iy)|^2}
       -\frac{1}{|z(iy)-\overline{z(s+iy)}|^2}\right),\qquad z(w)=e^{\pi w/H}.
$$
With $\mathcal Z=\operatorname{Tr}D_P$ in (6) of #14583,
$$
 N(0)\ \ge\ [K_y(r)+K_y(P-r)]/\mathcal Z>0. \tag{2}
$$

To prove this, choose two vertical bonds at the same lattice height $\ell$ columns apart, $a\ell\to r$. Let $T$ be the symmetric horizontal transfer matrix divided by its top eigenvalue, $\lambda_i$ its eigenvalues with $\lambda_0=1$, and $A$ the diagonal energy insertion expressed in this eigenbasis. All eigenvalues are positive by the tensor product of single-spin ferromagnetic transfer matrices conjugated by positive diagonal slice weights. At circumference $M$ columns the second moment equals
$$
 \sum_{i,j}\lambda_i^\ell\lambda_j^{M-\ell}|A_{ij}|^2/\operatorname{Tr}T^M .
$$
The diagonal contribution minus the squared mean is a nonnegative variance. Keep only the two off-diagonal families with exactly one index zero. Their numerators are the infinite strip connected correlations at $\ell$ and $M-\ell$, by the Perron projection at the ends of a long strip. The denominator tends to $\mathcal Z<\infty$ by the trace convergence in #14583.

For clarity, the strip two-point input here is the free planar energy Pfaffian of [Chelkak, Hongler and Izyurov](https://arxiv.org/abs/2103.10263) in the normalization and strip exhaustion of #14583, §§2–3. In the half-plane the four doubled arguments are $z_1,\bar z_1,z_2,\bar z_2$. Subtracting the pairing within each insertion leaves the direct and reflected contractions of the Cauchy kernel with opposite signs. Multiplying the two energy factors gives $\pi^{-2}(|z_1-z_2|^{-2}-|z_1-\bar z_2|^{-2})$. The free boundary sign occurs twice. Conformal covariance of dimension one gives $K_y$ above. Both images lie strictly above the real axis, proving positivity. Direction independence in #14583 allows the selected vertical bonds. Together (1) and (2) give strict positivity whenever $Z_e\ne0$. This is a bound on the covariance, without a claim about its monotonicity in $h$.

## Shape at fixed nonzero field

At equal heights the limiting covariance $C_h(r)$ has a positive representation
$$
 C_h(P/2-s)=\int_{[0,\infty)}\cosh(su)\,d\nu_h(u),\qquad |s|<P/2.
$$
In particular, when $Z_e\ne0$ it is strictly decreasing in $0<r<P/2$ and has strictly positive second derivative there. This is monotonicity in separation at fixed field.

Indeed take the **reference** transfer matrix with the magnetic term, still positive definite by the same diagonal conjugation. Use physical circumference $P_a=aM$. Pairing the terms $i,j$ and $j,i$ in the trace expansion gives the displayed form on the lattice with $s=P_a/2-a\ell$, frequencies $|\log(\lambda_i/\lambda_j)|/a$, and weights $2(\lambda_i\lambda_j)^{M/2}|A_{ij}|^2/\operatorname{Tr}T^M$ for $i<j$. Add the diagonal variance at zero frequency. At $s=0$ the measures have bounded masses by the reference scaling limit. For each $0<c<P/2$ their exponential moments of order $c$ are uniformly bounded for small meshes by taking lattice arguments tending to any $c'\in(c,P/2)$ and using $e^{cu}\le 2\cosh(su)$ at $s\ge c$. Thus along a weakly converging subsequence, convergence of the integrals holds even for varying lattice arguments tending to any fixed interior $s$, by uniform integrability. Multiply the limit measure by $Z_e^2$ and use $t=hZ_\sigma$ as prescribed in #14583. Its support cannot be confined to zero when $Z_e\ne0$, since (1)–(2) force growth at least of order $r^{-2}$ near zero. Differentiation under the integral now gives the strict signs.

## Reproduction

Run `python -B -X utf8 check.py` here with the standard library. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). The finite checks do not certify the asymptotic claims.
