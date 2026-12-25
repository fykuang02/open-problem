# Which modes are ballistic?

Use [the same product state and Hamiltonian](lower.md), temporarily allowing unequal $p_+,p_-$. Write $P_x=P_{x,x+1}$. For a real one-site diagonal observable $d$ set $j_x^d=ig(d_x-d_{x+1})P_x$ and use the zero-momentum scalar product per site. A useful conserved vector, following the energy-current bound of [Zotos, Naef and Prelovšek](https://arxiv.org/pdf/cond-mat/9611007#page=4), is
$$
  Q=\sum_x q_x,\qquad q_x=i[P_x,P_{x+1}].
$$
Indeed in $[\sum P_x,\sum[P_x,P_{x+1}]]$ the outer commutators cancel by Jacobi and disjointness. The inner pair gives $2(P_{x+1}-P_x)$ by the braid relation and $P_x^2=1$. These are identities of finite-range translation sums and prove conservation in the fiber. Each $q_x$ is centered.

Set $A=\operatorname{diag}(\epsilon_a p_a)$, $b=\omega(A)$ and $c=\omega(A^2)=\sum_a p_a^3$. Then
$$
 (\mathcal J^d,Q)=4g\,\mathrm{Cov}_\rho(d,A),
 \qquad \|Q\|^2=2(1+c-2b^2).                                     \tag{B1}
$$
Averaging one outer site of a swap yields $A$ on the other. Thus averaging either outer site of $q_x$ leaves $i(A_y-A_{y+1})P_y$ on the remaining bond, with zero further one-site average. The only contributions to the first identity come from the two triples covering the current bond, each giving $2g\,\mathrm{Cov}_\rho(d,A)$. The same contraction for neighboring triples gives $2(c-b^2)$. Triples sharing at most one site have zero overlap. Finally $\omega(q_x^2)=2(1-c)$ since both three-cycles have expectation $c$, proving (B1).

Let $K_d(t)$ denote the current correlation per site without normalization. By projection onto $Q$,
$$
 \lim_{T\to\infty}\frac1T\int_0^T K_d(t)\,dt
   \ \ge\ \frac{8g^2\mathrm{Cov}_\rho(d,A)^2}{1+c-2b^2}.           \tag{B2}
$$
The denominator is positive since $b^2\le c<1$. The same bound holds for the squared norm per site of the integrated current divided by $T^2$ at every time $T>0$. The limit in (B2) follows by the spectral theorem.

* For $d=E^{++}+E^{--}$ the covariance is the product of the probabilities of the two parity sectors times the difference in their conditional means of $A$. Those means are nonzero with opposite signs. Thus the hole density in the supersymmetric $t$–$J$ chain and the single-occupancy density in the EKS chain both have strictly positive ballistic projections. At equal doublet weights the interchange of the two labels makes **every** two-point correlation between this density and $s$ vanish at all times and separations. The same selection rule applies to the mixed currents.
* For $d=s$ the covariance is
$$
 \frac{\epsilon_+}{2}(p_+-p_-)
 \left(p_++p_- -p_+^2-p_-^2+\sum_{a\ne+,-}p_a^2\right).
$$
Consequently a nonzero uniform doublet bias restores a ballistic contribution, at least quadratic in a small bias at fixed total doublet density. This does not determine the evolution of a finite step with opposite biases on the two sides.

Thus a direct linear superposition of a charge ballistic peak into the balanced spin profile is excluded. The symmetry argument by itself places no constraint on nonlinear couplings or on corrections from composite operators.
