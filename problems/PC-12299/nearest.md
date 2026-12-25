# From conditional averages to the magnetic Ising field

This step uses ferromagnetic comparison only for the **nearest-neighbor reference model**. In particular the boundary values in the comparison may be selected by an arbitrary exterior law.

## 1. Input and claim

Use integer site labels $z$ for the points $az$ of the mesh. Put $K_c=\frac12\log(1+\sqrt2)$ and let $P_{r,z}\sigma_z$ be the conditional mean of the central spin for the zero-field nearest-neighbor model at $K_c$, given the cutting spins on the perimeter of the max-norm square $B_r(z)$. This function uses the original spins. Write
$$
 M_a(g)=a^{15/8}\sum_z g(az)\sigma_z,\qquad
 \widehat M_a(g)=a^{15/8}\sum_z g(az)P_{r,z}\sigma_z.
$$
For a set of lattice sites $U$, write $M_a(U)$ and $\widehat M_a(U)$ for the same sums restricted to $U$ with coefficient one. We take $r$ an integer with $\theta=\delta/b\le d=ar\le\delta$, where $b>1$ is fixed. Write $h'=Z_\sigma h$ with $Z_\sigma$ real and nonzero.

Let $Q_L$ be a centered square of physical side $L$ with $\lfloor L/a\rfloor$ consecutive variable sites in each coordinate. Harmless choices of the center within one mesh step will be allowed. The notation $\nu^{\tau,t}_{a,L}$ denotes its nearest-neighbor law with fixed exterior spins $\tau$, coupling $K_c$ and magnetic exponent $tM_a(Q_L)$. Thus the field in the exponent at a single site is $t a^{15/8}$.

We give the precise local hypothesis on a transformed real probability law $\mu_{N,a,r}$ in a large box of lattice size $N$. For each fixed $L$, condition on the exterior of $Q_L$. Relative to $\nu^{\tau,0}_{a,L}$, suppose the conditional weight is proportional to
$$
 \exp\left\{h'a^{15/8}
    \sum_{z:B_r(z)\cap Q_L\ne\varnothing} P_{r,z}\sigma_z
       + U_{N,a,r,L}\right\},
 \qquad
 \limsup_{N\to\infty}\ \sup_\tau\operatorname{osc}_{Q_L} U_{N,a,r,L}
 \le C_L d^{7/4}+o_{a\downarrow0;\delta,L}(1).
 \tag{N1}
$$
Oscillation is over the variable spins, with the exterior fixed. In particular, an error of sup norm at most $C_L d^{7/4}+o_{a\downarrow0;\delta,L}(1)$ suffices, by doubling the bound. All estimates are uniform in the exterior values where the conditional law is used. Constants can depend on the fixed field and test functions. For example, an error list with sum of sup norms on carriers meeting any $r$-block at most $C d^{15/4}+o_{a\downarrow0;\delta}(1)$ gives (N1) by covering $Q_L$ with $O_L(d^{-2})$ blocks. Here and below $\delta$ stays fixed when taking the mesh limit. The lower bound $d\ge\delta/b$ then controls the multiplying factor on the little-oh term.

For the **whole square** $Q_L$, at each fixed $L$ and for sufficiently small $\delta$, we prove
$$
 \limsup_{N\to\infty}
 \sup_\tau
 \left\|\mu_{N,a,r}(\,\cdot\,\mid\tau)_{Q_L}
                 -\nu^{\tau,h'}_{a,L}\right\|_{\rm TV}
 \le C_{L,h'} d^{7/8}+o_{a\downarrow0;\delta,L}(1). \tag{N2}
$$
Thus the successive upper limits $N\to\infty$, $a\downarrow0$, $\delta\downarrow0$ give zero. Separately, for a real smooth compactly supported $f$ in the interior, we replace $\widehat M_a(f)$ by $M_a(f)$ inside the characteristic function. Then we remove the exterior dependence by sending $L\to\infty$.

## 2. Uniform zero-field moments

We use [Camia, Garban and Newman, *Planar Ising magnetization field II*, Eq. (1.1) and Proposition 2.1](https://arxiv.org/pdf/1307.3926#page=4), abbreviated CGN II. For a square $D$ with $k$ sites on a side, the zero-field critical laws with all-plus and all-minus exterior have
$$
 \sup_{k\ge1}\ \mathbb E^{\pm,0}
   \exp\!\left(t k^{-15/8}\sum_{z\in D}\sigma_z\right)<\infty
 \qquad (t\in\mathbb R).                                      \tag{N3}
$$
Indeed the exponential moments on the rescaled unit square converge to finite limits for each real argument. The same holds if a layer of fixed perimeter spins is included in the convention for the square. Their direct contribution to the normalized sum is $O(k^{-7/8})$, and replacing the mesh $1/k$ by $1/(k+O(1))$ changes the normalization by a factor tending to one. Exponential moments at larger arguments give uniform integrability under these changes.

Bound (N3) holds with arbitrary exterior and real coefficients $c_z$ of modulus at most any fixed $K$ inside the sum. For nonnegative coefficients and positive $t$, stochastic domination by all-plus bounds the expectation. In the all-plus law every spin product has nonnegative expectation by the ferromagnetic Griffiths inequalities. Thus the Taylor expansion of the exponential bounds the result by replacing every coefficient by $K$. Negative $t$ is covered by spin reversal. Split signed coefficients into positive and negative parts and use Cauchy–Schwarz. In particular the same bounds hold conditionally inside any such square with a prescribed exterior, and for the exponential of the absolute value by summing the two signs. All fixed moments of the normalized weighted sum are uniformly bounded.

We also have the pointwise estimate
$$
 \|P_{r,z}\sigma_z\|_\infty\le C r^{-1/8}.                     \tag{N4}
$$
By monotonicity and spin reversal it suffices to bound the plus mean at the center. Embed a smaller square of side $k=\lfloor r/2\rfloor$ sites in the interior so that any chosen site of the smaller square coincides with the center. Conditioning on its exterior, the center mean is at most the smaller-square all-plus mean at that chosen site. Average over the $k^2$ choices and apply (N3) to get $C k^{15/8}/k^2$. Enlarge the constant for bounded $r$.

## 3. The replacement in a fixed physical square

In this section all norms and expectations, unless marked otherwise, are under $\nu^{\tau,0}_{a,L}$. Take $\delta$ small relative to $L$ and put
$$
 I=\{z:B_{8r}(z)\subset Q_L\},\qquad
 X=\widehat M_a(I),\qquad Y=M_a(Q_L).
$$
The magnetic sum in (N1), including its factor $a^{15/8}$ but without $h'$, differs from $X$ in sup norm by $O_L(d^{7/8})$. Indeed there are $O_L((L/a)r)$ sites in the omitted strip on both sides of the boundary, each costing at most $C a^{15/8}r^{-1/8}$ by (N4).

We show that for every fixed $t>0$,
$$
 \|X-Y\|_2\le C_L d^{7/8},\qquad
 \mathbb E\exp(t|X|)+\mathbb E\exp(t|Y|)\le C_{L,t}.             \tag{N5}
$$
The bound on $Y$ follows directly from (N3). The unaveraged sum in $Q_L\setminus I$ has $L^2$ norm at most $C_L d^{7/8}$. To see this, cover the strip by $O_L(d^{-1})$ squares of side $r$ inside $Q_L$, assigning each site to just one square. By (N3) each assigned part has $L^2$ norm at most $C d^{15/8}$, so the triangle inequality suffices.

For the interior use the fixed partition into squares $B$ of $r$ sites per side, keeping squares meeting $I$. Each such square is inside $Q_L$, even after enlargement by $2r$ in every direction. Given any bounded real coefficients $g_z$, set
$$
 W_B=a^{15/8}\sum_{z\in I\cap B}g_z
                 (\sigma_z-P_{r,z}\sigma_z).
$$
Conditionally on the complement of the enlarged square, $W_B$ has mean zero. Each conditional expectation defining $P_{r,z}$ uses the zero-field nearest-neighbor specification inside the cutting square. The tower property applies since that square lies inside the enlarged square. Moreover $W_B/d^{15/8}$ has uniformly bounded absolute exponential moments at every fixed argument, conditionally on this same exterior. For the spin sum use (N3) in the enlarged square with coefficients zero off $I\cap B$, and for the conditional means use (N4).

Color the squares by their two grid coordinates modulo seven. Enlargements of squares of the same color have a separating gap of more than a nearest-neighbor bond. Conditional on their common exterior their spins are independent, with the individual laws just used. Thus the $L^2$ norm of each color sum is at most $C_{L,g}(d^{-2}d^{15/4})^{1/2}=C_{L,g}d^{7/8}$. Also, by centering and $|e^u-1-u|\le u^2 e^{|u|}/2$, the conditional exponential moment of $sW_B$ is at most $\exp(C_g s^2 d^{15/4})$ for $|s|d^{15/8}\le1$. Multiply within a color and use Hölder over the fixed number of colors. For each fixed real $s$ and all sufficiently small $\delta$ this gives
$$
 \mathbb E e^{s\sum_B W_B}\le \exp(C_{L,g}s^2 d^{7/4}).
$$
With $g_z=1$, the $L^2$ bound and the strip estimate prove the first part of (N5). For the second part use $X=M_a(I)-\sum_B W_B$, (N3) with the indicator of $I$ on the full square, and Cauchy–Schwarz. For $g_z=f(az)$ with the support of $f$ at physical distance at least one from the boundary we also get
$$
 \|\widehat M_a(f)-M_a(f)\|_2\le C_{L,f}d^{7/8}.                \tag{N6}
$$

By (N5) and Cauchy–Schwarz,
$$
 \mathbb E|e^{h'X}-e^{h'Y}|
 \le |h'|\|X-Y\|_2\|e^{h'X}+e^{h'Y}\|_2
 \le C_{L,h'}d^{7/8}.
$$
Both normalization factors are bounded below uniformly by Jensen's inequality and (N5). The omitted magnetic strip and $U_{N,a,r,L}$ change the remaining real exponent by oscillation at most $C_{L,h'}d^{7/8}+\operatorname{osc}_{Q_L} U_{N,a,r,L}$. A real tilt of oscillation $u$ changes a law by at most $e^u-1$ in total variation, by comparison of the normalized densities. These estimates and (N1) prove (N2). Furthermore (N6) and (N5) imply
$$
 \mathbb E_{\nu^{\tau,h'}_{a,L}}
       |\widehat M_a(f)-M_a(f)|\le C_{L,f,h'}d^{7/8}
$$
by Cauchy–Schwarz with density proportional to $e^{h'Y}$. For the observable $e^{i Z_\sigma\widehat M_a(f)}$, (N2) followed by this Lipschitz comparison therefore gives the conditional expectation of $e^{i Z_\sigma M_a(f)}$ under $\nu^{\tau,h'}_{a,L}$ up to an error vanishing in the indicated order, uniformly in $\tau$.

## 4. Removing arbitrary exterior spins

The uniform comparison in this step follows from magnetic pressure differentiability in the limit. In a square of fixed physical side $S$ write
$$
 F^\pm_{a,S}(t)=S^{-2}\log\mathbb E_{\nu^{\pm,0}_{a,S}}
                       \exp(t M_a(Q_S)).
$$
By the unit-square exponential moment convergence in (N3), rescaling, and [CGN II, Proposition 2.6 and Theorem 2.7](https://arxiv.org/pdf/1307.3926#page=5),
$$
 \lim_{S\to\infty}\lim_{a\downarrow0}F^\pm_{a,S}(t)
       =B|t|^{16/15}
$$
for the same $0<B<\infty$ for both signs. The variable-site convention with $\lfloor S/a\rfloor$ sites per side has $a\lfloor S/a\rfloor\to S$. The convergence of the corresponding moments at slightly varying arguments follows by the uniform integrability noted after (N3).

Each $F^\pm_{a,S}$ is convex. Bound its derivative at $h'$ between the backward and forward difference quotients with step $\epsilon>0$. Taking the mesh limit and large-square limit for these quotients, then sending $\epsilon$ to zero, gives
$$
 \lim_{S\to\infty}\limsup_{a\downarrow0}
 \frac{\mathbb E_{\nu^{+,h'}_{a,S}} M_a(Q_S)
      -\mathbb E_{\nu^{-,h'}_{a,S}} M_a(Q_S)}{S^2}=0.           \tag{N7}
$$
The numerator is nonnegative by monotonicity. This argument uses only differentiability of the final limiting function at $h'$.

Let $\Delta_{a,L}(z)$ be the difference of the plus and minus expectations of $\sigma_z$ at field $h'a^{15/8}$. For all sufficiently large $L$ choose $S=L/3$. A square of side $S$ can be translated inside $Q_L$ with **any** of its sites aligned to any prescribed $z$ with $az\in\operatorname{supp} f$. Under either large-square law, condition on the exterior of that translated square. Ferromagnetic comparison bounds the difference at $z$ by the smaller-square plus-minus difference at the aligned site, for every choice of that site. Averaging over the $k^2$ sites, $k=\lfloor S/a\rfloor$, yields
$$
 a^{-1/8}\Delta_{a,L}(z)
 \le \left(\frac{S}{ak}\right)^2
 \frac{\mathbb E_{\nu^{+,h'}_{a,S}}M_a(Q_S)
      -\mathbb E_{\nu^{-,h'}_{a,S}}M_a(Q_S)}{S^2}.             \tag{N8}
$$

Write $\nu^{h'}_a$ for the plane nearest-neighbor law at this field. Its conditional laws inside $Q_L$, as well as the laws with arbitrary fixed $\tau$, lie between the minus and plus laws. Couple each to the lower law monotonically. The triangle inequality and $|e^{iu}-e^{iv}|\le |u-v|$ bound the difference between the conditional and plane characteristic functions at $Z_\sigma f$ by
$$
 2 |Z_\sigma|a^{15/8}\sum_z |f(az)|\Delta_{a,L}(z).
$$
The same argument applies to an exterior mixture. Since $a^2\sum_z|f(az)|$ stays bounded, (N7)–(N8) make this bound tend to zero, first as $a\downarrow0$ in limsup and then as $L\to\infty$. The argument uses no sign condition on $f$ or $h'$.

## 5. Joint law and mass

Combining the conditional estimate with the preceding comparison, the difference
$$
 \left|\mathbb E_{\mu_{N,a,r}}e^{i Z_\sigma\widehat M_a(f)}
       -\mathbb E_{\nu^{h'}_a}e^{i Z_\sigma M_a(f)}\right|
$$
goes to zero in successive upper limits $N\to\infty$, $a\downarrow0$, $\delta\downarrow0$. Indeed for each fixed large $L$ only the bound from Section 4 remains after these limits, and we finally let $L\to\infty$.

By [CGN II, Theorem 1.4](https://arxiv.org/pdf/1307.3926#page=3) the plane field with the normalization $a^{15/8}\sum_z\sigma_z\delta_{az}$ and field $h'a^{15/8}$ converges to the nearest-neighbor magnetic field $\Phi^{h'}$ for $h'>0$. For $h'<0$ take the negative of the field at $|h'|$ by spin reversal. Substituting $f=\sum_{j=1}^m t_j f_j$ with arbitrary real $t_j$ identifies all joint characteristic functions with those of
$$
 (Z_\sigma\Phi^{Z_\sigma h}(f_1),\ldots,Z_\sigma\Phi^{Z_\sigma h}(f_m)).
$$
This conclusion carries over to the original spins whenever their characteristic functions differ from the transformed ones by an error tending to zero in the same order.

[Camia, Jiang and Newman, Theorem 2 and Corollary 2](https://arxiv.org/pdf/1707.02668#page=5) use precisely this nearest-neighbor normalization in their Eq. (5). Their covariance estimate gives exponential decay and their Eq. (6) defines mass by the optimal exponential bound on covariances of translated smooth compactly supported tests. For the displayed limiting field the mass is
$$
 C_{\rm mass}|Z_\sigma h|^{8/15},\qquad 0<C_{\rm mass}<\infty .
$$
Multiplying the field by the nonzero $Z_\sigma$ leaves that rate unchanged. Finiteness excludes a deterministic field, for which every covariance would vanish at every separation. This mass statement concerns the continuum law and requires no interchange of a large-distance limit with the mesh limit.
