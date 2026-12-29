# What would a persistent separation on distant Ising boxes require?

[Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) · Partial results, 30 December 2026

**Partial results.** We exclude some ways of concentrating a putative power gap in a small set of positions or near coordinate planes. The comparison of the two radial responses is open. In particular we do not prove universality.

## Setting and target

Take the zero-field ferromagnet on the simple cubic lattice with spins $\pm1$ and one log-weight term $\beta J_i\sigma_z\sigma_{z+e_i}$ per unoriented edge. Each positive triple is fixed and has its own inverse temperature $b_J(s)$ at subcritical susceptibility $s=\chi=t^2$. Let $G$ be the spin correlation row, $\xi_i$ the axial exponential lengths and
$$
 e_0=\tfrac12\sum_i J_i\sigma_0(\sigma_{e_i}+\sigma_{-e_i}),\quad
 R_J(t;x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y),\quad
 m_J(t)=\sum_{x,y}R_J(t;x,y)=\chi'_J(b_J(s)).
$$
Use $Q=R/m$, $\mathcal A_J(s)=m_J(t)/(2s^2)$, $g_J(t)=t\mathcal A_J(t^2)$ and
$$
 W_J(M)=\int_1^\infty\frac{ds}{2(M^2+s^2)\mathcal A_J(s)},\qquad
 d\pi_{J,M}=\frac{ds}{2W_J(M)(M^2+s^2)\mathcal A_J(s)}.
$$
The [reverse width](../width-ratios/windows.md) replaces $\mathcal A_J$ by the total reverse return of the conditional current experiment. The two widths are comparable at each shape. For the [signed average](../thermal-weight/comparison.md) this gives
$$
 2n\log 2\,D_n=\log(W_A^{\rm rev}(2^{n+1})/W_B^{\rm rev}(2^{n+1}))+O_{A,B}(1).
$$
Consequently the target $\log(W_A^{\rm rev}/W_B^{\rm rev})=o(\log M)$ would imply $D_n\to0$. Given existence of one susceptibility exponent, this transfers its existence and value to the other shape by [Thermal scales](../critical-comparison/thermal-scales.md). Magnetization and length powers require additional arguments. We make no numerical prediction and use no numerical exponent, simulation, bootstrap result or critical temperature.

## Main findings

1. **A test at two prescribed axes.** Fix any $i\ne j$ in one model. Require both sites to be at distances at least $a\xi_i,a\xi_j$ from the corresponding central planes, all coordinates within $D$ lengths, and the two absolute coordinates separated by at least $a$ lengths on every axis. Write $E_s$ for this set. [Escape (1)](escape.md) proves for some fixed $a,D,c>0$,
   $$
   \int_u^v Q_s(E_s)\,d\log s\ \ge\
   \log\frac{\xi_i(v)\xi_j(v)}{\xi_i(u)\xi_j(u)}
     -(1-c)\log(v/u)-O(1).
   $$
   In particular these separated pairs carry a fixed positive fraction of the response on a set of positive lower logarithmic density. This rules out persistent concentration near the union of those two planes in that sampling law.

2. **Independent choices at two shapes.** Suppose the disordered susceptibility powers exist with $\gamma_A>\gamma_B$. [Bands §§1–4](bands.md) gives a set of dyadic scales $M=2^n$ of positive lower density in $n$ for each choice of $i,j$. On these scales one fixed pair of spatial boxes has **both** sides on each of these axes comparable to the corresponding lengths at $B$. The first box has all three sides of that size. A fraction at least $1-\eta$ of its product with the other box passes a power comparison for any fixed $0<\eta<1/2$. The pairs at a given $B$ center work against every retained $A$ center and all the prescribed offsets. The normalized version in [§5](bands.md) even works over many smaller scales for every large $M$. Without exponent assumptions, [§1](bands.md) gives a dichotomy between slow growth of the product of lengths and the comparison. The proof chooses $A$ under the original thermal law and $B$ separately in logarithmic measure.

3. **Common centers under the original thermal measure.** A power gap of the reverse widths would already force the strong comparison in [#13968](https://github.com/OpenRSI-Foundation/physics-commons/issues/13968). [Mirrors](mirrors.md) proves a pointwise reflection inequality and gives a choice between a reflected product $U\times(-U)$ and two boxes that work for all 64 sign choices. [Dense §7](dense.md) gives the same alternative with the first box enlarged to the scale of the correlation lengths and an arbitrarily small fixed exceptional fraction. This includes a separate test on **exact** pairs $(x,-x)$ in the first alternative. The common centers have $\pi_{A,M}$ mass at least $c(\log M)^{-4}$. The passing pairs can vary among centers. The boxes can vary with $M$.

4. **A cost for the third coordinate.** Put $V=\prod_i\lceil\xi_i\rceil$, $v=\partial_\beta\log\chi$, $U=\langle e_0\rangle$, $\Theta=VU'/v^2$. [Strips (1)–(2),(8)](strips.md) gives the squared-mass bound on every axial marginal and each joint pair of heights. In particular $Q\{x_i\in B\}\le C\sqrt{\Theta |B|/\lceil\xi_i\rceil}$ for arbitrary finite height sets. A thin partner requires a large energy variance compared with $v^2/V$. A bounded $\Theta$ permits both boxes at macroscopic scales in all three coordinates. We have no such bound uniformly in $s$.

5. **Change of shape.** [Signed](signed.md) estimates a mixed spin response with arbitrary signed energy coefficients on every box and in absolute sum. [Tangent](tangent.md) controls the tangential part of the energy variation along the log-coupling segment joining any two fixed shapes. For any $N$ distinct dyadic scales the sum of its layer costs is $O(\log(2+N))$. This is an absolute estimate in an energy norm. It does not bound the relative change of $\mathcal A_J$ along the path.

## Remaining comparison

A useful precise target in the common-center problem is to find, for both orders $A,B$, a set of $\pi_{A,M}$ mass at least $M^{-o(1)}$ where the response of $B$ in the maximum tests of [Probes (1)](../mixed-comparison/probes.md) is at most $M^{o(1)}$ times that of $A$, at the same $s$ between $M^{1/2}$ and $M^4$. The proof of sufficiency is short. The two-sided bounds in Probes cost only powers of $\log M$. Thus $\mathcal A_A(s)/\mathcal A_B(s)\ge M^{-o(1)}$ there. Its $\pi_{A,M}$ expectation is exactly $W_B/W_A$. The reverse ordering and comparability of the reverse widths would give the target. None of the spatial restrictions alone supplies this mass. The [research log](log.md) explains the distinction.

See the [audit and literature comparison](AUDIT.md) and [dated research record](trace/README.md).
Run the eight standard-library programs in [the recorded output](check_output.txt) from this directory with Python 3.10 or later. Each command also works with the additional option `-OO` before the filename. They test finite identities, partitions and sign conventions. The infinite-volume statements require the proofs.
